from __future__ import annotations

"""Compact in-memory mass index for rule-based precursor candidates.

The index stores substituent *half combinations*, not complete lipid
candidates.  A query joins two sorted halves inside an exact neutral-mass
window and returns positional option indices.  Full SMILES objects are only
materialised for the small set of exact hits.

This module intentionally knows nothing about XML, adducts, or MS2 scoring.
Those concerns remain in :mod:`LipidExplorer.precursor_candidate` and the existing
LipidExplorer scorer.
"""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import combinations, product
from math import prod
from typing import Mapping, Sequence


@dataclass(frozen=True, slots=True)
class CandidateOption:
    """One legal substituent choice for one positional site."""

    mass: float
    # Per-rule additive delta from this site's reference option.  Using a
    # full-molecule delta is more robust than adding standalone substituent
    # masses: some modification variants alter an attachment hydrogen.
    index_mass: float
    sub_key: str
    smiles: str
    residue_formula: str | None
    carbon_count: int | None
    double_bond_count: int | None
    modification_keys: tuple[str, ...] = ()
    isotope_count: int = 0


@dataclass(frozen=True, slots=True)
class HalfEntry:
    """One combination on one side of a meet-in-the-middle split."""

    mass: float
    sum_c: int | None
    sum_u: int | None
    option_indices: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class MassBlock:
    """Mass-sorted half entries sharing one composition bucket."""

    composition: tuple[int | None, int | None]
    masses: tuple[float, ...]
    entries: tuple[HalfEntry, ...]


@dataclass(frozen=True, slots=True)
class RuleCandidateIndex:
    """Read-only per-rule half-combination index."""

    sites: tuple[str, ...]
    options: Mapping[str, tuple[CandidateOption, ...]]
    left_sites: tuple[str, ...]
    right_sites: tuple[str, ...]
    left_masses: tuple[float, ...]
    left_entries: tuple[HalfEntry, ...]
    right_all: MassBlock
    right_blocks: tuple[MassBlock, ...]
    compatible_blocks: Mapping[
        tuple[int | None, int | None], tuple[MassBlock, ...]
    ]
    min_sum_c: int | None
    max_sum_c: int | None
    min_sum_u: int | None
    max_sum_u: int | None
    reference_neutral_mass: float
    supported: bool = True
    unsupported_reason: str | None = None
    validation_error_da: float = 0.0

    @property
    def half_entry_count(self) -> int:
        return len(self.left_entries) + len(self.right_all.entries)


def unsupported_index(
    *,
    sites: Sequence[str] = (),
    options: Mapping[str, tuple[CandidateOption, ...]] | None = None,
    reason: str,
) -> RuleCandidateIndex:
    """Build a cacheable sentinel for a rule that cannot use the index."""

    empty = MassBlock(composition=(0, 0), masses=(), entries=())
    return RuleCandidateIndex(
        sites=tuple(sites),
        options=options or {},
        left_sites=(),
        right_sites=(),
        left_masses=(),
        left_entries=(),
        right_all=empty,
        right_blocks=(),
        compatible_blocks={},
        min_sum_c=None,
        max_sum_c=None,
        min_sum_u=None,
        max_sum_u=None,
        reference_neutral_mass=0.0,
        supported=False,
        unsupported_reason=reason,
    )


def _split_sites(
    sites: tuple[str, ...],
    options: Mapping[str, tuple[CandidateOption, ...]],
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Choose the non-empty split with the smallest total half-index size.

    This deliberately does not assume that R1/R2 or R3/R4 are similarly
    sized.  For a 39x39x88x88 rule it can choose 39x88 on both sides instead
    of producing one very large 88x88 half.
    """

    if len(sites) == 1:
        return sites, ()

    first = sites[0]
    best: tuple[tuple[int, int, tuple[str, ...]], tuple[str, ...], tuple[str, ...]] | None = None
    # Requiring the first site on the left removes mirror-equivalent splits.
    for size in range(1, len(sites)):
        for left in combinations(sites, size):
            if first not in left:
                continue
            left_set = set(left)
            right = tuple(site for site in sites if site not in left_set)
            left_n = prod(len(options[site]) for site in left)
            right_n = prod(len(options[site]) for site in right)
            # Minimise total entries, then the larger half, then use a stable
            # lexical tie-breaker so repeated builds are deterministic.
            score = (left_n + right_n, max(left_n, right_n), tuple(left))
            if best is None or score < best[0]:
                best = (score, tuple(left), right)

    if best is None:
        return sites[:1], sites[1:]
    return best[1], best[2]


def _sum_known(values: Sequence[int | None]) -> int | None:
    if any(value is None for value in values):
        return None
    return sum(int(value) for value in values if value is not None)


def _build_half_entries(
    sites: tuple[str, ...],
    options: Mapping[str, tuple[CandidateOption, ...]],
) -> tuple[HalfEntry, ...]:
    if not sites:
        return (HalfEntry(mass=0.0, sum_c=0, sum_u=0, option_indices=()),)

    entries: list[HalfEntry] = []
    option_ranges = [range(len(options[site])) for site in sites]
    for indices in product(*option_ranges):
        chosen = [options[site][idx] for site, idx in zip(sites, indices)]
        entries.append(
            HalfEntry(
                mass=sum(option.index_mass for option in chosen),
                sum_c=_sum_known([option.carbon_count for option in chosen]),
                sum_u=_sum_known([option.double_bond_count for option in chosen]),
                option_indices=tuple(indices),
            )
        )
    entries.sort(key=lambda entry: (entry.mass, entry.option_indices))
    return tuple(entries)


def _mass_block(
    composition: tuple[int | None, int | None], entries: Sequence[HalfEntry]
) -> MassBlock:
    ordered = tuple(sorted(entries, key=lambda entry: (entry.mass, entry.option_indices)))
    return MassBlock(
        composition=composition,
        masses=tuple(entry.mass for entry in ordered),
        entries=ordered,
    )


def _composition_allowed(
    left: tuple[int | None, int | None],
    right: tuple[int | None, int | None],
    *,
    min_sum_c: int | None,
    max_sum_c: int | None,
    min_sum_u: int | None,
    max_sum_u: int | None,
) -> bool:
    left_c, left_u = left
    right_c, right_u = right

    # Unknown composition is handled by the generic mass path.  It must not be
    # rejected merely because a special subKey does not follow C:U notation.
    if left_c is not None and right_c is not None:
        total_c = left_c + right_c
        if min_sum_c is not None and total_c < min_sum_c:
            return False
        if max_sum_c is not None and total_c > max_sum_c:
            return False
    if left_u is not None and right_u is not None:
        total_u = left_u + right_u
        if min_sum_u is not None and total_u < min_sum_u:
            return False
        if max_sum_u is not None and total_u > max_sum_u:
            return False
    return True


def build_rule_candidate_index(
    *,
    sites: Sequence[str],
    options: Mapping[str, tuple[CandidateOption, ...]],
    reference_neutral_mass: float,
    min_sum_c: int | None,
    max_sum_c: int | None,
    min_sum_u: int | None,
    max_sum_u: int | None,
    validation_error_da: float = 0.0,
) -> RuleCandidateIndex:
    """Build a deterministic read-only half-combination index."""

    sites_t = tuple(sites)
    if not sites_t:
        return unsupported_index(sites=sites_t, options=options, reason="rule has no variable sites")
    missing = [site for site in sites_t if not options.get(site)]
    if missing:
        return unsupported_index(
            sites=sites_t,
            options=options,
            reason=f"sites have no legal options: {', '.join(missing)}",
        )

    left_sites, right_sites = _split_sites(sites_t, options)
    left_entries = _build_half_entries(left_sites, options)
    right_entries = _build_half_entries(right_sites, options)
    right_all = _mass_block((None, None), right_entries)

    by_composition: dict[tuple[int | None, int | None], list[HalfEntry]] = {}
    for entry in right_entries:
        by_composition.setdefault((entry.sum_c, entry.sum_u), []).append(entry)
    right_blocks = tuple(
        _mass_block(key, by_composition[key])
        for key in sorted(
            by_composition,
            key=lambda key: (
                key[0] is None,
                -1 if key[0] is None else key[0],
                key[1] is None,
                -1 if key[1] is None else key[1],
            ),
        )
    )

    has_composition_constraints = any(
        value is not None
        for value in (min_sum_c, max_sum_c, min_sum_u, max_sum_u)
    )
    compatible: dict[tuple[int | None, int | None], tuple[MassBlock, ...]] = {}
    for entry in left_entries:
        key = (entry.sum_c, entry.sum_u)
        if key in compatible:
            continue
        if not has_composition_constraints or key[0] is None or key[1] is None:
            compatible[key] = (right_all,)
            continue
        compatible[key] = tuple(
            block
            for block in right_blocks
            if _composition_allowed(
                key,
                block.composition,
                min_sum_c=min_sum_c,
                max_sum_c=max_sum_c,
                min_sum_u=min_sum_u,
                max_sum_u=max_sum_u,
            )
        )

    return RuleCandidateIndex(
        sites=sites_t,
        options=options,
        left_sites=left_sites,
        right_sites=right_sites,
        left_masses=tuple(entry.mass for entry in left_entries),
        left_entries=left_entries,
        right_all=right_all,
        right_blocks=right_blocks,
        compatible_blocks=compatible,
        min_sum_c=min_sum_c,
        max_sum_c=max_sum_c,
        min_sum_u=min_sum_u,
        max_sum_u=max_sum_u,
        reference_neutral_mass=float(reference_neutral_mass),
        validation_error_da=float(validation_error_da),
    )


def _query_rule_candidate_index_python(
    index: RuleCandidateIndex,
    *,
    substituent_mass_low: float,
    substituent_mass_high: float,
) -> list[tuple[int, ...]]:
    """Return positional option-index tuples in the requested mass window."""

    if not index.supported:
        return []
    if substituent_mass_low > substituent_mass_high:
        substituent_mass_low, substituent_mass_high = (
            substituent_mass_high,
            substituent_mass_low,
        )
    target = (substituent_mass_low + substituent_mass_high) / 2.0

    # A left entry can participate only if some right mass can complete it
    # into the requested interval. The halves are mass-sorted, so reject the
    # impossible outer interval with two bisections instead of visiting every
    # left entry (especially valuable for exact zero-hit queries).
    if not index.left_masses or not index.right_all.masses:
        return []
    min_right = index.right_all.masses[0]
    max_right = index.right_all.masses[-1]
    left_start = bisect_left(index.left_masses, substituent_mass_low - max_right)
    left_stop = bisect_right(index.left_masses, substituent_mass_high - min_right)

    hits: list[tuple[float, tuple[int, ...]]] = []
    site_pos = {site: pos for pos, site in enumerate(index.sites)}

    for left in index.left_entries[left_start:left_stop]:
        left_comp = (left.sum_c, left.sum_u)
        blocks = index.compatible_blocks.get(left_comp, (index.right_all,))
        # A separate bisect per C/U bucket is beneficial only when the
        # constraint leaves very few buckets.  For broad rules it can create
        # millions of tiny bisects; one global mass lookup followed by the same
        # exact composition check is substantially faster and equally complete.
        if len(blocks) > 4:
            blocks = (index.right_all,)
        low_right = substituent_mass_low - left.mass
        high_right = substituent_mass_high - left.mass

        for block in blocks:
            lo = bisect_left(block.masses, low_right)
            hi = bisect_right(block.masses, high_right)
            for right in block.entries[lo:hi]:
                if not _composition_allowed(
                    left_comp,
                    (right.sum_c, right.sum_u),
                    min_sum_c=index.min_sum_c,
                    max_sum_c=index.max_sum_c,
                    min_sum_u=index.min_sum_u,
                    max_sum_u=index.max_sum_u,
                ):
                    continue

                positional = [0] * len(index.sites)
                for site, option_idx in zip(index.left_sites, left.option_indices):
                    positional[site_pos[site]] = option_idx
                for site, option_idx in zip(index.right_sites, right.option_indices):
                    positional[site_pos[site]] = option_idx
                total_mass = left.mass + right.mass
                hits.append((abs(total_mass - target), tuple(positional)))

    # Mass error first, then the positional option tuple.  This makes repeated
    # runs stable even when multiple candidates are exactly isobaric.
    hits.sort(key=lambda item: (item[0], item[1]))
    return [indices for _, indices in hits]


def query_rule_candidate_index(
    index: RuleCandidateIndex,
    *,
    substituent_mass_low: float,
    substituent_mass_high: float,
) -> list[tuple[int, ...]]:
    """Join exact intervals, then use the original candidate arithmetic/order."""
    if not index.supported:
        return []
    if substituent_mass_low > substituent_mass_high:
        substituent_mass_low, substituent_mass_high = substituent_mass_high, substituent_mass_low
    if not index.left_masses or not index.right_all.masses:
        return []
    try:
        from .candidate_index_kernel import exact_half_entry_pairs
        pairs = exact_half_entry_pairs(index, substituent_mass_low, substituent_mass_high)
    except ImportError:
        pairs = None
    if pairs is None:
        return _query_rule_candidate_index_python(
            index, substituent_mass_low=substituent_mass_low,
            substituent_mass_high=substituent_mass_high)
    target = (substituent_mass_low + substituent_mass_high) / 2.0
    site_pos = {site: pos for pos, site in enumerate(index.sites)}
    left_entries = index.left_entries
    right_entries = index.right_all.entries
    left_pos = [site_pos[site] for site in index.left_sites]
    right_pos = [site_pos[site] for site in index.right_sites]
    num_left = len(left_pos)
    num_right = len(right_pos)
    num_sites = len(index.sites)
    pos = [0] * num_sites

    hits = []
    if num_sites == 4 and num_left == 2 and num_right == 2:
        l0, l1 = left_pos
        r0, r1 = right_pos
        for left_position, right_position in pairs:
            left = left_entries[left_position]
            right = right_entries[right_position]
            l_idx = left.option_indices
            r_idx = right.option_indices
            pos[l0] = l_idx[0]
            pos[l1] = l_idx[1]
            pos[r0] = r_idx[0]
            pos[r1] = r_idx[1]
            hits.append((pos[0], pos[1], pos[2], pos[3]))
        return hits
    elif num_sites == 2 and num_left == 1 and num_right == 1:
        l0 = left_pos[0]
        r0 = right_pos[0]
        for left_position, right_position in pairs:
            left = left_entries[left_position]
            right = right_entries[right_position]
            pos[l0] = left.option_indices[0]
            pos[r0] = right.option_indices[0]
            hits.append((pos[0], pos[1]))
        return hits
    else:
        for left_position, right_position in pairs:
            left = left_entries[left_position]
            right = right_entries[right_position]
            l_idx = left.option_indices
            for i in range(num_left):
                pos[left_pos[i]] = l_idx[i]
            r_idx = right.option_indices
            for i in range(num_right):
                pos[right_pos[i]] = r_idx[i]
            hits.append(tuple(pos))
        return hits
