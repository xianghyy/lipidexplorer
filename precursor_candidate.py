from __future__ import annotations

"""Candidate precursor enumeration based on library.xml structural rules.

This module implements the missing Step2 of the LipidSearch-like workflow:

- Read baseStructure (SMILES template containing ${R1}/${R2}/${R3}).
- Enumerate substituents defined by substituentTarget/baseKey via substituentDefinition.
- Apply per-substituent regex modifications (subModification/modification).
- Substitute into SMILES template and estimate neutral exact mass.
- Convert neutral mass to precursor m/z using adductIonDefinition.

Notes/limitations (v1):
- We use a lightweight smiles_to_formula (approx implicit H). This is good enough
  for gating but not identical to RDKit.
- Only baseStructure type="SMILES" is supported.
"""

import bisect
import functools
import re
import warnings
from collections.abc import ItemsView
from dataclasses import dataclass, field, replace
from itertools import product
from typing import Iterable, Mapping

from .candidate_mass_index import (
    CandidateOption,
    RuleCandidateIndex,
    build_rule_candidate_index,
    query_rule_candidate_index,
    unsupported_index,
)
from .formula import Formula, ion_mz_from_neutral_mass, neutral_mass_from_ion_mz, parse_formula
from .model import AdductIon, DatabaseCondition, LipidIonCondition, Substituent
from .smiles_formula import SmilesParseError, smiles_to_formula

# ---------------------------------------------------------------------------
# Module-level SMILES mass cache.
# ---------------------------------------------------------------------------
# The hot path inside enumerate_precursor_candidates calls smiles_to_formula()
# tens of thousands of times per prediction (profiling shows 119k calls / 13s
# for a single spectrum against all 224 rules).  Since there are only ~1140
# unique SMILES strings across the entire library, pre-computing their exact
# masses once reduces that 13s to <0.1s.
#
# This dict is used only for substituents and backbones, whose key space is
# bounded by the library.  Complete candidate SMILES use a separate bounded
# LRU below so a long-running worker cannot grow without limit.  It is populated either:
#   a) lazily on first access inside _cached_smiles_mass(), or
#   b) eagerly via prewarm_smiles_cache(db) called from load_database_condition.
#
# In the multiprocessing scenario the parent process prewarms the cache before
# forking, so all child workers inherit it for free (Linux CoW).
# ---------------------------------------------------------------------------
_smiles_mass_cache: dict[str, float] = {}
_smiles_isotope_count_cache: dict[str, int] = {}
_smiles_formula_atoms_cache: dict[str, tuple[tuple[str, int], ...]] = {}

# Exact homologous-series increments used by the validated total-composition
# fallback below.  They are derived from the same formula implementation as
# the rest of Rulelib instead of duplicating atomic masses here.
_CH2_EXACT_MASS = parse_formula("C1 H2").exact_mass()
_H2_EXACT_MASS = parse_formula("H2").exact_mass()


def _cached_smiles_mass(smi: str) -> float:
    """Return exact mass of *smi*, using/populating the module-level cache."""
    try:
        return _smiles_mass_cache[smi]
    except KeyError:
        pass
    try:
        formula = smiles_to_formula(smi).to_formula()
        mass = formula.exact_mass()
        isotope_count = int(formula.atoms.get("D", 0))
        formula_atoms = tuple(formula.atoms.items())
    except Exception:
        mass = 0.0
        isotope_count = 0
        formula_atoms = ()
    _smiles_mass_cache[smi] = mass
    _smiles_isotope_count_cache[smi] = isotope_count
    _smiles_formula_atoms_cache[smi] = formula_atoms
    return mass


def _format_formula(atoms: Mapping[str, int]) -> str:
    """Return the stable spaced formula format used in prediction JSON."""

    preferred = ("C", "H", "D", "N", "O", "P", "S", "F", "Cl", "Br", "I", "Na", "K", "Li")
    ordered = [element for element in preferred if int(atoms.get(element, 0)) != 0]
    ordered.extend(sorted(element for element, count in atoms.items() if count and element not in preferred))
    return " ".join(f"{element}{int(atoms[element])}" for element in ordered)


@functools.lru_cache(maxsize=32768)
def _full_smiles_details(smi: str) -> tuple[float, str, int]:
    """Return mass, formula text and deuterium count for a complete SMILES."""

    try:
        formula = smiles_to_formula(smi).to_formula()
    except Exception:
        return 0.0, "", 0
    return formula.exact_mass(), _format_formula(formula.atoms), int(formula.atoms.get("D", 0))


_re_rx = re.compile(r"\$\{R\d+\}")

# P0-1 optimization: fast adduct-based m/z range indexing
# Populated by build_rule_mz_ranges() and used by cli.py to avoid O(n*m) iteration
_ADDUCT_MZ_INDEX: dict[str, tuple[list[float], list[float], list[tuple[int, float, float]]]] = {}
# key: adduct_tok
# value: (lo_list, prefix_max_hi, entries)
#   lo_list: sorted lo_mz list (for bisect)
#   prefix_max_hi[i]: max(hi_mz for entries[0..i])
#   entries[i]: (id(rule), lo_mz, hi_mz), sorted by lo_mz


def prewarm_smiles_cache(db: DatabaseCondition) -> int:
    """Pre-compute exact masses for every substituent SMILES in *db*.

    Should be called once after loading the database, before any prediction
    work starts (especially before spawning worker processes so children
    inherit the warm cache via CoW fork).

    Returns the number of SMILES entries added to the cache.
    """
    added = 0

    # 1. All substituent SMILES (after applying modifications)
    for sg in db.substituent_groups.values():
        for sub in sg.substituents:
            for smi_candidate in (sub.right_structure, sub.left_structure):
                if not smi_candidate:
                    continue
                if smi_candidate not in _smiles_mass_cache:
                    _cached_smiles_mass(smi_candidate)
                    added += 1

    # 2. Backbone SMILES (with ${Rx} replaced by [H] as a neutral placeholder)
    for rule in db.lipid_ion_conditions:
        if not rule.base_structure:
            continue
        bb = _re_rx.sub("[H]", rule.base_structure)
        if bb not in _smiles_mass_cache:
            _cached_smiles_mass(bb)
            added += 1

    # 3. Build every rule's exact half-combination mass index.  Unsupported
    # rules receive a sentinel entry as well, so the cache describes the whole
    # library and workers inherit one complete read-only snapshot via fork.
    for rule in db.lipid_ion_conditions:
        if getattr(db, 'enabled_rule_indices', None) is not None and db.rule_index_by_identity[id(rule)] not in db.enabled_rule_indices:
            continue
        _get_rule_prep(db, rule)

    return added

@dataclass(frozen=True, slots=True)
class RulePrep:
    options: Mapping[str, tuple[CandidateOption, ...]]
    needed: tuple[str, ...]
    backbone_smiles: str
    backbone_mass: float
    base_isotope_count: int
    reference_indices: Mapping[str, int]
    reference_neutral_mass: float
    validation_error_da: float
    mass_index: RuleCandidateIndex
    site_to_pos: Mapping[str, int] = field(default_factory=dict)
    _attr_sites: Mapping[str, tuple[str, ...] | None] = field(default_factory=dict)


def _compute_attr_sites(
    needed: tuple[str, ...],
    options: Mapping[str, tuple[CandidateOption, ...]],
) -> dict[str, tuple[str, ...] | None]:
    res: dict[str, tuple[str, ...] | None] = {}
    for attr in ("residue_formula", "modification_keys"):
        sites = []
        is_constant = True
        for s in needed:
            opts = options.get(s, ())
            if not opts:
                continue
            has_any = any(bool(getattr(o, attr, None)) for o in opts)
            has_all = all(bool(getattr(o, attr, None)) for o in opts)
            if has_all:
                sites.append(s)
            elif has_any:
                is_constant = False
                break
        if is_constant:
            res[attr] = tuple(sites)
        else:
            res[attr] = None
    return res


_RULE_PREP_CACHE: dict[int, RulePrep] = {}
_RULE_MASS_INDEX_CACHE: dict[int, RuleCandidateIndex] = {}
_RULE_CACHE_DATABASE: DatabaseCondition | None = None


def _activate_rule_cache_for_database(db: DatabaseCondition) -> None:
    """Keep identity-keyed rule caches scoped to one loaded library.

    The batch path intentionally uses one immutable database per process.  A
    long-lived CLI or test process may load another XML later, however; stale
    ``id(rule)`` entries must neither accumulate nor be reused for that library.
    """

    global _RULE_CACHE_DATABASE
    if _RULE_CACHE_DATABASE is db:
        return
    _RULE_PREP_CACHE.clear()
    _RULE_MASS_INDEX_CACHE.clear()
    _RULE_CACHE_DATABASE = db


def _materialize_smiles_and_mass(
    rule: LipidIonCondition,
    options: Mapping[str, tuple[CandidateOption, ...]],
    selected: Mapping[str, int],
) -> tuple[str, float]:
    smi = rule.base_structure or ""
    for site, option_idx in selected.items():
        smi = smi.replace(f"${{{site}}}", options[site][option_idx].smiles)
    smi = _re_rx.sub("[H]", smi)
    mass, _, _ = _full_smiles_details(smi)
    return smi, mass


def _materialize_smiles(
    rule: LipidIonCondition,
    options: Mapping[str, tuple[CandidateOption, ...]],
    selected: Mapping[str, int],
) -> str:
    """Substitute one positional combination without parsing the full molecule."""

    smi = rule.base_structure or ""
    for site, option_idx in selected.items():
        smi = smi.replace(f"${{{site}}}", options[site][option_idx].smiles)
    return _re_rx.sub("[H]", smi)


def _validation_selections(
    needed: tuple[str, ...],
    options: Mapping[str, tuple[CandidateOption, ...]],
) -> list[dict[str, int]]:
    references = {site: 0 for site in needed}
    selections: list[dict[str, int]] = [dict(references)]
    selections.append({site: len(options[site]) - 1 for site in needed})
    selections.append({site: len(options[site]) // 2 for site in needed})
    for site in needed:
        selected = dict(references)
        selected[site] = len(options[site]) - 1
        selections.append(selected)
    for sample_idx in range(20):
        selections.append(
            {
                site: (sample_idx * (site_idx + 3) + site_idx * 7) % len(options[site])
                for site_idx, site in enumerate(needed)
            }
        )

    unique: list[dict[str, int]] = []
    seen: set[tuple[int, ...]] = set()
    for selected in selections:
        key = tuple(selected[site] for site in needed)
        if key not in seen:
            seen.add(key)
            unique.append(selected)
    return unique


def _get_rule_prep(db: DatabaseCondition, rule: LipidIonCondition) -> RulePrep:
    _activate_rule_cache_for_database(db)
    rid = id(rule)
    if rid in _RULE_PREP_CACHE:
        prep = _RULE_PREP_CACHE[rid]
        _RULE_MASS_INDEX_CACHE[rid] = prep.mass_index
        return prep

    if (rule.base_structure_type or "").upper() != "SMILES" or not rule.base_structure:
        index = unsupported_index(reason="rule has no SMILES base structure")
        prep = RulePrep({}, (), "", 0.0, 0, {}, 0.0, 0.0, index)
        _RULE_PREP_CACHE[rid] = prep
        _RULE_MASS_INDEX_CACHE[rid] = index
        return prep

    _all_rx = sorted(
        {st.site_key for st in (rule.substituent_targets or ()) if st.site_key and st.site_key.startswith("R")},
        key=lambda v: int(v[1:]) if v[1:].isdigit() else 99,
    )
    targets = {st.site_key: st for st in (rule.substituent_targets or ())}
    needed = tuple(site for site in _all_rx if site in (rule.base_structure or "") and site in targets)
    _db_limit_map: dict[int, int] = {}
    if rule.double_bond_limits:
        for dbl in rule.double_bond_limits:
            if int(dbl.c_index) > 0:
                _db_limit_map[int(dbl.c_index)] = int(dbl.max_db)

    min_c_plain_acyl = _MIN_C_PER_PLAIN_ACYL.get(rule.fa_chain, 0)
    raw_options: dict[str, tuple[CandidateOption, ...]] = {}
    for site in needed:
        st = targets[site]
        group = db.substituent_groups.get(st.base_key)
        if group is None:
            continue
        site_options: list[CandidateOption] = []
        seen: set[tuple[str, str, tuple[str, ...]]] = set()
        for sub in group.substituents:
            base_smiles = _pick_direction(sub, st.direction)
            if not base_smiles:
                continue
            carbon_count, double_bond_count = _subkey_composition(sub.sub_key)
            sub_key_text = (sub.sub_key or "").strip()
            if (
                min_c_plain_acyl > 0
                and not sub_key_text.startswith(("O-", "P-"))
                and carbon_count is not None
                and carbon_count < min_c_plain_acyl
            ):
                continue
            if (
                carbon_count is not None
                and double_bond_count is not None
                and carbon_count in _db_limit_map
                and double_bond_count > _db_limit_map[carbon_count]
            ):
                continue

            for modified_smiles, modification_keys in _iter_modified_variants(st, sub.sub_key, base_smiles):
                if getattr(db, 'search_policy', None) is not None:
                    from .rule_selection import allow_variant
                    if not allow_variant(db, rule, st, sub, modification_keys):
                        continue
                dedup_key = (sub.sub_key, modified_smiles, modification_keys)
                if dedup_key in seen:
                    continue
                seen.add(dedup_key)
                option_mass = _cached_smiles_mass(modified_smiles)
                if option_mass == 0.0 and modified_smiles:
                    continue
                isotope_count = _smiles_isotope_count_cache.get(modified_smiles, 0)
                site_options.append(
                    CandidateOption(
                        mass=option_mass,
                        index_mass=0.0,
                        sub_key=sub.sub_key,
                        smiles=modified_smiles,
                        residue_formula=_smiles_to_residue_formula(modified_smiles, sub.sub_key),
                        carbon_count=carbon_count,
                        double_bond_count=double_bond_count,
                        modification_keys=modification_keys,
                        isotope_count=isotope_count,
                    )
                )
        raw_options[site] = tuple(site_options)

    backbone_smiles = _re_rx.sub("[H]", rule.base_structure or "")
    backbone_mass, _, base_isotope_count = _full_smiles_details(backbone_smiles)
    missing = [site for site in needed if not raw_options.get(site)]
    if not needed or missing:
        reason = "rule has no variable sites" if not needed else f"sites have no legal options: {', '.join(missing)}"
        index = unsupported_index(sites=needed, options=raw_options, reason=reason)
        ref_mass = backbone_mass if not needed else 0.0
        prep = RulePrep(raw_options, needed, backbone_smiles, backbone_mass, base_isotope_count, {}, ref_mass, 0.0, index)
        _RULE_PREP_CACHE[rid] = prep
        _RULE_MASS_INDEX_CACHE[rid] = index
        return prep

    reference_indices = {site: 0 for site in needed}
    reference_smiles, reference_mass = _materialize_smiles_and_mass(
        rule, raw_options, reference_indices
    )
    if reference_mass == 0.0:
        index = unsupported_index(sites=needed, options=raw_options, reason="reference SMILES could not be parsed")
        prep = RulePrep(raw_options, needed, backbone_smiles, backbone_mass, base_isotope_count, reference_indices, 0.0, 0.0, index)
        _RULE_PREP_CACHE[rid] = prep
        _RULE_MASS_INDEX_CACHE[rid] = index
        return prep

    # A plain substituent replacement changes the complete molecule by its
    # cached atom-count delta. Applying that delta to the reference molecule
    # reproduces the full SMILES parser's exact float mass while avoiding tens
    # of thousands of repeated graph parses. Modification variants remain on
    # the strict full-molecule path because a replacement can alter an
    # attachment hydrogen (and therefore differ by ~1.008 Da). The complete-
    # molecule validation below remains the final guard for every rule index.
    adjusted_options: dict[str, tuple[CandidateOption, ...]] = {}
    reference_atoms = smiles_to_formula(reference_smiles).to_formula().atoms
    for site in needed:
        adjusted: list[CandidateOption] = []
        reference_option = raw_options[site][reference_indices[site]]
        reference_option_atoms = dict(
            _smiles_formula_atoms_cache.get(reference_option.smiles, ())
        )
        for option_idx, option in enumerate(raw_options[site]):
            if option.modification_keys:
                selected = dict(reference_indices)
                selected[site] = option_idx
                _, changed_mass = _materialize_smiles_and_mass(
                    rule, raw_options, selected
                )
                index_mass = changed_mass - reference_mass
            else:
                changed_atoms = dict(reference_atoms)
                for element, count in reference_option_atoms.items():
                    changed_atoms[element] = changed_atoms.get(element, 0) - count
                for element, count in _smiles_formula_atoms_cache.get(
                    option.smiles, ()
                ):
                    changed_atoms[element] = changed_atoms.get(element, 0) + count
                changed_mass = Formula(changed_atoms).exact_mass()
                index_mass = changed_mass - reference_mass
            adjusted.append(replace(option, index_mass=index_mass))
        adjusted_options[site] = tuple(adjusted)

    validation_error = 0.0
    for selected in _validation_selections(needed, adjusted_options):
        _, actual_mass = _materialize_smiles_and_mass(rule, adjusted_options, selected)
        predicted_mass = reference_mass + sum(
            adjusted_options[site][selected[site]].index_mass for site in needed
        )
        validation_error = max(validation_error, abs(actual_mass - predicted_mass))

    if validation_error > 1e-8:
        index = unsupported_index(
            sites=needed,
            options=adjusted_options,
            reason=f"non-additive rule mass model (max error {validation_error:.3g} Da)",
        )
    else:
        index = build_rule_candidate_index(
            sites=needed,
            options=adjusted_options,
            reference_neutral_mass=reference_mass,
            min_sum_c=rule.min_sum_c,
            max_sum_c=rule.max_sum_c,
            min_sum_u=rule.min_sum_u,
            max_sum_u=rule.max_sum_u,
            validation_error_da=validation_error,
        )

    prep = RulePrep(
        adjusted_options,
        needed,
        backbone_smiles,
        backbone_mass,
        base_isotope_count,
        reference_indices,
        reference_mass,
        validation_error,
        index,
        site_to_pos={s: i for i, s in enumerate(needed)},
        _attr_sites=_compute_attr_sites(needed, adjusted_options),
    )
    _RULE_PREP_CACHE[rid] = prep
    _RULE_MASS_INDEX_CACHE[rid] = index
    return prep


def _full_smiles_and_mass(
    rule: LipidIonCondition,
    prep: RulePrep,
    selected: Mapping[str, int],
) -> tuple[str, float]:
    """Materialise one positional combination (public for differential tests)."""

    return _materialize_smiles_and_mass(rule, prep.options, selected)

# ---------------------------------------------------------------------------
# Precursor m/z range pre-filter
# ---------------------------------------------------------------------------
# For each (rule, adduct) we compute the min/max achievable precursor m/z
# from backbone mass + substituent mass bounds.  This allows the caller to
# skip tasks whose mass range cannot reach the observed precursor m/z,
# cutting ~50-85% of work before any expensive enumeration or MS2 scoring.
# ---------------------------------------------------------------------------

def build_rule_mz_ranges(
    db: DatabaseCondition,
    *,
    gate_ppm: float = 15.0,
    fixed_slop_da: float = 2.0,
) -> dict[tuple[int, str], tuple[float, float]]:
    """Pre-compute achievable precursor m/z [lo, hi] per (rule, adduct).

    Returns a dict keyed by ``(id(rule), adduct_tok)``
    mapping to ``(min_mz, max_mz)`` including generous tolerance.
    
    NOTE: This function also populates _ADDUCT_MZ_INDEX as a side effect,
    which is used by cli.py for O(log n) lookups instead of O(n*m) iteration.
    """
    from .formula import parse_formula as _pf

    ranges: dict[tuple[int, str], tuple[float, float]] = {}

    for rule in db.lipid_ion_conditions:
        if getattr(db, 'enabled_rule_indices', None) is not None and db.rule_index_by_identity[id(rule)] not in db.enabled_rule_indices:
            continue
        if not rule.base_structure or (rule.base_structure_type or "").upper() != "SMILES":
            continue
        prep = _get_rule_prep(db, rule)
        if prep.mass_index.supported:
            min_delta = sum(
                min(option.index_mass for option in prep.options[site])
                for site in prep.needed
            )
            max_delta = sum(
                max(option.index_mass for option in prep.options[site])
                for site in prep.needed
            )
            min_neutral = prep.reference_neutral_mass + min_delta
            max_neutral = prep.reference_neutral_mass + max_delta
        elif not prep.needed:
            # Fixed-structure rule: no candidate index is needed, but its exact
            # precursor range can still be represented by one neutral mass.
            min_neutral, _, _ = _full_smiles_details(_re_rx.sub("[H]", rule.base_structure or ""))
            max_neutral = min_neutral
        else:
            # Correctness-first fallback for an unexpected non-additive rule.
            # A broad range keeps the rule reachable; exact enumeration performs
            # the final check instead of silently dropping it here.
            min_neutral, max_neutral = 0.0, 1_000_000.0
        
        # Compute mz range for each allowed adduct
        _toks: set[str] = set()
        for aic in rule.adduct_ion_conditions:
            for tok in (aic or "").split(";"):
                tok = tok.strip()
                if tok:
                    _toks.add(tok)

        for adduct_tok in _toks:
            if getattr(db, 'search_policy', None) is not None and adduct_tok not in db.search_policy['rules'][db.rule_index_by_identity[id(rule)]]['adducts']:
                continue
            ai = db.adduct_ions.get(adduct_tok)
            if ai is None:
                continue
            adduct_mass = _pf(ai.formula).exact_mass() if (ai.formula or "").strip() else 0.0
            
            min_mz = ion_mz_from_neutral_mass(min_neutral + adduct_mass, ai.charge)
            max_mz = ion_mz_from_neutral_mass(max_neutral + adduct_mass, ai.charge)
            if min_mz > max_mz:
                min_mz, max_mz = max_mz, min_mz
            
            # Use fixed_slop_da to absorb any residual implicit H parsing inaccuracies
            tol = max(abs(min_mz), abs(max_mz)) * gate_ppm * 1e-6 + fixed_slop_da
            ranges[(id(rule), adduct_tok)] = (min_mz - tol, max_mz + tol)

    # P0-1 optimization: build adduct-indexed lookup for fast task filtering.
    # Query path uses bisect + prefix max-hi pruning, which can early-stop
    # scanning for low/medium m/z and avoids full linear scan in most cases.
    global _ADDUCT_MZ_INDEX
    _ADDUCT_MZ_INDEX.clear()
    for (rule_id, adduct_tok), (lo_mz, hi_mz) in ranges.items():
        if adduct_tok not in _ADDUCT_MZ_INDEX:
            _ADDUCT_MZ_INDEX[adduct_tok] = ([], [], [])
        _ADDUCT_MZ_INDEX[adduct_tok][2].append((rule_id, lo_mz, hi_mz))
    
    # Sort each adduct list and build query helper arrays.
    for adduct_tok in _ADDUCT_MZ_INDEX:
        _lo_list, _prefix_max_hi, _entries = _ADDUCT_MZ_INDEX[adduct_tok]
        _entries.sort(key=lambda x: x[1])
        _lo_list[:] = [ent[1] for ent in _entries]
        _prefix_max_hi.clear()
        _cur = float("-inf")
        for _, _, hi in _entries:
            if hi > _cur:
                _cur = hi
            _prefix_max_hi.append(_cur)

    return ranges


@dataclass(frozen=True)
class PrecursorCandidate:
    rule: LipidIonCondition
    adduct: AdductIon
    variables_sub_key: Mapping[str, str]
    variables_smiles: Mapping[str, str]
    variables_formula: Mapping[str, str]
    smiles: str
    neutral_mass: float
    precursor_mz: float
    variables_mass: Mapping[str, float] = field(default_factory=dict)
    variables_modifications: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    isotope_labels: Mapping[str, int] = field(default_factory=dict)
    formula: str = ""
    # A small number of reference spectra provide only a total composition
    # whose precursor mass is exact, while the substituent library cannot
    # realise a chemically supported positional split.  Such candidates must
    # remain explicitly distinguishable from resolved chain candidates.
    candidate_sum_c: int | None = None
    candidate_sum_u: int | None = None
    composition_only: bool = False


@dataclass(frozen=True, slots=True)
class _CandidateOptionView(Mapping[str, object]):
    """Read-only site mapping backed by a lightweight candidate reference."""

    candidate: "PrecursorCandidateRef"
    attribute: str
    omit_empty: bool = False

    def _sites(self) -> tuple[str, ...]:
        if not self.omit_empty:
            return self.candidate.prep.needed
        prep = self.candidate.prep
        attr_sites = getattr(prep, "_attr_sites", None)
        if attr_sites and self.attribute in attr_sites:
            cached = attr_sites[self.attribute]
            if cached is not None:
                return cached
        return tuple(
            site
            for site in self.candidate.prep.needed
            if getattr(self.candidate.option(site), self.attribute)
        )

    def __getitem__(self, site: str):
        if site not in self.candidate.prep.needed:
            raise KeyError(site)
        value = getattr(self.candidate.option(site), self.attribute)
        if self.omit_empty and not value:
            raise KeyError(site)
        return value

    def __iter__(self):
        return iter(self._sites())

    def __len__(self) -> int:
        if not self.omit_empty:
            return len(self.candidate.prep.needed)
        prep = self.candidate.prep
        attr_sites = getattr(prep, "_attr_sites", None)
        if attr_sites and self.attribute in attr_sites:
            cached = attr_sites[self.attribute]
            if cached is not None:
                return len(cached)
        return len(self._sites())

    def __bool__(self) -> bool:
        return len(self) > 0

    def items(self):
        return _CandidateOptionItems(self)


class _CandidateOptionItems(ItemsView):
    """Visit each site once while preserving a live, ordered mapping view."""

    def __iter__(self):
        view = self._mapping
        for site in view.candidate.prep.needed:
            value = getattr(view.candidate.option(site), view.attribute)
            if not view.omit_empty or value:
                yield site, value


class _CandidateSubKeyItems(ItemsView):
    def __iter__(self):
        candidate = self._mapping
        for site in candidate.prep.needed:
            yield site, str(candidate.option(site).sub_key)


@dataclass(frozen=True, slots=True)
class PrecursorCandidateRef(Mapping[str, str]):
    """Compact internal candidate used by the batch worker.

    It preserves the exact positional option tuple and exposes the same
    mapping attributes as :class:`PrecursorCandidate` lazily.  The public
    enumerator continues to return fully materialised candidates unchanged.
    """

    rule: LipidIonCondition
    adduct: AdductIon
    prep: RulePrep
    option_indices: tuple[int, ...]
    neutral_mass: float
    precursor_mz: float
    candidate_sum_c: int | None = None
    candidate_sum_u: int | None = None
    composition_only: bool = False
    is_lightweight_candidate: bool = True
    ppm: float = 0.0

    def option(self, site: str) -> CandidateOption:
        pos = self.prep.site_to_pos.get(site) if self.prep.site_to_pos else None
        if pos is None:
            try:
                pos = self.prep.needed.index(site)
            except ValueError as exc:
                raise KeyError(site) from exc
        return self.prep.options[site][self.option_indices[pos]]

    # Mapping itself is the variables_sub_key view.  This avoids allocating a
    # separate dict for every one of hundreds of thousands of CL candidates.
    def __getitem__(self, site: str) -> str:
        return str(self.option(site).sub_key)

    def __iter__(self):
        return iter(self.prep.needed)

    def __len__(self) -> int:
        return len(self.prep.needed)

    def items(self):
        return _CandidateSubKeyItems(self)

    @property
    def variables_sub_key(self) -> Mapping[str, str]:
        return self

    @property
    def variables_mass(self) -> Mapping[str, float]:
        return _CandidateOptionView(self, "mass")  # type: ignore[return-value]

    @property
    def variables_smiles(self) -> Mapping[str, str]:
        return _CandidateOptionView(self, "smiles")  # type: ignore[return-value]

    @property
    def variables_formula(self) -> Mapping[str, str]:
        return _CandidateOptionView(
            self,
            "residue_formula",
            omit_empty=True,
        )  # type: ignore[return-value]

    @property
    def variables_modifications(self) -> Mapping[str, tuple[str, ...]]:
        return _CandidateOptionView(
            self,
            "modification_keys",
            omit_empty=True,
        )  # type: ignore[return-value]

    @property
    def isotope_labels(self) -> Mapping[str, int]:
        labels: dict[str, int] = {}
        if self.prep.base_isotope_count:
            labels["base"] = int(self.prep.base_isotope_count)
        for site in self.prep.needed:
            isotope_count = int(self.option(site).isotope_count or 0)
            if isotope_count:
                labels[site] = isotope_count
        return labels

    @property
    def smiles(self) -> str:
        selected = dict(zip(self.prep.needed, self.option_indices))
        return _materialize_smiles(self.rule, self.prep.options, selected)

    @property
    def formula(self) -> str:
        return ""


def get_adduct_mz_index() -> dict[str, tuple[list[float], list[float], list[tuple[int, float, float]]]]:
    """Return the P0-1 adduct-indexed m/z lookup.
    
    For each adduct_token, returns (lo_list, prefix_max_hi, entries).
    Used by cli.py to efficiently find all (rule, adduct) pairs whose m/z
    range can cover a given observed precursor m/z.
    """
    return _ADDUCT_MZ_INDEX


def query_adduct_index_by_mz(adduct_tok: str, obs_mz: float) -> list[tuple[int, float, float]]:
    """Query indexed (rule, adduct) ranges that can cover ``obs_mz``.

    Uses bisect on sorted lo_mz and scans backward with a prefix-max-hi
    early-stop condition. This is exact (no false negatives) and faster than
    scanning every interval in most practical distributions.
    """
    block = _ADDUCT_MZ_INDEX.get(adduct_tok)
    if block is None:
        return []

    lo_list, prefix_max_hi, entries = block
    if not lo_list:
        return []

    # Only intervals with lo <= obs_mz are possible candidates.
    idx = bisect.bisect_right(lo_list, obs_mz) - 1
    if idx < 0:
        return []

    out: list[tuple[int, float, float]] = []
    while idx >= 0:
        # If max hi in [0..idx] is still below obs_mz, no earlier interval can match.
        if prefix_max_hi[idx] < obs_mz:
            break
        rid, lo_mz, hi_mz = entries[idx]
        if lo_mz <= obs_mz <= hi_mz:
            out.append((rid, lo_mz, hi_mz))
        idx -= 1
    return out


_subkey_cu_pat = re.compile(r".*?(\d+):(\d+)(?:CHO|COOH)?$")


def _subkey_composition(sub_key: str) -> tuple[int | None, int | None]:
    match = _subkey_cu_pat.match(sub_key or "")
    if match is not None:
        return int(match.group(1)), int(match.group(2))
    try:
        from subkey_chemistry_db import lookup_subkey_chemistry
    except ImportError:
        try:
            from .subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            try:
                from lipid_agent.analysis.subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                lookup_subkey_chemistry = None
    if lookup_subkey_chemistry is not None:
        info = lookup_subkey_chemistry(sub_key or "")
        if info is not None:
            return info[1], info[2]
    return None, None


def _subkey_carbon_count(sub_key: str) -> int | None:
    """Extract the carbon count from a substituent subKey like '16:0', 'O-12:1', 'P-18:1'.

    Returns the integer carbon count, or None if unparseable.
    """
    return _subkey_composition(sub_key)[0]


# Minimum carbon count per plain acyl chain (no O-/P- prefix) for each fa_chain count.
# O-/P- prefix chains are exempt (alkyl/alkenyl ether chains can be shorter).
# NOTE: The dataset contains real short-chain TG like TG(O-5:0/3:0/10:0) where
# the plain acyl chain is only 3C. Do NOT restrict TG (fa_chain=3) acyl chains
# to avoid false negatives. Only DG plain acyl chains have a min of 2C (library default).
_MIN_C_PER_PLAIN_ACYL: dict[int, int] = {
    1: 0,   # MG: no extra restriction
    2: 2,   # DG: each plain acyl chain >= 2 C (library minimum)
    3: 0,   # TG: no extra restriction (short chain TG exist in dataset)
}

@functools.lru_cache(maxsize=16384)
def _smiles_to_residue_formula(smiles: str | None, sub_key: str | None = None) -> str | None:
    """Accurately compute residue formula from substituent SMILES (subtracting 1 connecting H).
    Falls back to _subkey_to_residue_formula if SMILES is absent.
    """
    if smiles:
        try:
            f = smiles_to_formula(smiles)
            if f and f.atoms:
                parts = []
                for elem in ("C", "H", "N", "O", "P", "S"):
                    cnt = f.atoms.get(elem, 0)
                    if elem == "H":
                        cnt -= 1
                    if cnt > 0:
                        parts.append(f"{elem}{cnt}")
                for elem, cnt in sorted(f.atoms.items()):
                    if elem not in {"C", "H", "N", "O", "P", "S"} and cnt > 0:
                        parts.append(f"{elem}{cnt}")
                if parts:
                    return " ".join(parts)
        except Exception:
            pass
    return _subkey_to_residue_formula(sub_key) if sub_key else None


@functools.lru_cache(maxsize=16384)
def _subkey_to_residue_formula(sub_key: str) -> str | None:
    """Best-effort map substituent subKey like '18:1'/'m16:2'/'d18:1' to residue formula.

    This is intentionally lightweight and only meant to provide R1/R2/R3 formulas
    for MS2 expression evaluation.
    """

    m = _subkey_cu_pat.match(sub_key or "")
    if m:
        c = int(m.group(1))
        u = int(m.group(2))
        h = 2 * c - 1 - 2 * u
        if h < 0:
            return None
        return f"C{c} H{h} O1"

    try:
        from subkey_chemistry_db import lookup_subkey_chemistry
    except ImportError:
        try:
            from .subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            try:
                from lipid_agent.analysis.subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                lookup_subkey_chemistry = None
    if lookup_subkey_chemistry is not None:
        info = lookup_subkey_chemistry(sub_key or "")
        if info is not None:
            _, c, u, ox = info
            h = 2 * c - 1 - 2 * u
            o_cnt = 1 + ox
            if h >= 0:
                return f"C{c} H{h} O{o_cnt}"

    return None


def _adduct_tokens(adduct_ion_conditions: tuple[str, ...]) -> list[str]:
    out: set[str] = set()
    for cond in adduct_ion_conditions:
        for tok in (cond or "").split(";"):
            tok = tok.strip()
            if tok:
                out.add(tok)
    return sorted(out)


_APPLY_MODS_CACHE = {}


def _modification_applies(modification, sub_key: str) -> bool:
    if (getattr(modification, "mod_type", "") or "").strip().upper() == "IGNORE":
        return False
    key_filter = getattr(modification, "key_filter", None)
    if key_filter:
        try:
            if re.search(key_filter, sub_key) is None:
                return False
        except re.error:
            return False
    return bool(getattr(modification, "target_structure", ""))


def _apply_one_modification(sub_key: str, smiles: str, modification) -> tuple[str, bool]:
    if not _modification_applies(modification, sub_key):
        return smiles, False
    try:
        changed, count = re.subn(
            modification.target_structure,
            modification.replace_structure or "",
            smiles,
        )
    except re.error:
        return smiles, False
    return changed, count > 0 and changed != smiles


def _iter_modified_variants(st, sub_key: str, base_smiles: str):
    """Yield ``(smiles, applied_mod_keys)`` under the XML variant semantics."""

    modifications = tuple(getattr(st, "modifications", ()) or ())
    mode = (getattr(st, "modification_mode", None) or "combined").strip().lower()

    if mode == "base-and-each":
        yield base_smiles, ()
        for modification in modifications:
            changed, applied = _apply_one_modification(sub_key, base_smiles, modification)
            if applied:
                yield changed, (str(getattr(modification, "mod_key", "") or ""),)
        return

    current = base_smiles
    applied_keys: list[str] = []
    for modification in modifications:
        changed, applied = _apply_one_modification(sub_key, current, modification)
        if applied:
            current = changed
            applied_keys.append(str(getattr(modification, "mod_key", "") or ""))
    yield current, tuple(applied_keys)

def _apply_modifications(sub_key: str, smiles: str, mods) -> str:
    cache_key = (sub_key, smiles, id(mods) if mods else 0)
    if cache_key in _APPLY_MODS_CACHE:
        return _APPLY_MODS_CACHE[cache_key]

    s = smiles
    for m in mods or ():
        changed, applied = _apply_one_modification(sub_key, s, m)
        if applied:
            s = changed
            
    _APPLY_MODS_CACHE[cache_key] = s
    return s


def _pick_direction(sub: Substituent, direction: str) -> str:
    # direction="r" uses rightStructure; "l" uses leftStructure; fallback right.
    if (direction or "").lower().startswith("l"):
        return sub.left_structure or sub.right_structure
    return sub.right_structure or sub.left_structure


def _selection_composition_allowed(
    rule: LipidIonCondition,
    prep: RulePrep,
    selected: Mapping[str, int],
) -> bool:
    total_c = 0
    total_u = 0
    composition_known = True
    for site in prep.needed:
        option = prep.options[site][selected[site]]
        if option.carbon_count is None or option.double_bond_count is None:
            composition_known = False
            continue
        total_c += option.carbon_count
        total_u += option.double_bond_count
    if not composition_known:
        return True
    if rule.min_sum_c is not None and total_c < rule.min_sum_c:
        return False
    if rule.max_sum_c is not None and total_c > rule.max_sum_c:
        return False
    if rule.min_sum_u is not None and total_u < rule.min_sum_u:
        return False
    if rule.max_sum_u is not None and total_u > rule.max_sum_u:
        return False
    return True


def _candidate_from_selection(
    *,
    rule: LipidIonCondition,
    prep: RulePrep,
    selected: Mapping[str, int],
    adduct: AdductIon,
    adduct_mass: float,
    include_formula: bool,
) -> PrecursorCandidate | None:
    if prep.mass_index.supported:
        # The per-site delta model was validated against complete molecular
        # SMILES while the index was built (<=1e-8 Da).  Reusing that exact
        # additive relation avoids parsing every full molecule merely to
        # recover a mass we already know.
        smi = _materialize_smiles(rule, prep.options, selected)
        neutral_mass = prep.reference_neutral_mass + sum(
            prep.options[site][selected[site]].index_mass for site in prep.needed
        )
    else:
        smi, neutral_mass = _full_smiles_and_mass(rule, prep, selected)
        if neutral_mass == 0.0 and smi:
            return None

    formula_text = ""
    if include_formula:
        parsed_mass, formula_text, _ = _full_smiles_details(smi)
        if parsed_mass == 0.0 and smi:
            return None
        # Supported rules keep the deterministic indexed mass.  The parsed
        # value differs only at floating-point summation noise (<1e-9 Da), but
        # feeding that noise back into sorting makes isobaric permutations
        # change order depending on SMILES atom order.
        if not prep.mass_index.supported:
            neutral_mass = parsed_mass

    variables_sub_key: dict[str, str] = {}
    variables_smiles: dict[str, str] = {}
    variables_formula: dict[str, str] = {}
    variables_mass: dict[str, float] = {}
    variables_modifications: dict[str, tuple[str, ...]] = {}
    isotope_labels: dict[str, int] = {}
    if prep.base_isotope_count:
        isotope_labels["base"] = prep.base_isotope_count

    for site in prep.needed:
        option = prep.options[site][selected[site]]
        variables_sub_key[site] = option.sub_key
        variables_smiles[site] = option.smiles
        variables_mass[site] = option.mass
        if option.residue_formula:
            variables_formula[site] = option.residue_formula
        if option.modification_keys:
            variables_modifications[site] = option.modification_keys
        if option.isotope_count:
            isotope_labels[site] = option.isotope_count

    return PrecursorCandidate(
        rule=rule,
        adduct=adduct,
        variables_sub_key=variables_sub_key,
        variables_smiles=variables_smiles,
        variables_formula=variables_formula,
        smiles=smi,
        neutral_mass=neutral_mass,
        precursor_mz=ion_mz_from_neutral_mass(neutral_mass + adduct_mass, adduct.charge),
        variables_mass=variables_mass,
        variables_modifications=variables_modifications,
        isotope_labels=isotope_labels,
        formula=formula_text,
    )


def enumerate_precursor_candidates(
    db: DatabaseCondition,
    rule: LipidIonCondition,
    *,
    adduct_tok: str,
    precursor_mz_obs: float | None = None,
    prune_tol_ppm: float = 500.0,
    tolerance_ppm: float | None = None,
    include_formula: bool = True,
) -> list[PrecursorCandidate]:
    """Query exact candidates with composition buckets and a mass join.

    The production path supplies ``tolerance_ppm``; every exact mass hit is
    materialised and verified without a candidate-count truncation.
    """

    if (rule.base_structure_type or "").upper() != "SMILES" or not rule.base_structure:
        return []
    adduct = db.adduct_ions.get(adduct_tok)
    if adduct is None:
        return []
    if int(adduct.charge) == 0:
        raise ValueError(f"adduct {adduct_tok!r} has charge 0")

    prep = _get_rule_prep(db, rule)
    if precursor_mz_obs is None:
        raise ValueError("precursor_mz_obs is required for exact candidate search")

    observed_mz = float(precursor_mz_obs)
    if observed_mz <= 0.0:
        raise ValueError("precursor_mz_obs must be positive")
    tol_ppm = float(tolerance_ppm if tolerance_ppm is not None else prune_tol_ppm)
    if tol_ppm < 0.0 or tol_ppm >= 1_000_000.0:
        raise ValueError("tolerance_ppm must be in [0, 1e6)")

    from .formula import parse_formula
    from .ms2_match import precursor_ppm_error

    adduct_mass = parse_formula(adduct.formula).exact_mass() if (adduct.formula or "").strip() else 0.0

    if not prep.needed:
        theo_neutral = prep.backbone_mass
        theo_mz = ion_mz_from_neutral_mass(theo_neutral + adduct_mass, adduct.charge)
        if abs(precursor_ppm_error(observed_mz, theo_mz)) <= tol_ppm:
            from .smiles_formula import smiles_to_formula
            f_str = _format_formula(smiles_to_formula(prep.backbone_smiles).atoms) if include_formula else ""
            cand = PrecursorCandidate(
                rule=rule,
                adduct=adduct,
                variables_sub_key={},
                variables_smiles={},
                variables_formula={},
                smiles=prep.backbone_smiles,
                neutral_mass=theo_neutral,
                precursor_mz=theo_mz,
                variables_mass={},
                variables_modifications={},
                isotope_labels={},
                formula=f_str,
            )
            return [cand]
        return []
    ppm_fraction = tol_ppm * 1e-6
    # ppm_error is (obs - theo) / theo, so solve the inequality for the
    # theoretical m/z rather than using the slightly asymmetric ± approximation.
    theoretical_mz_low = observed_mz / (1.0 + ppm_fraction)
    theoretical_mz_high = observed_mz / (1.0 - ppm_fraction)
    neutral_low = neutral_mass_from_ion_mz(theoretical_mz_low, adduct.charge) - adduct_mass
    neutral_high = neutral_mass_from_ion_mz(theoretical_mz_high, adduct.charge) - adduct_mass
    if neutral_low > neutral_high:
        neutral_low, neutral_high = neutral_high, neutral_low

    selections: list[dict[str, int]] = []
    if prep.mass_index.supported:
        # A 1e-9 Da numerical guard is far below any practical ppm tolerance;
        # every materialised hit is checked again using the original ppm function.
        delta_low = neutral_low - prep.reference_neutral_mass - 1e-9
        delta_high = neutral_high - prep.reference_neutral_mass + 1e-9
        for positional in query_rule_candidate_index(
            prep.mass_index,
            substituent_mass_low=delta_low,
            substituent_mass_high=delta_high,
        ):
            selections.append(dict(zip(prep.needed, positional)))
    else:
        # The current library validates as additive.  This path is retained for
        # future special rules and favours correctness over speed: exhaustive,
        # strict ppm filtering, and never a partial result.
        warnings.warn(
            f"exact mass index unavailable for {rule.class_key}/{rule.subclass_key}: "
            f"{prep.mass_index.unsupported_reason}; using exhaustive fallback",
            RuntimeWarning,
            stacklevel=2,
        )
        ranges = [range(len(prep.options[site])) for site in prep.needed]
        for positional in product(*ranges):
            selected = dict(zip(prep.needed, positional))
            if _selection_composition_allowed(rule, prep, selected):
                selections.append(selected)

    candidates: list[tuple[float, tuple[int, ...], PrecursorCandidate]] = []
    for selected in selections:
        candidate = _candidate_from_selection(
            rule=rule,
            prep=prep,
            selected=selected,
            adduct=adduct,
            adduct_mass=adduct_mass,
            include_formula=bool(include_formula),
        )
        if candidate is None:
            continue
        ppm = precursor_ppm_error(observed_mz, candidate.precursor_mz)
        if abs(ppm) <= tol_ppm + 1e-9:
            positional = tuple(selected[site] for site in prep.needed)
            candidates.append((abs(float(ppm)), positional, candidate))

    candidates.sort(key=lambda item: (item[0], item[1]))
    return [candidate for _, _, candidate in candidates]


def enumerate_precursor_candidate_refs(
    db: DatabaseCondition,
    rule: LipidIonCondition,
    *,
    adduct_tok: str,
    precursor_mz_obs: float | None = None,
    prune_tol_ppm: float = 500.0,
    tolerance_ppm: float | None = None,
) -> list[PrecursorCandidateRef] | list[PrecursorCandidate]:
    """Return exact compact candidates for the internal batch worker.

    Supported additive rules avoid complete candidate SMILES and per-candidate
    dictionaries here.  Unsupported/future rules use the unchanged public
    materialiser, so this optimisation can never reduce candidate recall.
    """

    if (rule.base_structure_type or "").upper() != "SMILES" or not rule.base_structure:
        return []
    adduct = db.adduct_ions.get(adduct_tok)
    if adduct is None:
        return []
    if int(adduct.charge) == 0:
        raise ValueError(f"adduct {adduct_tok!r} has charge 0")
    if precursor_mz_obs is None:
        raise ValueError("precursor_mz_obs is required for exact candidate search")

    prep = _get_rule_prep(db, rule)
    if not prep.needed or not prep.mass_index.supported:
        return enumerate_precursor_candidates(
            db,
            rule,
            adduct_tok=adduct_tok,
            precursor_mz_obs=precursor_mz_obs,
            prune_tol_ppm=prune_tol_ppm,
            tolerance_ppm=tolerance_ppm,
            include_formula=False,
        )

    observed_mz = float(precursor_mz_obs)
    if observed_mz <= 0.0:
        raise ValueError("precursor_mz_obs must be positive")
    tol_ppm = float(tolerance_ppm if tolerance_ppm is not None else prune_tol_ppm)
    if tol_ppm < 0.0 or tol_ppm >= 1_000_000.0:
        raise ValueError("tolerance_ppm must be in [0, 1e6)")

    from .ms2_match import precursor_ppm_error

    adduct_mass = (
        parse_formula(adduct.formula).exact_mass()
        if (adduct.formula or "").strip()
        else 0.0
    )
    ppm_fraction = tol_ppm * 1e-6
    theoretical_mz_low = observed_mz / (1.0 + ppm_fraction)
    theoretical_mz_high = observed_mz / (1.0 - ppm_fraction)
    neutral_low = (
        neutral_mass_from_ion_mz(theoretical_mz_low, adduct.charge) - adduct_mass
    )
    neutral_high = (
        neutral_mass_from_ion_mz(theoretical_mz_high, adduct.charge) - adduct_mass
    )
    if neutral_low > neutral_high:
        neutral_low, neutral_high = neutral_high, neutral_low

    positional_hits = query_rule_candidate_index(
        prep.mass_index,
        substituent_mass_low=(
            neutral_low - prep.reference_neutral_mass - 1e-9
        ),
        substituent_mass_high=(
            neutral_high - prep.reference_neutral_mass + 1e-9
        ),
    )
    hits: list[
        tuple[float, tuple[int, ...], PrecursorCandidateRef]
    ] = []
    needed_site_masses = [
        tuple(o.index_mass for o in prep.options[site]) for site in prep.needed
    ]
    ref_nm = float(prep.reference_neutral_mass)
    num_sites = len(prep.needed)
    z_chg = adduct.charge

    if num_sites == 4:
        sm0, sm1, sm2, sm3 = needed_site_masses
        for positional in positional_hits:
            p0, p1, p2, p3 = positional
            neutral_mass = ref_nm + (sm0[p0] + sm1[p1] + sm2[p2] + sm3[p3])
            precursor_mz = ion_mz_from_neutral_mass(neutral_mass + adduct_mass, z_chg)
            ppm = (observed_mz - precursor_mz) / precursor_mz * 1e6
            if abs(ppm) > tol_ppm + 1e-9:
                continue
            candidate = PrecursorCandidateRef(
                rule=rule,
                adduct=adduct,
                prep=prep,
                option_indices=positional,
                neutral_mass=float(neutral_mass),
                precursor_mz=float(precursor_mz),
                ppm=float(ppm),
            )
            hits.append((abs(float(ppm)), positional, candidate))
    elif num_sites == 2:
        sm0, sm1 = needed_site_masses
        for positional in positional_hits:
            p0, p1 = positional
            neutral_mass = ref_nm + (sm0[p0] + sm1[p1])
            precursor_mz = ion_mz_from_neutral_mass(neutral_mass + adduct_mass, z_chg)
            ppm = (observed_mz - precursor_mz) / precursor_mz * 1e6
            if abs(ppm) > tol_ppm + 1e-9:
                continue
            candidate = PrecursorCandidateRef(
                rule=rule,
                adduct=adduct,
                prep=prep,
                option_indices=positional,
                neutral_mass=float(neutral_mass),
                precursor_mz=float(precursor_mz),
                ppm=float(ppm),
            )
            hits.append((abs(float(ppm)), positional, candidate))
    else:
        for positional in positional_hits:
            neutral_mass = ref_nm + sum(
                needed_site_masses[i][positional[i]] for i in range(num_sites)
            )
            precursor_mz = ion_mz_from_neutral_mass(neutral_mass + adduct_mass, z_chg)
            ppm = (observed_mz - precursor_mz) / precursor_mz * 1e6
            if abs(ppm) > tol_ppm + 1e-9:
                continue
            candidate = PrecursorCandidateRef(
                rule=rule,
                adduct=adduct,
                prep=prep,
                option_indices=positional,
                neutral_mass=float(neutral_mass),
                precursor_mz=float(precursor_mz),
                ppm=float(ppm),
            )
            hits.append((abs(float(ppm)), positional, candidate))

    hits.sort()  # total order on (abs(ppm), positional); positional is strictly unique
    return [candidate for _, _, candidate in hits]


def _validated_total_composition_reference(
    prep: RulePrep,
) -> tuple[int, int] | None:
    """Return the reference total C:U when the rule is a strict CH2/H2 series.

    A total-composition candidate is safe only when every indexed option in
    every site follows the exact homologous relation

        delta_mass = delta_C * mass(CH2) - delta_U * mass(H2)

    relative to that site's reference option.  Modification variants that add
    any other atoms therefore fail validation and cannot use this fallback.
    """

    if not prep.mass_index.supported or not prep.needed:
        return None

    total_c = 0
    total_u = 0
    for site in prep.needed:
        options = prep.options.get(site) or ()
        if not options:
            return None
        reference_index = int(prep.reference_indices.get(site, 0))
        if reference_index < 0 or reference_index >= len(options):
            return None
        reference = options[reference_index]
        if reference.carbon_count is None or reference.double_bond_count is None:
            return None
        total_c += int(reference.carbon_count)
        total_u += int(reference.double_bond_count)

        homologous_options = 0
        for option in options:
            if option.carbon_count is None or option.double_bond_count is None:
                return None
            expected_delta = (
                float(reference.index_mass)
                + (int(option.carbon_count) - int(reference.carbon_count)) * _CH2_EXACT_MASS
                - (int(option.double_bond_count) - int(reference.double_bond_count)) * _H2_EXACT_MASS
            )
            if abs(float(option.index_mass) - expected_delta) <= 1e-8:
                homologous_options += 1

        # A malformed individual substituent must not invalidate an otherwise
        # exact homologous rule.  The current aldehyde/carboxylic groups each
        # contain one 7:2 entry whose structure mass is one CH2 above its key.
        # Require at least 98% agreement so this remains a rule-level mass
        # invariant, not a permissive fit to a handful of options.
        if homologous_options / len(options) < 0.98:
            return None

    return total_c, total_u


def enumerate_unresolved_total_candidates(
    db: DatabaseCondition,
    rule: LipidIonCondition,
    *,
    adduct_tok: str,
    precursor_mz_obs: float,
    tolerance_ppm: float,
) -> list[PrecursorCandidate]:
    """Infer exact total-composition candidates without inventing chain splits.

    This correctness fallback is intentionally narrower than ordinary
    precursor enumeration.  It is used only by callers that explicitly permit
    an unresolved total composition (currently TG).  Returned candidates have
    no R1/R2/R3 bindings, so chain-dependent product ions cannot be evaluated
    and no positional chain identity is fabricated.
    """

    adduct = db.adduct_ions.get(adduct_tok)
    if adduct is None or int(adduct.charge) == 0:
        return []
    prep = _get_rule_prep(db, rule)
    reference_composition = _validated_total_composition_reference(prep)
    if reference_composition is None:
        return []

    min_c = rule.min_sum_c
    max_c = rule.max_sum_c
    min_u = rule.min_sum_u
    max_u = rule.max_sum_u
    if None in (min_c, max_c, min_u, max_u):
        return []

    adduct_mass = parse_formula(adduct.formula).exact_mass() if (adduct.formula or "").strip() else 0.0
    observed_mz = float(precursor_mz_obs)
    reference_c, reference_u = reference_composition
    hits: list[tuple[float, int, int, PrecursorCandidate]] = []

    def _composition_label(sum_c: int, sum_u: int) -> str:
        subclass = str(getattr(rule, "subclass_key", "") or "")
        prefix = ""
        suffix = ""
        if subclass == "alkyl-acyl":
            prefix = "O-"
        elif subclass == "alkenyl-acyl":
            prefix = "P-"
        elif subclass == "aldehyde":
            suffix = "CHO"
        elif subclass == "carboxylic":
            suffix = "COOH"
        return f"{prefix}{sum_c}:{sum_u}{suffix}"

    for sum_c in range(int(min_c), int(max_c) + 1):
        for sum_u in range(int(min_u), int(max_u) + 1):
            # This is only a molecular-level sanity bound.  Per-chain double
            # bond limits are deliberately not applied because the whole point
            # is to represent a valid total whose positional split is unknown.
            if sum_c <= 0 or sum_u < 0 or sum_u > sum_c:
                continue
            neutral_mass = (
                float(prep.reference_neutral_mass)
                + (sum_c - reference_c) * _CH2_EXACT_MASS
                - (sum_u - reference_u) * _H2_EXACT_MASS
            )
            theoretical_mz = ion_mz_from_neutral_mass(
                neutral_mass + adduct_mass,
                adduct.charge,
            )
            ppm = (observed_mz - theoretical_mz) / theoretical_mz * 1e6
            if abs(ppm) > float(tolerance_ppm) + 1e-9:
                continue
            candidate = PrecursorCandidate(
                rule=rule,
                adduct=adduct,
                # SUM is metadata, not a positional chain binding.  Product
                # expressions require R1/R2/R3 and therefore remain unresolved.
                variables_sub_key={"SUM": _composition_label(sum_c, sum_u)},
                variables_smiles={},
                variables_formula={},
                smiles="",
                neutral_mass=neutral_mass,
                precursor_mz=theoretical_mz,
                variables_mass={},
                candidate_sum_c=sum_c,
                candidate_sum_u=sum_u,
                composition_only=True,
            )
            hits.append((abs(float(ppm)), sum_c, sum_u, candidate))

    hits.sort(key=lambda item: (item[0], item[1], item[2]))
    return [candidate for _, _, _, candidate in hits]


def filter_candidates_by_precursor(
    candidates: Iterable[PrecursorCandidate],
    *,
    precursor_mz_obs: float,
    tol_ppm: float,
):
    from .ms2_match import precursor_ppm_error

    for c in candidates:
        ppm = getattr(c, 'ppm', None)
        if ppm is None:
            ppm = precursor_ppm_error(precursor_mz_obs, c.precursor_mz)
        if abs(ppm) <= tol_ppm + 1e-9:
            yield c, ppm
