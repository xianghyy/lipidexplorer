from __future__ import annotations

"""Exact-semantics batch front-end for the Rulelib MS2 scorer.

The scalar aggregation formula remains in :func:`score_rule_by_ms2`.  This
module only computes the candidate -> observed-peak layout in columns, calls
the scalar scorer for the first candidate of every layout, and reuses that
scalar core exactly as the existing aggregation cache does.

NumPy is optional.  Unsupported rules, small jobs, missing NumPy, or any
runtime validation failure return ``None`` so the caller can use the original
candidate-by-candidate path.
"""

import os
import re
from dataclasses import dataclass, field, replace
from typing import Iterable, Mapping, Sequence

try:  # Rulelib remains usable in environments without NumPy.
    import numpy as np

except Exception:  # pragma: no cover - exercised only in minimal deployments
    np = None  # type: ignore[assignment]

from .formula import _ELECTRON_MASS, Formula, parse_formula, neutral_mass_from_ion_mz
from .smiles_formula import smiles_to_formula, _smiles_atom_items
from .model import AdductIon, LipidIonCondition, ProductIon
from .ms2_match import (
    ExprContext,
    RuleMs2Score,
    _EXPR_REFERENCE_CACHE,
    _best_peak_match,
    _build_peak_index,
    _expression_variable_coefficients,
    _first_nl_node,
    _normalized_ion_filter,
    _theoretical_mz_from_product_ion,
    _precursor_source_atoms,
    _direct_expression_atom_formula,
    _PreparedScoreSpectrum,
    _score_spectrum_is_current,
    score_rule_by_ms2,
)
from .predict_schema import Ms2Peak
from .precursor_candidate import PrecursorCandidateRef

try:
    from .ms2_kernel import numba_nearest_peaks, precompute_peaks_tuple, numba_group_layouts
except Exception:
    try:
        from ms2_kernel import numba_nearest_peaks, precompute_peaks_tuple, numba_group_layouts
    except Exception:
        numba_nearest_peaks = None
        precompute_peaks_tuple = None
        numba_group_layouts = None



_DISABLE_VALUES = {"0", "false", "no", "off"}
_MIN_CANDIDATES = 8
_MIN_CANDIDATE_TARGETS = 64


class _BatchFallback(RuntimeError):
    """Internal signal that the complete rule task must use scalar scoring."""


@dataclass(frozen=True, slots=True)
class _TargetPlan:
    product_index: int
    product: ProductIon
    coefficients: tuple[tuple[str, int], ...]
    reference_result: float | None
    reference_masses: tuple[tuple[str, float], ...]
    reference_mz: float
    charge: int


@dataclass(slots=True)
class _MaterializationBatch:
    rule: LipidIonCondition
    ms2_peaks: tuple[Ms2Peak, ...]
    product_tol_ppm: float
    product_threshold: float
    adduct_ion: AdductIon
    chain_mode: str
    # Entries are stored without the process-local rule scope.  A parent
    # process can therefore recreate the exact reference relation used by a
    # worker before materialising selected candidates.
    reference_entries: tuple[
        tuple[
            str,
            tuple[object, object],
            float,
            tuple[tuple[str, float], ...],
            tuple[tuple[str, int], ...],
        ],
        ...,
    ]
    # Consecutive targets for a first-layout representative have the same
    # immutable bindings. Retain only that candidate, never the entire batch.
    _exact_context_entry: tuple[PrecursorCandidateRef, ExprContext] | None = field(
        default_factory=lambda: None, init=False, repr=False, compare=False
    )
    spectrum_context: _PreparedScoreSpectrum | None = None
@dataclass(frozen=True, slots=True)
class _DeferredRuleMs2Score:
    """Compact score record used only until the final ranked candidates exist.

    The scalar values and matched evidence are the exact first-layout template,
    just as in the original aggregation-cache path.  Slots avoid constructing a
    large ``__dict__``-backed :class:`RuleMs2Score` for every member of a very
    large four-chain candidate set.
    """

    rule: LipidIonCondition
    matched_ions: int
    total_theoretical_ions: int
    id_score: float
    intensity_fraction: float
    intensity_score: float
    total_score: float
    candidate_sum_c: int | None
    candidate_sum_u: int | None
    variables_sub_key: Mapping[str, str] | None
    candidate_smiles: str | None
    isotope_labels: Mapping[str, int] | None
    strict_scoring: Mapping[str, object] | None
    matched: tuple
    composition_only: bool
    batch: _MaterializationBatch
    candidate: object

    @classmethod
    def from_template(
        cls,
        template: RuleMs2Score,
        batch: _MaterializationBatch,
        candidate: object,
    ) -> "_DeferredRuleMs2Score":
        sum_c = getattr(candidate, "candidate_sum_c", None)
        sum_u = getattr(candidate, "candidate_sum_u", None)
        return cls(
            rule=template.rule,
            matched_ions=int(template.matched_ions),
            total_theoretical_ions=int(template.total_theoretical_ions),
            id_score=template.id_score,
            intensity_fraction=template.intensity_fraction,
            intensity_score=template.intensity_score,
            total_score=template.total_score,
            candidate_sum_c=(int(sum_c) if sum_c is not None else None),
            candidate_sum_u=(int(sum_u) if sum_u is not None else None),
            variables_sub_key=_candidate_mapping(candidate, "variables_sub_key"),
            # These fields are not read until JSON construction, after the
            # selected Top-N has been exactly materialised.
            candidate_smiles=None,
            isotope_labels=None,
            strict_scoring=template.strict_scoring,
            matched=template.matched,
            composition_only=False,
            batch=batch,
            candidate=candidate,
        )


def _candidate_mapping(candidate: object, name: str) -> Mapping | None:
    value = getattr(candidate, name, None)
    return value if value else None


def _score_one(
    batch: _MaterializationBatch,
    candidate: object,
    *,
    aggregation_cache: dict[tuple, RuleMs2Score] | None,
    theoretical_mz_cache: dict[tuple, tuple[float, ...]] | None = None,
    peak_match_cache: dict[float, Ms2Peak | None] | None = None,
) -> RuleMs2Score:
    sum_c = getattr(candidate, "candidate_sum_c", None)
    sum_u = getattr(candidate, "candidate_sum_u", None)
    return score_rule_by_ms2(
        batch.rule,
        ms2_peaks=batch.ms2_peaks,
        product_tol_ppm=batch.product_tol_ppm,
        product_threshold=batch.product_threshold,
        adduct_ion=batch.adduct_ion,
        variables=_candidate_mapping(candidate, "variables_formula"),
        variables_smiles=_candidate_mapping(candidate, "variables_smiles"),
        variables_mass=_candidate_mapping(candidate, "variables_mass"),
        variables_sub_key=_candidate_mapping(candidate, "variables_sub_key"),
        variables_modifications=_candidate_mapping(candidate, "variables_modifications"),
        candidate_smiles=getattr(candidate, "smiles", None),
        sum_c=(int(sum_c) if sum_c is not None else None),
        sum_u=(int(sum_u) if sum_u is not None else None),
        chain_mode=batch.chain_mode,
        aggregation_cache=aggregation_cache,
        isotope_labels=_candidate_mapping(candidate, "isotope_labels"),
        theoretical_mz_cache=theoretical_mz_cache,
        peak_match_cache=peak_match_cache,
        composition_only=bool(getattr(candidate, "composition_only", False)),
        _spectrum_context=batch.spectrum_context,
    )


def _semantic_matched(score: RuleMs2Score) -> tuple[tuple, ...]:
    return tuple(
        sorted(
            (
                str(item.product_key),
                str(item.expression),
                item.charge,
                float(item.observed_mz).hex(),
                float(item.intensity).hex(),
            )
            for item in score.matched
        )
    )


def materialize_deferred_score(score: RuleMs2Score) -> RuleMs2Score:
    """Replace a batch score's shared evidence with exact candidate details.

    Scalar fields deliberately remain those of the first candidate of the
    layout, matching the pre-existing aggregation-cache behaviour.  Only the
    candidate-specific theoretical m/z, ppm, and MatchedIon display order are
    taken from the original scalar scorer.
    """

    if not isinstance(score, _DeferredRuleMs2Score):
        return score

    batch = score.batch
    # Always restore the handful of expression-reference entries.  A serial
    # caller can clear process-local scorer caches between batch creation and
    # final materialisation without changing the exact result.
    scope = id(batch.rule)
    for expression, adduct_identity, result, masses, coefficients in batch.reference_entries:
        _EXPR_REFERENCE_CACHE[(scope, expression, adduct_identity)] = (
            float(result),
            tuple(masses),
            tuple(coefficients),
        )

    exact = _score_one(
        batch,
        score.candidate,
        aggregation_cache=None,
        theoretical_mz_cache={},
        peak_match_cache={},
    )
    if (
        int(exact.matched_ions) != int(score.matched_ions)
        or int(exact.total_theoretical_ions) != int(score.total_theoretical_ions)
        or _semantic_matched(exact) != _semantic_matched(score)
    ):
        raise RuntimeError(
            "batch MS2 materialisation layout mismatch for "
            f"{batch.rule.class_key}/{batch.rule.subclass_key}"
        )
    return replace(
        exact,
        # Retain the scalar aggregation fields from the first candidate of the
        # layout.  This is the existing scorer's cache behaviour and therefore
        # part of the baseline being preserved.
        matched_ions=score.matched_ions,
        total_theoretical_ions=score.total_theoretical_ions,
        id_score=score.id_score,
        intensity_fraction=score.intensity_fraction,
        intensity_score=score.intensity_score,
        total_score=score.total_score,
        strict_scoring=score.strict_scoring,
        candidate_sum_c=score.candidate_sum_c,
        candidate_sum_u=score.candidate_sum_u,
        matched=exact.matched,
        variables_sub_key=exact.variables_sub_key,
        candidate_smiles=exact.candidate_smiles,
        isotope_labels=exact.isotope_labels,
    )


def _parent_filter_allows(
    product: ProductIon,
    product_by_key: Mapping[str, ProductIon],
    adduct_ion: AdductIon,
) -> bool:
    if not product.parent_key:
        return True
    parent = product_by_key.get(product.parent_key)
    if parent is None or not parent.ion_filter:
        return True
    tokens = {
        token.strip()
        for token in re.split(r"[;,]", parent.ion_filter)
        if token.strip()
    }
    normalized = {
        token if token.startswith(("+", "-")) else "+" + token
        for token in tokens
    }
    return not normalized or adduct_ion.ion_key in normalized


def _compile_plans(
    rule: LipidIonCondition,
    adduct_ion: AdductIon,
    first_candidate: object,
    candidates: Sequence[object] = (),
) -> tuple[tuple[_TargetPlan, ...], tuple[tuple, ...]]:
    # Structural candidate variants can change expression semantics in ways a
    # linear mass plan must not approximate.
    if any(
        (getattr(mod, "mod_type", "") or "").strip().upper() != "IGNORE"
        for target in (rule.substituent_targets or ())
        for mod in (getattr(target, "modifications", ()) or ())
    ):
        raise _BatchFallback("structural modification")

    variables_mass = _candidate_mapping(first_candidate, "variables_mass")
    if not variables_mass:
        raise _BatchFallback("candidate has no exact variable masses")

    product_by_key = {
        product.product_key: product
        for product in rule.product_ions
        if product.product_key
    }
    scope = id(rule)
    adduct_charge = int(adduct_ion.charge or 0)
    context = ExprContext(
        adduct_ion=adduct_ion,
        variables=_candidate_mapping(first_candidate, "variables_formula"),
        parent_mass_by_key={},
        variables_sub_key=_candidate_mapping(first_candidate, "variables_sub_key"),
        variables_smiles=_candidate_mapping(first_candidate, "variables_smiles"),
        variables_mass=variables_mass,
        expression_cache_scope=scope,
        substituent_targets_by_site={
            target.site_key: target
            for target in (rule.substituent_targets or ())
            if getattr(target, "site_key", None)
        },
        source_atoms=_precursor_source_atoms(getattr(first_candidate,'smiles',None),adduct_ion),
    )

    # Prove element feasibility for the whole linear plan, not just eight
    # sampled candidates. Otherwise batching could reintroduce a fixed C19 or
    # N3 diagnostic into a C18 or N1 member after the scalar guard rejected it.
    prep = getattr(first_candidate, "prep", None)
    site_names = set(re.findall(r"\$\{(R\d+)\}", rule.base_structure or ""))
    option_atoms = {}
    reference_atoms = {}
    site_indices_map = {}
    site_opt_atoms = {}
    use_fast_prep = (
        prep is not None
        and candidates
        and hasattr(first_candidate, "option_indices")
        and all(hasattr(c, "option_indices") for c in candidates[:10])
    )

    if use_fast_prep:
        for site in site_names:
            reference_smiles = (context.variables_smiles or {}).get(site)
            if not reference_smiles:
                raise _BatchFallback("missing reference element composition")
            reference_atoms[site] = dict(smiles_to_formula(reference_smiles).atoms)
            opts = prep.options.get(site, ())
            if not opts:
                raise _BatchFallback("missing option element composition")
            site_pos = prep.needed.index(site)
            site_indices_map[site] = np.fromiter(
                (c.option_indices[site_pos] for c in candidates),
                dtype=np.int32,
                count=len(candidates),
            )
            _prep_key = (id(prep), site)
            if _prep_key not in _PREP_SITE_OPT_CACHE:
                _PREP_SITE_OPT_CACHE[_prep_key] = [dict(_smiles_atom_items(o.smiles)) for o in opts]
            site_opt_atoms[site] = _PREP_SITE_OPT_CACHE[_prep_key]
            option_atoms[site] = site_opt_atoms[site]
    else:
        candidate_bindings = [_candidate_mapping(c, "variables_smiles") or {} for c in candidates]
        joined_atoms = {}
        for site in site_names:
            reference_smiles = (context.variables_smiles or {}).get(site)
            if not reference_smiles:
                raise _BatchFallback("missing reference element composition")
            reference_atoms[site] = dict(smiles_to_formula(reference_smiles).atoms)
            if prep is not None and not candidates:
                smiles_options = {o.smiles for o in prep.options.get(site, ())}
            else:
                smiles_options = {binding.get(site) for binding in candidate_bindings}
            if not smiles_options or None in smiles_options:
                raise _BatchFallback("missing option element composition")
            option_atoms[site] = [dict(smiles_to_formula(s).atoms) for s in smiles_options]
            if candidates:
                lookup = {s: dict(smiles_to_formula(s).atoms) for s in smiles_options}
                joined_atoms[site] = [lookup[binding[site]] for binding in candidate_bindings]

    joined_deltas = {}

    def prove_atom_bounds(product, coefficients, reference_mz):
        if context.source_atoms is None:
            raise _BatchFallback("missing precursor element composition")
        smiles = tuple(sorted((context.variables_smiles or {}).items()))
        formulas = tuple(sorted((context.variables or {}).items()))
        adduct_formula = adduct_ion.formula if "$AI" in product.expression else None
        atoms = _direct_expression_atom_formula(product.expression, smiles, formulas, adduct_formula)
        mass = neutral_mass_from_ion_mz(reference_mz, product.charge or 1)
        if atoms is None or abs(Formula(dict(atoms)).exact_mass() - mass) > 1e-7:
            raise _BatchFallback("unproved direct element expression")
        product_atoms = dict(atoms)
        coef = dict(coefficients)
        base_counts = {site: len(re.findall(r"\$\{" + site + r"\}", rule.base_structure or "")) for site in site_names}
        elements = set(product_atoms) | set(context.source_atoms)
        elements.update(e for options in option_atoms.values() for a in options for e in a)
        for element in elements:
            if candidates:
                product_counts = np.full(len(candidates), product_atoms.get(element, 0), dtype=np.int64)
                remaining_counts = np.full(len(candidates), context.source_atoms.get(element, 0) - product_atoms.get(element, 0), dtype=np.int64)
                for site in site_names:
                    delta = joined_deltas.get((site, element))
                    if delta is None:
                        if site in site_indices_map:
                            ref_c = reference_atoms[site].get(element, 0)
                            lut = np.array([a.get(element, 0) - ref_c for a in site_opt_atoms[site]], dtype=np.int64)
                            delta = lut[site_indices_map[site]]
                        else:
                            delta = np.asarray([a.get(element, 0) - reference_atoms[site].get(element, 0) for a in joined_atoms[site]], dtype=np.int64)
                        joined_deltas[(site, element)] = delta
                    product_counts += coef.get(site, 0) * delta
                    remaining_counts += (base_counts[site] - coef.get(site, 0)) * delta
                if np.any(product_counts < 0) or (element != "H" and np.any(remaining_counts < 0)):
                    raise _BatchFallback("element applicability varies or is not proven")
                continue
            product_min = product_atoms.get(element, 0)
            remaining_min = context.source_atoms.get(element, 0) - product_atoms.get(element, 0)
            for site in site_names:
                deltas = [a.get(element, 0) - reference_atoms[site].get(element, 0) for a in option_atoms[site]]
                product_min += min(coef.get(site, 0) * d for d in deltas)
                remaining_min += min((base_counts[site] - coef.get(site, 0)) * d for d in deltas)
            if product_min < 0 or (element != "H" and remaining_min < 0):
                raise _BatchFallback("element applicability varies or is not proven")

    plans: list[_TargetPlan] = []
    references: dict[tuple[str, tuple[object, object]], tuple] = {}
    for product_index, product in enumerate(rule.product_ions):
        charge = int(product.charge or 1)
        if adduct_charge > 0 and charge < 0:
            continue
        if adduct_charge < 0 and charge > 0:
            continue
        if not _parent_filter_allows(product, product_by_key, adduct_ion):
            continue
        if product.ion_filter:
            allowed = _normalized_ion_filter(product.ion_filter)
            if allowed and adduct_ion.ion_key not in allowed:
                continue
        if product.sub_mod_filter:
            raise _BatchFallback("subModFilter target")
        if product.sub_key_filter:
            choices=[s.strip().rsplit('@',1) for s in product.sub_key_filter.split(';') if s.strip()]
            if not choices or any(len(choice)!=2 or not re.fullmatch(r'R\d+',choice[1]) for choice in choices):
                continue
            flags=[any((_candidate_mapping(c,'variables_sub_key') or {}).get(site)==key for key,site in choices) for c in candidates]
            if not flags or not any(flags):
                continue
            if not all(flags):
                raise _BatchFallback('member-specific target')
        if product.parent_key and _first_nl_node(product.expression or "") is not None:
            raise _BatchFallback("parent neutral-loss target")

        coefficients = _expression_variable_coefficients(product.expression or "")
        if not coefficients and "${R" in (product.expression or ""):
            # A cancelled/nested variable expression is not covered by the
            # simple top-level linear plan.
            raise _BatchFallback("non-linear or cancelled variable expression")
        if any(name not in variables_mass for name, _ in coefficients):
            raise _BatchFallback("incomplete variable masses")

        values = tuple(_theoretical_mz_from_product_ion(product, context))
        if len(values) != 1:
            raise _BatchFallback("target count is not exactly one")
        prove_atom_bounds(product,coefficients,values[0])

        reference_result: float | None = None
        reference_masses: tuple[tuple[str, float], ...] = ()
        if coefficients:
            adduct_mass = None
            if "$AI" in (product.expression or ""):
                adduct_mass = (
                    parse_formula(adduct_ion.formula).exact_mass()
                    if (adduct_ion.formula or "").strip()
                    else 0.0
                )
            adduct_identity: tuple[object, object] = (
                adduct_ion.ion_key,
                adduct_mass,
            )
            reference = _EXPR_REFERENCE_CACHE.get(
                (scope, product.expression, adduct_identity)
            )
            if reference is None or tuple(reference[2]) != tuple(coefficients):
                raise _BatchFallback("expression has no validated linear reference")
            reference_result = float(reference[0])
            reference_masses = tuple(reference[1])
            references[(product.expression, adduct_identity)] = (
                product.expression,
                adduct_identity,
                reference_result,
                reference_masses,
                tuple(coefficients),
            )

        plans.append(
            _TargetPlan(
                product_index=product_index,
                product=product,
                coefficients=tuple(coefficients),
                reference_result=reference_result,
                reference_masses=reference_masses,
                reference_mz=float(values[0]),
                charge=charge,
            )
        )

    if not plans:
        raise _BatchFallback("no active scalar targets")
    return tuple(plans), tuple(references.values())


def _mass_columns(
    candidates: Sequence[object],
    plans: Sequence[_TargetPlan],
) -> dict[str, "np.ndarray"]:
    names = sorted(
        {name for plan in plans for name, _ in plan.coefficients},
        key=lambda name: int(name[1:]) if name[1:].isdigit() else name,
    )
    columns: dict[str, np.ndarray] = {}
    c0 = candidates[0] if candidates else None
    prep = getattr(c0, "prep", None)
    use_fast_mass = (
        prep is not None
        and hasattr(c0, "option_indices")
        and all(hasattr(c, "option_indices") for c in candidates[:10])
    )
    for name in names:
        try:
            if use_fast_mass and name in prep.options and name in prep.needed:
                pos = prep.needed.index(name)
                lut = np.array([float(o.mass) for o in prep.options[name]], dtype=np.float64)
                indices = np.fromiter((c.option_indices[pos] for c in candidates), dtype=np.int32, count=len(candidates))
                column = lut[indices]
            else:
                column = np.fromiter(
                    (
                        float(candidate.option(name).mass)
                        if bool(getattr(candidate, "is_lightweight_candidate", False))
                        else float(getattr(candidate, "variables_mass")[name])
                        for candidate in candidates
                    ),
                    dtype=np.float64,
                    count=len(candidates),
                )
        except (KeyError, TypeError, ValueError, AttributeError) as exc:
            raise _BatchFallback("incomplete candidate mass column") from exc
        if not bool(np.all(np.isfinite(column))):
            raise _BatchFallback("non-finite candidate mass")
        columns[name] = column
    return columns


def _vector_theory(
    plan: _TargetPlan,
    mass_columns: Mapping[str, "np.ndarray"],
    count: int,
) -> tuple["np.ndarray", "np.ndarray"]:
    if not plan.coefficients:
        theory = np.full(count, plan.reference_mz, dtype=np.float64)
        return theory, np.full(count, 1e-12, dtype=np.float64)

    assert plan.reference_result is not None
    neutral = np.full(count, plan.reference_result, dtype=np.float64)
    scale = np.full(count, abs(plan.reference_result), dtype=np.float64)
    for (name, reference_mass), (_, coefficient) in zip(
        plan.reference_masses,
        plan.coefficients,
    ):
        masses = mass_columns[name]
        term = float(coefficient) * (masses - float(reference_mass))
        neutral = neutral + term
        scale = scale + abs(float(coefficient)) * (
            np.abs(masses) + abs(float(reference_mass))
        )

    z = abs(int(plan.charge or 1))
    if plan.charge > 0:
        theory = (neutral - z * _ELECTRON_MASS) / z
    else:
        theory = (neutral + z * _ELECTRON_MASS) / z
    if not bool(np.all(np.isfinite(theory))):
        raise _BatchFallback("non-finite theoretical m/z")

    # IEEE-754 forward-error envelope with a deliberately large safety factor.
    # The observed worst difference in current rules is ~1e-13 Da; the 1e-9 Da
    # floor leaves four additional orders of magnitude before a scalar boundary
    # decision is trusted.
    eps = np.finfo(np.float64).eps
    guard = np.maximum(
        1e-9,
        (1024.0 * eps / z)
        * (scale + np.abs(neutral) + np.abs(theory) + 1.0),
    )
    return theory, guard


def _nearest_peak_indices(
    theory: "np.ndarray",
    peaks: Sequence[Ms2Peak],
    tolerance_ppm: float,
    guard: "np.ndarray",
    peaks_tuple: tuple | None = None,
) -> tuple["np.ndarray", "np.ndarray"]:
    count = len(theory)
    if not peaks:
        return (
            np.full(count, -1, dtype=np.int32),
            np.zeros(count, dtype=np.bool_),
        )

    if numba_nearest_peaks is not None:
        if peaks_tuple is None:
            peaks_tuple = precompute_peaks_tuple(peaks)
        unique_observed, unique_original, observed = peaks_tuple
        return numba_nearest_peaks(
            theory,
            unique_observed,
            unique_original,
            observed,
            float(tolerance_ppm),
            guard,
        )

    observed = np.asarray([float(peak.mz) for peak in peaks], dtype=np.float64)
    original = np.arange(len(observed), dtype=np.int64)
    order = np.lexsort((original, observed))
    sorted_observed = observed[order]
    unique_observed, starts = np.unique(sorted_observed, return_index=True)
    unique_original = np.minimum.reduceat(order, starts)

    position = np.searchsorted(unique_observed, theory, side="left")
    left = np.maximum(position - 1, 0)
    right = np.minimum(position, len(unique_observed) - 1)
    left_distance = np.abs(unique_observed[left] - theory)
    right_distance = np.abs(unique_observed[right] - theory)
    take_right = (right_distance < left_distance) | (
        (right_distance == left_distance)
        & (unique_original[right] < unique_original[left])
    )
    chosen = np.where(take_right, right, left)
    chosen_original = unique_original[chosen]
    distance = np.abs(observed[chosen_original] - theory)
    tolerance_da = np.abs(theory) * float(tolerance_ppm) * 1e-6
    matched = (theory > 0.0) & (distance <= tolerance_da)
    result = np.where(matched, chosen_original, -1).astype(np.int32)

    both_sides = (position > 0) & (position < len(unique_observed))
    near_midpoint = both_sides & (
        np.abs(left_distance - right_distance) <= (2.0 * guard)
    )
    near_tolerance = np.abs(distance - tolerance_da) <= guard
    ambiguous = (theory > 0.0) & (near_midpoint | near_tolerance)
    return result, ambiguous


def _exact_context(batch: _MaterializationBatch, candidate: object) -> ExprContext:
    # The internal reference is immutable during scoring. Public/duck-typed
    # candidates keep their original live mappings and fresh-context behavior.
    immutable_reference = type(candidate) is PrecursorCandidateRef
    if immutable_reference:
        entry = batch._exact_context_entry
        if entry is not None and entry[0] is candidate:
            return entry[1]

    def bindings(name: str) -> Mapping | None:
        value = _candidate_mapping(candidate, name)
        return dict(value) if immutable_reference and value is not None else value

    context = ExprContext(
        adduct_ion=batch.adduct_ion,
        variables=bindings("variables_formula"),
        parent_mass_by_key={},
        variables_sub_key=bindings("variables_sub_key"),
        variables_smiles=bindings("variables_smiles"),
        variables_mass=bindings("variables_mass"),
        expression_cache_scope=id(batch.rule),
        substituent_targets_by_site={
            target.site_key: target
            for target in (batch.rule.substituent_targets or ())
            if getattr(target, "site_key", None)
        },
        source_atoms=_precursor_source_atoms(getattr(candidate,'smiles',None),batch.adduct_ion),
    )
    if immutable_reference:
        batch._exact_context_entry = (candidate, context)
    else:
        batch._exact_context_entry = None
    return context


def _exact_peak_position(
    plan: _TargetPlan,
    candidate: object,
    *,
    batch: _MaterializationBatch,
    peaks: Sequence[Ms2Peak],
    peak_index,
    peak_position: Mapping[int, int],
) -> tuple[int, float]:
    context = _exact_context(batch, candidate)
    values = tuple(_theoretical_mz_from_product_ion(plan.product, context))
    if len(values) != 1:
        raise _BatchFallback("exact target count changed")
    theoretical = float(values[0])
    peak = _best_peak_match(
        theoretical,
        peaks,
        batch.product_tol_ppm,
        peak_index,
    )
    return (-1 if peak is None else int(peak_position[id(peak)]), theoretical)


def score_rule_candidates_by_ms2(
    rule: LipidIonCondition,
    *,
    candidates: Sequence[object],
    ms2_peaks: Iterable[Ms2Peak],
    product_tol_ppm: float,
    product_threshold: float,
    adduct_ion: AdductIon,
    chain_mode: str = "auto",
    **_ignored,
) -> list[RuleMs2Score] | None:
    """Score an ordered candidate sequence without changing scalar semantics.

    ``None`` means that the caller must run the original scalar loop.  The
    function never returns a partial batch.
    """

    if np is None:
        return None
    _env_disable = os.environ.get("LIPIDEXPLORER_BATCH_MS2") or os.environ.get("RULELIB_BATCH_MS2", "1")
    if _env_disable.strip().lower() in _DISABLE_VALUES:
        return None
    count = len(candidates)
    if count < _MIN_CANDIDATES:
        return None
    if any(bool(getattr(candidate, "composition_only", False)) for candidate in candidates):
        return None

    all_peaks = tuple(ms2_peaks)
    spectrum_context = _ignored.get('_spectrum_context')
    if not _score_spectrum_is_current(spectrum_context, all_peaks, product_threshold):
        spectrum_context = None
    peaks = spectrum_context.peaks if spectrum_context is not None else tuple(
        peak for peak in all_peaks if float(peak.intensity) >= float(product_threshold)
    )
    try:
        plans, reference_entries = _compile_plans(rule, adduct_ion, candidates[0],candidates)
        if count * len(plans) < _MIN_CANDIDATE_TARGETS:
            return None
        mass_columns = _mass_columns(candidates, plans)
        layout = np.empty((count, len(plans)), dtype=np.int32)
        molecular_layout = np.zeros((count, len(plans)), dtype=np.bool_)
        precursor_column = np.asarray([float(c.precursor_mz) for c in candidates])

        batch = _MaterializationBatch(
            rule=rule,
            ms2_peaks=all_peaks,
            product_tol_ppm=float(product_tol_ppm),
            product_threshold=float(product_threshold),
            adduct_ion=adduct_ion,
            chain_mode=chain_mode,
            reference_entries=reference_entries,
            spectrum_context=spectrum_context,
        )
        if spectrum_context is None:
            peak_key = tuple((float(peak.mz), float(peak.intensity)) for peak in peaks)
            peak_index = _build_peak_index(peak_key)
            peak_position = {id(peak): index for index, peak in enumerate(peaks)}
        else:
            peak_index = spectrum_context.peak_index
            peak_position = spectrum_context.peak_position

        peaks_tuple = precompute_peaks_tuple(peaks) if precompute_peaks_tuple is not None else None

        # Product-major NumPy work replaces candidate-major Python expression
        # traversal.  Only numerically ambiguous cells are recomputed by the
        # original scalar functions before their layout value is accepted.
        for column_index, plan in enumerate(plans):
            theory, guard = _vector_theory(plan, mass_columns, count)
            peak_indices, ambiguous = _nearest_peak_indices(
                theory,
                peaks,
                float(product_tol_ppm),
                guard,
                peaks_tuple=peaks_tuple,
            )
            audit_indices = set(
                int(index)
                for index in np.flatnonzero(ambiguous)
            )
            # Deterministic interior probes validate the error envelope and the
            # peak-index tie semantics at runtime for every target column.
            for index in np.linspace(0, count - 1, num=min(8, count), dtype=np.int64):
                audit_indices.add(int(index))
            for candidate_index in sorted(audit_indices):
                exact_peak, exact_theory = _exact_peak_position(
                    plan,
                    candidates[candidate_index],
                    batch=batch,
                    peaks=peaks,
                    peak_index=peak_index,
                    peak_position=peak_position,
                )
                if abs(exact_theory - float(theory[candidate_index])) > float(
                    guard[candidate_index]
                ):
                    raise _BatchFallback("vector error exceeded proven guard")
                peak_indices[candidate_index] = exact_peak
            layout[:, column_index] = peak_indices
            # Equal peak assignments alone are insufficient when a target is
            # an intact precursor in one candidate but a fragment in another.
            # Keep the scalar's exact-mass identity in the vector cache key.
            if plan.charge == adduct_ion.charge:
                distance = np.abs(theory - precursor_column)
                molecular_layout[:, column_index] = distance <= 1e-6
                near_boundary = np.flatnonzero(np.abs(distance - 1e-6) <= guard)
                for index in near_boundary:
                    _, exact_theory = _exact_peak_position(
                        plan, candidates[int(index)], batch=batch, peaks=peaks,
                        peak_index=peak_index, peak_position=peak_position)
                    molecular_layout[index, column_index] = abs(exact_theory - precursor_column[index]) <= 1e-6

        aggregation_cache: dict[tuple, RuleMs2Score] = {}
        theoretical_cache: dict[tuple, tuple[float, ...]] = {}
        peak_cache: dict[float, Ms2Peak | None] = {}
        output: list[RuleMs2Score] = []

        if numba_group_layouts is not None and count >= 32:
            rep_indices, group_ids = numba_group_layouts(layout, molecular_layout)
            templates_by_rep: list[RuleMs2Score] = []
            for rep_row in rep_indices:
                rep_cand = candidates[rep_row]
                exact_row = np.empty(len(plans), dtype=np.int32)
                for column_index, plan in enumerate(plans):
                    exact_row[column_index], _ = _exact_peak_position(
                        plan,
                        rep_cand,
                        batch=batch,
                        peaks=peaks,
                        peak_index=peak_index,
                        peak_position=peak_position,
                    )
                if not bool(np.array_equal(exact_row, layout[rep_row])):
                    raise _BatchFallback("representative layout mismatch")
                template = _score_one(
                    batch,
                    rep_cand,
                    aggregation_cache=aggregation_cache,
                    theoretical_mz_cache=theoretical_cache,
                    peak_match_cache=peak_cache,
                )
                templates_by_rep.append(template)
            for candidate_index, candidate in enumerate(candidates):
                gid = group_ids[candidate_index]
                output.append(
                    _DeferredRuleMs2Score.from_template(templates_by_rep[gid], batch, candidate)
                )
        else:
            templates: dict[bytes, RuleMs2Score] = {}
            for candidate_index, candidate in enumerate(candidates):
                layout_key = (layout[candidate_index].tobytes(), molecular_layout[candidate_index].tobytes())
                template = templates.get(layout_key)
                if template is None:
                    exact_row = np.empty(len(plans), dtype=np.int32)
                    for column_index, plan in enumerate(plans):
                        exact_row[column_index], _ = _exact_peak_position(
                            plan,
                            candidate,
                            batch=batch,
                            peaks=peaks,
                            peak_index=peak_index,
                            peak_position=peak_position,
                        )
                    if not bool(np.array_equal(exact_row, layout[candidate_index])):
                        raise _BatchFallback("representative layout mismatch")
                    template = _score_one(
                        batch,
                        candidate,
                        aggregation_cache=aggregation_cache,
                        theoretical_mz_cache=theoretical_cache,
                        peak_match_cache=peak_cache,
                    )
                    templates[layout_key] = template

                output.append(
                    _DeferredRuleMs2Score.from_template(template, batch, candidate)
                )
        # Deferred scores require the batch's reference relation, not this
        # temporary exact-check context. Do not retain it beyond scoring.
        batch._exact_context_entry = None
        return output
    except _BatchFallback:
        return None
    except Exception:
        if (os.environ.get("LIPIDEXPLORER_BATCH_MS2_RAISE") or os.environ.get("RULELIB_BATCH_MS2_RAISE", "0")) == "1":
            raise

_PREP_SITE_OPT_CACHE: dict[tuple[int, str], list[dict[str, int]]] = {}
