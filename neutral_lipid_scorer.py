from __future__ import annotations

import re
from dataclasses import asdict, dataclass
from typing import Iterable, Mapping

from .model import LipidIonCondition, ProductIon


_NEUTRAL_CLASSES = {"TG", "DG", "MG"}
_LEVEL_SUFFIX_RE = re.compile(r"_LV\d+$", re.IGNORECASE)
_CHAIN_RE = re.compile(r"\bR(\d+)\b", re.IGNORECASE)
_GENERIC_HYDROCARBON_RE = re.compile(r"C\d+H\d+(?:1)?", re.IGNORECASE)
_DIRECT_CHAIN_RE = re.compile(r"(?:M-R\d+OH|NL\[R\d+\])$", re.IGNORECASE)
_TERMINAL_CHAIN_RE = re.compile(r"R\d+-OH(?:\+NH4)?$", re.IGNORECASE)
_MG_ANCHOR_KEYS = {
    "NL[R1-H+NH4]",
    "NL[R1-H+NA]",
    "NL[R1-H+(CH3CH2)3NH]",
    "NL[R1-H+K]",
    "NL[R1-H+LI]",
    "MG(R1)NH3",
}


@dataclass(frozen=True)
class NeutralLipidPathEvidence:
    """Non-redundant fragmentation-path evidence for one complete candidate.

    Counts refer to physical experimental peaks.  ProductIon aliases and
    repeated chain positions may expand the explanatory metadata, but never
    create additional experimental evidence.
    """

    unique_peak_count: int = 0
    expected_unique_chains: int = 1
    generic_peak_count: int = 0
    precursor_water_peak_count: int = 0
    direct_chain_peak_count: int = 0
    double_loss_peak_count: int = 0
    mg_residual_peak_count: int = 0
    terminal_chain_peak_count: int = 0
    coherent_child_peak_count: int = 0
    orphan_child_peak_count: int = 0
    adduct_specific_peak_count: int = 0
    path_support_units: float = 0.0
    raw_energy_coverage: float = 0.0
    path_score: float = 0.0

    def as_dict(self) -> dict[str, object]:
        return asdict(self)


def should_apply_neutral_lipid_rules(
    class_key: str | None,
    subclass_key: str | None,
) -> bool:
    """Use the path scorer for ordinary MG/DG/TG rules, not standards."""

    class_token = str(class_key or "").strip()
    if class_token not in _NEUTRAL_CLASSES:
        return False
    subclass_token = str(subclass_key or "").upper()
    return not any(
        marker in subclass_token
        for marker in ("DLABELED", "D5", "D7", "D9")
    )


def _normalise_key(product_key: str | None) -> str:
    return _LEVEL_SUFFIX_RE.sub("", str(product_key or "").strip().upper())


def _normalise_adduct_token(token: str) -> str:
    value = str(token or "").strip()
    if not value:
        return ""
    if not value.startswith(("+", "-")):
        value = "+" + value
    return value.upper()


def _ion_filter_tokens(ion_filter: str | None) -> set[str]:
    tokens: set[str] = set()
    for raw in re.split(r"[;,]", str(ion_filter or "")):
        token = raw.strip()
        if not token or "#" in token:
            continue
        normalised = _normalise_adduct_token(token)
        if normalised:
            tokens.add(normalised)
    return tokens


def _expected_unique_chain_count(
    rule: LipidIonCondition,
    variables_sub_key: Mapping[str, str] | None,
) -> int:
    chain_count = max(1, int(getattr(rule, "fa_chain", 0) or 0))
    if not variables_sub_key:
        return chain_count

    resolved: list[str] = []
    for variable, sub_key in variables_sub_key.items():
        variable_token = str(variable or "").upper()
        if (
            variable_token.startswith("R")
            and variable_token[1:].isdigit()
            and sub_key
        ):
            resolved.append(str(sub_key))
    if not resolved:
        return chain_count
    return max(1, min(chain_count, len(set(resolved))))


def _is_generic_hydrocarbon_key(key: str) -> bool:
    return bool(_GENERIC_HYDROCARBON_RE.fullmatch(key))


def _chain_slots(key: str) -> set[int]:
    return {int(value) for value in _CHAIN_RE.findall(key)}


def _is_double_chain_path(key: str) -> bool:
    return len(_chain_slots(key)) >= 2


def _is_direct_chain_path(key: str, level: int) -> bool:
    return level <= 2 and bool(_DIRECT_CHAIN_RE.fullmatch(key))


def _is_terminal_chain_path(key: str) -> bool:
    return bool(_TERMINAL_CHAIN_RE.fullmatch(key))


def _reliability(relative_intensity: float) -> float:
    """Bound intensity influence and saturate at 10% of the base peak."""

    rel = max(0.0, float(relative_intensity))
    if rel <= 0.0:
        return 0.0
    return min(1.0, 0.25 + 0.75 * min(1.0, rel / 0.10))


def compute_neutral_lipid_path_score(
    *,
    rule: LipidIonCondition,
    matched: Iterable[object],
    variables_sub_key: Mapping[str, str] | None,
    adduct_key: str | None,
    base_peak_intensity: float,
    total_ms2_intensity: float,
    molecular_peak_mzs: Iterable[float] = (),
) -> tuple[float, NeutralLipidPathEvidence]:
    """Score a complete MG/DG/TG hypothesis by coherent fragmentation paths.

    This function consumes ions that have already passed the normal 5 ppm
    match.  It performs no peak lookup and no candidate generation.

    One direct precursor-chain transition contributes one support unit.  A
    coherent secondary transition can replace a missing direct path; an
    orphan level-3 child and a generic hydrocarbon cannot establish identity.
    Intensity only establishes reliability and saturates at 10% relative
    intensity, so a diagnostic but non-base peak remains decisive.
    """

    class_key = str(getattr(rule, "class_key", "") or "")
    if class_key not in _NEUTRAL_CLASSES:
        return 0.0, NeutralLipidPathEvidence()

    product_defs: dict[str, list[ProductIon]] = {}
    for product in getattr(rule, "product_ions", ()) or ():
        product_defs.setdefault(str(product.product_key), []).append(product)

    peaks: dict[float, list[object]] = {}
    matched_key_names: set[str] = set()
    matched_peaks_by_key: dict[str, set[float]] = {}
    for item in matched or ():
        peak_key = round(float(getattr(item, "observed_mz", 0.0) or 0.0), 9)
        peaks.setdefault(peak_key, []).append(item)
        product_key = str(getattr(item, "product_key", "") or "")
        matched_key_names.add(product_key)
        matched_peaks_by_key.setdefault(product_key, set()).add(peak_key)

    expected_unique_chains = _expected_unique_chain_count(
        rule,
        variables_sub_key,
    )
    base_intensity = max(0.0, float(base_peak_intensity))
    total_intensity = max(0.0, float(total_ms2_intensity))
    current_adduct = _normalise_adduct_token(str(adduct_key or ""))

    generic_count = 0
    precursor_water_count = 0
    direct_count = 0
    double_count = 0
    mg_residual_count = 0
    terminal_count = 0
    coherent_count = 0
    orphan_count = 0
    adduct_specific_count = 0
    support_units = 0.0
    conditional_support_units = 0.0
    raw_matched_intensity = 0.0
    molecular_peaks = {round(float(mz), 9) for mz in molecular_peak_mzs}

    for observed_peak_key, peak_items in peaks.items():
        # Precursor observations remain available as parent references, but
        # do not contribute fragmentation units or fallback energy coverage.
        if observed_peak_key in molecular_peaks:
            continue
        peak_intensity = max(
            float(getattr(item, "intensity", 0.0) or 0.0)
            for item in peak_items
        )
        raw_matched_intensity += peak_intensity
        relative_intensity = (
            peak_intensity / base_intensity if base_intensity > 0.0 else 0.0
        )
        reliability = _reliability(relative_intensity)

        normalised_keys: set[str] = set()
        definitions: list[ProductIon] = []
        for item in peak_items:
            product_key = str(getattr(item, "product_key", "") or "")
            normalised_keys.add(_normalise_key(product_key))
            definitions.extend(product_defs.get(product_key, ()))

        levels = [int(getattr(product, "level", 0) or 0) for product in definitions]
        has_direct = any(
            _is_direct_chain_path(_normalise_key(product.product_key), int(product.level or 0))
            for product in definitions
        )
        has_double = any(
            int(product.level or 0) <= 2
            and _is_double_chain_path(_normalise_key(product.product_key))
            for product in definitions
        )
        has_mg_residual = any(
            int(product.level or 0) <= 2
            and _normalise_key(product.product_key).startswith("MG(R")
            for product in definitions
        )
        has_terminal = any(_is_terminal_chain_path(key) for key in normalised_keys)
        has_precursor_water = "M-OH" in normalised_keys
        has_direct_precursor_water = any(
            int(product.level or 0) <= 2
            and _normalise_key(product.product_key) == "M-OH"
            for product in definitions
        )
        all_generic = bool(normalised_keys) and all(
            _is_generic_hydrocarbon_key(key) for key in normalised_keys
        )
        has_child = any(level >= 3 for level in levels)
        has_coherent_child = any(
            int(product.level or 0) >= 3
            and bool(product.parent_key)
            and str(product.parent_key) in matched_key_names
            and any(
                parent_peak_key != observed_peak_key
                for parent_peak_key in matched_peaks_by_key.get(
                    str(product.parent_key),
                    (),
                )
            )
            for product in definitions
        )
        has_orphan_child = has_child and not has_coherent_child
        has_mg_anchor = bool(normalised_keys & _MG_ANCHOR_KEYS)

        has_exact_adduct_path = False
        if current_adduct:
            for product in definitions:
                filter_tokens = _ion_filter_tokens(product.ion_filter)
                if filter_tokens == {current_adduct}:
                    has_exact_adduct_path = True
                    break

        if all_generic:
            generic_count += 1
        if has_precursor_water:
            precursor_water_count += 1
        if has_direct:
            direct_count += 1
        if has_double:
            double_count += 1
        if has_mg_residual:
            mg_residual_count += 1
        if has_terminal:
            terminal_count += 1
        if has_coherent_child:
            coherent_count += 1
        if has_orphan_child:
            orphan_count += 1
        if has_exact_adduct_path:
            adduct_specific_count += 1

        # One physical peak contributes at most one path unit.  Multiple
        # ProductIon aliases or repeated R positions only explain that unit.
        unit = 0.0
        if class_key == "MG" and (has_mg_anchor or has_terminal):
            unit = 1.0
        elif class_key == "MG" and has_direct_precursor_water:
            # Direct monoacylglycerol dehydration is supporting evidence.  It
            # is deliberately weaker than the R1 terminal/anchor transition;
            # level-3 DG/TG M-OH aliases never enter this branch.
            unit = 0.50
        elif has_double or has_mg_residual:
            unit = 1.0
        elif has_direct:
            unit = 1.0
        elif has_coherent_child:
            unit = 0.75
        # A terminal chain ion or M-OH without a linked precursor transition
        # is compatible with several glycerolipid classes.  It must not prove
        # DG/TG identity by itself.  For MG the terminal R1 ion is the direct
        # one-chain product and is handled above.

        # An exact one-adduct path is supporting evidence, not a hard gate.
        if has_exact_adduct_path and unit > 0.0:
            unit = min(1.0, unit + 0.25)

        # Orphan children and generic hydrocarbons deliberately add no
        # identity unit.  They remain available as bounded spectral coverage.
        support_units += unit * reliability
        if class_key in {"DG", "TG"} and unit == 0.0:
            if has_terminal:
                conditional_support_units += 0.50 * reliability
            elif has_precursor_water:
                conditional_support_units += 0.25 * reliability

    # Shared terminal/M-OH ions become supporting evidence only after this
    # same candidate has established a precursor-linked primary path.  They
    # can strengthen a coherent explanation but cannot create one alone.
    if class_key in {"DG", "TG"} and support_units > 0.0:
        support_units += conditional_support_units

    raw_energy_coverage = (
        min(1.0, raw_matched_intensity / total_intensity)
        if total_intensity > 0.0
        else 0.0
    )
    identity_coverage = min(
        1.0,
        support_units / float(max(1, expected_unique_chains)),
    )
    # Generic coverage can break a genuine no-path tie, but it can never
    # outweigh one reliable identity path.
    # If no identity path exists, generic spectral coverage is divided by the
    # number of chains asserted by the structure.  This is evidence
    # completeness, not an MG prior: a candidate cannot gain confidence merely
    # by declaring extra chains that produced no precursor-linked transition.
    structural_chain_count = max(1, int(getattr(rule, "fa_chain", 0) or 0))
    bounded_fallback = 0.20 * raw_energy_coverage / float(structural_chain_count)
    path_score = identity_coverage + (1.0 - identity_coverage) * bounded_fallback
    path_score = min(1.0, max(0.0, path_score))

    evidence = NeutralLipidPathEvidence(
        unique_peak_count=len(set(peaks) - molecular_peaks),
        expected_unique_chains=expected_unique_chains,
        generic_peak_count=generic_count,
        precursor_water_peak_count=precursor_water_count,
        direct_chain_peak_count=direct_count,
        double_loss_peak_count=double_count,
        mg_residual_peak_count=mg_residual_count,
        terminal_chain_peak_count=terminal_count,
        coherent_child_peak_count=coherent_count,
        orphan_child_peak_count=orphan_count,
        adduct_specific_peak_count=adduct_specific_count,
        path_support_units=float(support_units),
        raw_energy_coverage=float(raw_energy_coverage),
        path_score=float(path_score),
    )
    return float(path_score), evidence
