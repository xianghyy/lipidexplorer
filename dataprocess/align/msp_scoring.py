"""Pure-Python port of the legacy MS-DIAL LC-MS MSP candidate scorer.

This follows the legacy scoring behavior used by the archived Website runner.
The MS/MS term is included even when no spectrum was available. Candidate
search results are sorted by score; StandardAnnotationProcess stores the top
three, and its container selects a reference match before a suggestion. C# Single rounding points are retained because scores affect
alignment. Lipid naming and rulelib matching remain downstream of this
module.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import OrderedDict
from dataclasses import dataclass
from functools import cached_property
import hashlib
import math
import os
from pathlib import Path
import pickle
import re
import tempfile
import threading
from typing import Iterable, Sequence

import numpy as np

from ..prossmzml.contracts import MzmlFeature
from .msp_kernels import NUMBA_AVAILABLE, spectrum_scores


@dataclass(frozen=True)
class MspReference:
    scan_id: int
    name: str
    precursor_mz: float
    inchikey: str
    spectrum: tuple[tuple[float, float], ...]

    @cached_property
    def packed_spectrum(self) -> np.ndarray:
        array = np.asarray(self.spectrum, dtype=np.float64).reshape((-1, 2))
        array.flags.writeable = False
        return array


@dataclass(frozen=True)
class MspCandidate:
    """One candidate; the deployed StandardAnnotationProcess stores top three."""

    scan_id: int
    name: str
    total_score: float
    reference_matched: bool
    annotation_suggested: bool
    evidence_rank: int
    source: str = "MspDB"
    priority: int = 0
    manually_modified: bool = False
    decoy: bool = False
    collision_energy: float = -1.0
    spectrum_id: int = -1


@dataclass(frozen=True)
class MspMatch:
    scan_id: int
    name: str
    total_score: float
    reference_matched: bool
    annotation_suggested: bool
    evidence_rank: int
    # Maximum stored TotalScore, used by DataObjConverter for sample selection.
    result_total_score: float
    # All surviving candidates, in annotator order.
    candidates: tuple[MspCandidate, ...] = ()
    # AIF stores three hits for each CE, rather than three for the whole file.
    stored_candidates: tuple[MspCandidate, ...] = ()

    @property
    def container(self) -> "MatchResultContainer":
        """StandardAnnotationProcess stores the top three scored candidates.

        This is different from calling LcmsMspAnnotator.Annotate directly.
        Verified against the deployed runner's saved .pai2 MatchResults.
        """
        if self.stored_candidates:
            return MatchResultContainer(self.stored_candidates)
        if self.candidates:
            return MatchResultContainer(self.candidates[:3])
        return MatchResultContainer((MspCandidate(
            scan_id=self.scan_id, name=self.name, total_score=self.total_score,
            reference_matched=self.reference_matched,
            annotation_suggested=self.annotation_suggested, evidence_rank=self.evidence_rank,
        ),))


@dataclass(frozen=True)
class MatchResultContainer:
    """Python equivalent of the MS-DIAL match-result container.

    The facade representative uses the same ordering as C#
    ``MsScanMatchResultContainer.ResultOrder``.
    """

    candidates: tuple[MspCandidate, ...] = ()

    @property
    def representative(self) -> MspCandidate | None:
        valid = tuple(candidate for candidate in self.candidates if not candidate.decoy)
        if not valid:
            return None
        return max(
            valid,
            key=lambda candidate: (
                candidate.manually_modified,
                candidate.reference_matched,
                candidate.annotation_suggested,
                candidate.priority,
                candidate.total_score,
            ),
        )

    @property
    def msp_based_match_result(self) -> MspCandidate | None:
        # StandardAnnotationProcess fills MatchResults, not the legacy
        # MSRawID2MspBasedMatchResult dictionary. An empty dictionary yields
        # null even when MatchResults contains MSP annotations.
        return None

    @property
    def is_reference_matched(self) -> bool:
        result = self.representative
        return bool(result and result.reference_matched)


@dataclass(frozen=True)
class _CandidateScore:
    reference: MspReference
    total_score: float
    reference_matched: bool
    annotation_suggested: bool
    evidence_rank: int


_MSP_CACHE_VERSION = 1
_MSP_CACHE_LOCK = threading.RLock()
_MSP_MEMORY_CACHE: OrderedDict[tuple[str, int, int, int], "MspLibrary"] = OrderedDict()
_MSP_MEMORY_CACHE_LIMIT = 2


class MspLibrary:
    """An MSP library sorted and searched like ``MassReferenceSearcher``."""

    def __init__(self, records: Iterable[MspReference]):
        self.records = tuple(sorted(records, key=lambda record: record.precursor_mz))
        self.masses = tuple(record.precursor_mz for record in self.records)

    @classmethod
    def _from_sorted_records(cls, records: Sequence[MspReference]) -> "MspLibrary":
        library = cls.__new__(cls)
        library.records = tuple(records)
        library.masses = tuple(record.precursor_mz for record in library.records)
        return library

    @classmethod
    def _cache_identity(cls, source: Path) -> tuple[tuple[str, int, int, int], Path | None]:
        try:
            stat = source.stat()
        except OSError:
            return (str(source), -1, -1, _MSP_CACHE_VERSION), None
        identity = (str(source), stat.st_size, stat.st_mtime_ns, _MSP_CACHE_VERSION)
        if os.environ.get("LIPIDEXPLORER_MSP_CACHE", "1").strip().lower() in {"0", "false", "off", "no"}:
            return identity, None
        root_value = os.environ.get("LIPIDEXPLORER_MSP_CACHE_DIR")
        root = Path(root_value).expanduser() if root_value else Path(tempfile.gettempdir()) / "lipidexplorer_msp_cache"
        digest = hashlib.sha256(repr(identity).encode("utf-8")).hexdigest()
        return identity, root / f"{digest}.pickle"

    @classmethod
    def _remember(cls, identity: tuple[str, int, int, int], library: "MspLibrary") -> None:
        with _MSP_CACHE_LOCK:
            _MSP_MEMORY_CACHE[identity] = library
            _MSP_MEMORY_CACHE.move_to_end(identity)
            while len(_MSP_MEMORY_CACHE) > _MSP_MEMORY_CACHE_LIMIT:
                _MSP_MEMORY_CACHE.popitem(last=False)

    @classmethod
    def _read_disk_cache(cls, cache_path: Path | None, identity: tuple[str, int, int, int]) -> "MspLibrary | None":
        if cache_path is None or not cache_path.is_file():
            return None
        try:
            with cache_path.open("rb") as handle:
                payload = pickle.load(handle)
            if payload.get("version") != _MSP_CACHE_VERSION or payload.get("identity") != identity:
                return None
            records = tuple(
                MspReference(
                    scan_id=int(row[0]), name=str(row[1]), precursor_mz=float(row[2]),
                    inchikey=str(row[3]),
                    spectrum=tuple((float(peak[0]), float(peak[1])) for peak in row[4]),
                )
                for row in payload["records"]
            )
            if any(records[i].precursor_mz > records[i + 1].precursor_mz for i in range(len(records) - 1)):
                return None
            return cls._from_sorted_records(records)
        except (OSError, EOFError, pickle.PickleError, AttributeError, KeyError, TypeError, ValueError, IndexError):
            return None

    @classmethod
    def _write_disk_cache(
        cls, cache_path: Path | None, identity: tuple[str, int, int, int], library: "MspLibrary",
    ) -> None:
        if cache_path is None:
            return
        temporary: Path | None = None
        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            rows = tuple(
                (record.scan_id, record.name, record.precursor_mz, record.inchikey, record.spectrum)
                for record in library.records
            )
            with tempfile.NamedTemporaryFile(
                mode="wb", dir=cache_path.parent, prefix=cache_path.name + ".",
                suffix=".tmp", delete=False,
            ) as handle:
                temporary = Path(handle.name)
                pickle.dump(
                    {"version": _MSP_CACHE_VERSION, "identity": identity, "records": rows},
                    handle, protocol=pickle.HIGHEST_PROTOCOL,
                )
            os.replace(temporary, cache_path)
        except (OSError, pickle.PickleError, TypeError, ValueError):
            if temporary is not None:
                try:
                    temporary.unlink(missing_ok=True)
                except OSError:
                    pass

    @classmethod
    def read(cls, path: str | Path) -> "MspLibrary":
        """Read MS-DIAL MSP fields, reusing a versioned parsed-library cache."""
        source = Path(path).expanduser().resolve()
        identity, cache_path = cls._cache_identity(source)
        if cache_path is not None:
            with _MSP_CACHE_LOCK:
                cached = _MSP_MEMORY_CACHE.get(identity)
                if cached is not None:
                    _MSP_MEMORY_CACHE.move_to_end(identity)
                    return cached
        cached = cls._read_disk_cache(cache_path, identity)
        if cached is not None:
            cls._remember(identity, cached)
            return cached
        lines = source.read_text(encoding="ascii", errors="replace").splitlines()
        records: list[MspReference] = []
        index = 0
        while index < len(lines):
            line = lines[index]
            index += 1
            if line.startswith("#") or not line.lower().startswith("name:"):
                continue

            name = line.split(":", 1)[1].strip()
            precursor = -1.0
            inchikey = ""
            spectrum: list[tuple[float, float]] = []
            peak_count: int | None = None
            while index < len(lines):
                field_line = lines[index]
                index += 1
                if field_line.startswith("#") or field_line == "":
                    continue
                if ":" not in field_line:
                    continue
                field, value = field_line.split(":", 1)
                field = field.lower()
                value = value.strip()
                if field in {"precursormz", "precursor_mz", "precursor_m/z"}:
                    try:
                        precursor = float(np.float32(float(value)))
                    except ValueError:
                        precursor = -1.0
                elif field in {"inchi key", "inchi_key", "inchikey"}:
                    inchikey = value
                elif field in {"num peaks", "numpeaks", "num_peaks"}:
                    try:
                        peak_count = int(value)
                    except ValueError:
                        peak_count = 0
                    break

            if peak_count is not None:
                while index < len(lines) and len(spectrum) < peak_count:
                    peak_line = lines[index]
                    index += 1
                    if peak_line == "":
                        break
                    pair = _parse_msp_peak_unrounded(peak_line)
                    if pair is not None:
                        spectrum.append(pair)
                # One exact double -> Single -> double conversion for the
                # record, before its stable mass sort, instead of two NumPy
                # scalar objects for every ordinary peak line.
                if spectrum:
                    spectrum = [tuple(p) for p in np.asarray(spectrum, dtype=np.float32)
                                .astype(np.float64).tolist()]
                spectrum.sort(key=lambda peak: peak[0])

            records.append(MspReference(
                scan_id=len(records), name=name, precursor_mz=precursor,
                inchikey=inchikey, spectrum=tuple(spectrum),
            ))
        library = cls(records)
        cls._remember(identity, library)
        cls._write_disk_cache(cache_path, identity, library)
        return library

    def annotate(self, feature: MzmlFeature) -> MspMatch | None:
        """Return the historical facade hit for one processed feature."""
        return self.annotate_query(
            feature.precursor_mz, feature.isotope_weight_number, feature.ms2,
        )

    def annotate_collision_energies(self, feature, spectra) -> MspMatch | None:
        """StandardAnnotationProcess: append top three for every CE in order."""
        from dataclasses import replace
        stored = []
        for ce, raw_id, spectrum in spectra:
            match = self.annotate_query(feature.precursor_mz, feature.isotope_weight_number, spectrum)
            if match is not None:
                stored.extend(replace(c, collision_energy=ce, spectrum_id=raw_id)
                              for c in match.container.candidates)
        if not stored:
            return None
        representative = MatchResultContainer(tuple(stored)).representative
        return MspMatch(representative.scan_id, representative.name, representative.total_score,
                        representative.reference_matched, representative.annotation_suggested,
                        representative.evidence_rank, max(c.total_score for c in stored),
                        tuple(stored), tuple(stored))

    def annotate_query(
        self,
        precursor_mz: float,
        isotope_weight_number: int,
        spectrum: Sequence[object],
    ) -> MspMatch | None:
        """Score a compact query without carrying a complete feature object."""
        # LcmsAnnotationQueryFactory ignores non-monoisotopic MSP queries.
        if isotope_weight_number != 0:
            return None

        precursor_mz = float(precursor_mz)
        ms1_tol = _fix_mass_tolerance(float(np.float32(0.01)), precursor_mz)
        lo = bisect_left(self.masses, precursor_mz - ms1_tol)
        hi = bisect_right(self.masses, precursor_mz + ms1_tol)
        if lo >= hi:
            return None

        query_spectrum = _normalize_query_spectrum(spectrum)
        if NUMBA_AVAILABLE:
            query_spectrum = np.asarray(query_spectrum, dtype=np.float64).reshape((-1, 2))
        scored: list[_CandidateScore] = []
        for reference in self.records[lo:hi]:
            score = _score_reference(precursor_mz, query_spectrum, reference, ms1_tol)
            # LcmsMspAnnotator.FilterByThreshold keeps reference matches and
            # precursor-mass suggestions. Search candidates already lie within
            # the inclusive precursor tolerance, so every candidate meets one.
            if score.reference_matched or score.annotation_suggested:
                scored.append(score)
        if not scored:
            return None

        # FindCandidates orders by TotalScore. StandardAnnotationProcess
        # stores the first three; its container prefers a reference match
        # among those three. DataObjConverter separately uses the maximum
        # stored TotalScore to select the sample representing an alignment.
        ordered = tuple(sorted(scored, key=lambda item: item.total_score, reverse=True))
        candidates = tuple(
            MspCandidate(
                scan_id=item.reference.scan_id,
                name=item.reference.name,
                total_score=item.total_score,
                reference_matched=item.reference_matched,
                annotation_suggested=item.annotation_suggested,
                evidence_rank=item.evidence_rank,
                priority=0,
            )
            for item in ordered
        )
        representative = MatchResultContainer(candidates[:3]).representative
        assert representative is not None
        return MspMatch(
            scan_id=representative.scan_id,
            name=representative.name,
            total_score=representative.total_score,
            reference_matched=representative.reference_matched,
            annotation_suggested=representative.annotation_suggested,
            evidence_rank=representative.evidence_rank,
            result_total_score=ordered[0].total_score,
            candidates=candidates,
        )


_MSP_PLAIN_PEAK = re.compile(
    r"^[ \t]*([0-9]+(?:\.[0-9]*)?|\.[0-9]+)[ \t]+"
    r"([0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?=$|[ \t])"
)


def _parse_msp_peak_unrounded(line: str) -> tuple[float, float] | None:
    # The common MSP form can be scanned in C. Signs, exponents, embedded
    # quotes, malformed tokens and unusual separators retain the archived
    # character parser below; do not give them a different numeric meaning.
    match = _MSP_PLAIN_PEAK.match(line)
    if match is not None:
        return float(match[1]), float(match[2])
    return _parse_msp_peak_reference(line)


def _parse_msp_peak(line: str) -> tuple[float, float] | None:
    pair = _parse_msp_peak_unrounded(line)
    if pair is None:
        return None
    return float(np.float32(pair[0])), float(np.float32(pair[1]))


def _parse_msp_peak_reference(line: str) -> tuple[float, float] | None:
    """Match the numeric part of MS-DIAL's whitespace MSP peak parser."""
    token: list[str] = []
    values: list[float] = []
    in_quote = False
    for char in line:
        if char == '"':
            in_quote = not in_quote
            continue
        if in_quote:
            continue
        if char.isdigit() or char == ".":
            token.append(char)
            continue
        if token:
            try:
                values.append(float(np.float32(float("".join(token)))))
            except ValueError:
                pass
            token.clear()
            if len(values) == 2:
                break
    if token and len(values) < 2:
        try:
            values.append(float(np.float32(float("".join(token)))))
        except ValueError:
            pass
    if len(values) < 2:
        return None
    return values[0], values[1]


def _fix_mass_tolerance(tolerance: float, mass: float) -> float:
    if mass <= 500.0:
        return tolerance
    ppm = abs(round(((500.0 + tolerance) - 500.0) / 500.0 * 1_000_000.0, 4))
    return ppm * mass / 1_000_000.0


def _normalize_query_spectrum(peaks: Sequence[object]) -> tuple[tuple[float, float], ...]:
    if not peaks:
        return ()

    def pair(peak: object) -> tuple[float, float]:
        if isinstance(peak, (tuple, list)):
            return float(peak[0]), float(peak[1])
        return float(peak.mz), float(peak.intensity)

    values = tuple(pair(peak) for peak in peaks)
    maximum = max(intensity for _mass, intensity in values)
    if maximum <= 0.0:
        return ()
    # Default MspSearchParam absolute/relative cutoffs are both zero.
    return tuple(
        (mass, intensity / maximum * 100.0)
        for mass, intensity in values
        if intensity > 0.0
    )


def _score_reference(
    precursor_mz: float,
    query: tuple[tuple[float, float], ...],
    reference: MspReference,
    ms1_tolerance: float,
) -> _CandidateScore:
    ms2_tolerance = float(np.float32(0.025))
    if NUMBA_AVAILABLE:
        query_array = np.asarray(query, dtype=np.float64).reshape((-1, 2))
        weighted_sq, simple_sq, reverse_sq, matched_pct, matched_count = spectrum_scores(
            query_array, reference.packed_spectrum, ms2_tolerance, 0.0, 2000.0,
        )
    else:
        weighted_sq = _weighted_dot(query, reference.spectrum, ms2_tolerance, 0.0, 2000.0)
        simple_sq = _simple_dot(query, reference.spectrum, ms2_tolerance, 0.0, 2000.0)
        reverse_sq = _reverse_dot(query, reference.spectrum, ms2_tolerance, 0.0, 2000.0)
        matched_pct, matched_count = _matched_peaks(query, reference.spectrum, ms2_tolerance, 0.0, 2000.0)

    # MsScanMatchResult stores each score and similarity as C# Single.
    weighted_sq_f = _single(weighted_sq)
    simple_sq_f = _single(simple_sq)
    reverse_sq_f = _single(reverse_sq)
    matched_pct_f = _single(matched_pct)
    matched_count_f = _single(matched_count)
    mass_similarity = _single(math.exp(-0.5 * math.pow(
        (precursor_mz - reference.precursor_mz) / ms1_tolerance, 2,
    )))

    # Keep both facts separately: the comparison flags reproduce the runner's
    # verdicts, while the archived score path below intentionally retains the
    # old no-spectrum MS/MS contribution.
    dots_compared = weighted_sq_f >= 0.0 and simple_sq_f >= 0.0 and reverse_sq_f >= 0.0
    spectrum_compared = dots_compared and matched_pct_f >= 0.0 and matched_count_f >= 0.0
    spectrum_match = (
        weighted_sq_f >= _single(_single(0.6) * _single(0.6))
        and simple_sq_f >= _single(_single(0.6) * _single(0.6))
        and reverse_sq_f >= _single(_single(0.8) * _single(0.8))
        and matched_pct_f >= _single(0.25)
        and matched_count_f >= _single(3.0)
    )
    precursor_match = abs(precursor_mz - reference.precursor_mz) <= ms1_tolerance
    reference_match = precursor_match and spectrum_match
    suggested = precursor_match and not reference_match

    # The archived Website runner predates the later comparison-presence gate
    # in the current source tree.  Its exported scores include the MS/MS term
    # even for a precursor-only candidate; preserving that historical behavior
    # is required for parity with the stored .mdpeak fixture.
    weighted = _single(math.sqrt(max(weighted_sq_f, 0.0)))
    simple = _single(math.sqrt(max(simple_sq_f, 0.0)))
    reverse = _single(math.sqrt(max(reverse_sq_f, 0.0)))
    if len(reference.spectrum) == 1:
        weighted_factor, reverse_factor, presence_factor = 1.5, 1.0, 0.5
    else:
        weighted_factor, reverse_factor, presence_factor = 3.0, 2.0, 1.0
    msms_score = (
        weighted * weighted_factor + simple * weighted_factor
        + reverse * reverse_factor + matched_pct_f * presence_factor
    ) / (weighted_factor + weighted_factor + reverse_factor + presence_factor)
    score_terms = [float(mass_similarity), msms_score * 3.0]
    total = _single(sum(score_terms) / len(score_terms))
    if not reference.inchikey:
        total = _single(total * _single(0.9))

    if reference_match:
        # AnnotationEvidence.ReferenceSpectrum.
        evidence_rank = 6
    elif spectrum_compared and matched_count_f < max(_single(3.0), 1.0):
        # AnnotationEvidence.UnmatchedSpectrum: the comparison explained no
        # minimum number of fragments.  A partial comparison with at least one
        # fragment is weak evidence and is ranked above a bare mass suggestion.
        evidence_rank = 1
    elif spectrum_compared:
        # AnnotationEvidence.WeakSpectrumMatch.
        evidence_rank = 5
    else:
        # AnnotationEvidence.PrecursorOnly.
        evidence_rank = 2

    return _CandidateScore(reference, total, reference_match, suggested, evidence_rank)


def _sum_bin(peaks: tuple[tuple[float, float], ...], pointer: int, focus: float, tolerance: float) -> tuple[float, int]:
    total = 0.0
    index = pointer
    while index < len(peaks):
        mass, intensity = peaks[index]
        if mass < focus - tolerance:
            index += 1
        elif mass < focus + tolerance:
            total += intensity
            index += 1
        else:
            return total, index
    # The C# loop leaves the remainder pointer unchanged when it reaches the
    # end of the list; callers rely on its last valid index for loop stepping.
    return total, pointer


def _weighted_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if not query or not reference:
        return -1.0
    minimum = max(min(query[0][0], reference[0][0]), mass_begin)
    # MS-DIAL's weighted-dot implementation scans through the union of both
    # spectra. The upper bound is ``Math.Max(last query, last reference)``
    # (then clipped by ``massEnd``), unlike the reverse and matched-peak
    # routines which are reference bounded. Keep the outer ``min`` only as
    # the massEnd clip; it must not become ``min(last_query, last_reference)``.
    maximum = min(max(query[-1][0], reference[-1][0]), mass_end)
    focus = minimum
    pm = pr = 0
    measured: list[list[float]] = []
    library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > max(query[-1][0], reference[-1][0]):
            break
        if focus + tolerance > reference[pr][0] and focus + tolerance <= query[pm][0]:
            focus = query[pm][0]
        elif focus + tolerance <= reference[pr][0] and focus + tolerance > query[pm][0]:
            focus = reference[pr][0]
        else:
            focus = min(query[pm][0], reference[pr][0])
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    sum_m = sum_r = 0.0
    e_count = l_count = 0
    for i in range(len(measured)):
        measured[i][1] /= base_m; library[i][1] /= base_r
        sum_m += measured[i][1]; sum_r += library[i][1]
        e_count += measured[i][1] > 0.1; l_count += library[i][1] > 0.1
    penalty = {1: 0.75, 2: 0.88, 3: 0.94, 4: 0.97}.get(l_count, 1.0)
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        if intensity_m < 0.01:
            continue
        scalar_m += intensity_m * mz
        scalar_r += intensity_r * mz
        covariance += math.sqrt(intensity_m * intensity_r) * mz
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r * penalty


def _simple_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if not query or not reference:
        return -1.0
    pm = pr = 0
    # MS-DIAL initializes focusedMz before applying massBegin to minMz. The
    # first bins below massBegin are therefore still traversed, although the
    # final score is later limited by the requested mass range.
    focus = min(query[0][0], reference[0][0])
    maximum = min(max(query[-1][0], reference[-1][0]), mass_end)
    measured: list[list[float]] = []; library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_m, pm = _sum_bin_incrementing(query, pm, focus, tolerance)
        sum_r, pr = _sum_bin_incrementing(reference, pr, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > max(query[-1][0], reference[-1][0]):
            break
        if pm >= len(query) or pr >= len(reference):
            focus = query[pm][0] if pr >= len(reference) else reference[pr][0]
            continue
        if focus + tolerance > reference[pr][0] and focus + tolerance <= query[pm][0]:
            focus = query[pm][0]
        elif focus + tolerance <= reference[pr][0] and focus + tolerance > query[pm][0]:
            focus = reference[pr][0]
        else:
            focus = min(query[pm][0], reference[pr][0])
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        intensity_m = intensity_m / base_m * 999.0
        intensity_r = intensity_r / base_r * 999.0
        scalar_m += intensity_m; scalar_r += intensity_r
        covariance += math.sqrt(intensity_m * intensity_r)
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r


def _sum_bin_incrementing(peaks, pointer, focus, tolerance):
    total = 0.0
    while pointer < len(peaks):
        mass, intensity = peaks[pointer]
        if mass < focus - tolerance:
            pointer += 1
        elif mass < focus + tolerance:
            total += intensity
            pointer += 1
        else:
            break
    return total, pointer


def _reverse_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if not query or not reference:
        return -1.0
    minimum = max(reference[0][0], mass_begin)
    maximum = min(reference[-1][0], mass_end)
    focus = minimum
    pm = pr = 0
    measured: list[list[float]] = []; library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > reference[-1][0]:
            break
        focus = reference[pr][0]
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    for i in range(len(measured)):
        measured[i][1] /= base_m; library[i][1] /= base_r
    l_count = sum(item[1] > 0.1 for item in library)
    penalty = {1: 0.75, 2: 0.88, 3: 0.94, 4: 0.97}.get(l_count, 1.0)
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        if intensity_r < 0.01:
            continue
        scalar_m += intensity_m * mz
        scalar_r += intensity_r * mz
        covariance += math.sqrt(intensity_m * intensity_r) * mz
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r * penalty


def _matched_peaks(query, reference, tolerance, mass_begin, mass_end) -> tuple[float, float]:
    if not query or not reference:
        return -1.0, -1.0
    minimum = max(reference[0][0], mass_begin)
    maximum = min(reference[-1][0], mass_end)
    focus = minimum
    pm = pr = 0
    max_library_intensity = max(intensity for _, intensity in reference)
    matched = library_count = 0
    while focus <= maximum:
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        if sum_r >= 0.01 * max_library_intensity:
            library_count += 1
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        if sum_m > 0.0 and sum_r >= 0.01 * max_library_intensity:
            matched += 1
        if focus + tolerance > reference[-1][0]:
            break
        focus = reference[pr][0]
    if library_count == 0:
        return 0.0, 0.0
    return matched / library_count, float(matched)


def _single(value: float) -> float:
    return float(np.float32(value))


MSP_SCORER_CACHE_VERSION = 2
