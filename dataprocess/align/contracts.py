from __future__ import annotations

import json
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from ..prossmzml.contracts import Ms2Peak, _get, _ms2_peaks_from_json, _noise_from_json


def _single_json_number(value: float) -> float:
    """Emit the shortest decimal that round-trips to the C# Single value."""
    return float(np.format_float_positional(np.float32(value), unique=True, trim="-"))


@dataclass(frozen=True)
class MzmlAlignmentOptions:
    # Index in the effective sample order (after legacy_file_order sorting).
    # Disable legacy_file_order to index the caller-provided input order.
    reference_file_index: int = 0
    retention_time_tolerance: float = 0.1
    ms1_tolerance: float = 0.008
    retention_time_factor: float = 0.5
    ms1_factor: float = 0.5
    include_ms1_only: bool = True
    gap_filling: bool = True
    max_parallel_files: int = 1
    # MS-DIAL AlignmentBaseParameter / PeakAligner filters. The historical
    # LipidExplorer parameter file leaves these at zero, but exposing them is
    # necessary for parity when a caller supplies a non-default parameter.
    peak_count_filter_percent: float = 0.0
    minimum_detected_in_one_group_percent: float = 0.0
    force_insert_for_gap_filling: bool = True
    blank_filter_enabled: bool = False
    # Website MS-DIAL5 uses this MSP for annotation scores during alignment.
    # Leave unset when callers want the no-annotation fallback.
    msp_library_path: str | None = None
    spectrum_similarity_tolerance: float = 0.8
    spectrum_similarity_factor: float = 0.5
    # The archived Website runner enumerates its input directory in the
    # legacy descending filename order.  Keep that order by default so file_id
    # and reference semantics remain compatible with its JSON output.
    legacy_file_order: bool = True
    # Append new controls to preserve old positional constructor arguments.
    # Metadata indexes refer to the effective file order, like reference_file_index.
    sample_classes: tuple[str, ...] = ()
    sample_types: tuple[str, ...] = ()  # Sample, QC, Blank, or Standard
    qc_at_least_filter: bool = False
    blank_fold_change: float = 5.0
    blank_filter_mode: str = "SampleMaxOverBlankAve"
    keep_reference_matched_features: bool = True
    keep_suggested_features: bool = False
    keep_removable_features: bool = True

    def to_cli_args(self) -> list[str]:
        args = [
            "--reference-index", str(self.reference_file_index),
            "--legacy-file-order", str(self.legacy_file_order),
            "--rt-tolerance", str(self.retention_time_tolerance),
            "--mz-tolerance", str(self.ms1_tolerance),
            "--rt-factor", str(self.retention_time_factor),
            "--mz-factor", str(self.ms1_factor),
            "--include-ms1-only", str(self.include_ms1_only),
            "--gap-filling", str(self.gap_filling),
            "--max-parallel-files", str(self.max_parallel_files),
            "--peak-count-filter-percent", str(self.peak_count_filter_percent),
            "--minimum-detected-in-one-group-percent", str(self.minimum_detected_in_one_group_percent),
            "--force-insert-for-gap-filling", str(self.force_insert_for_gap_filling),
            "--spectrum-similarity-tolerance", str(self.spectrum_similarity_tolerance),
            "--spectrum-similarity-factor", str(self.spectrum_similarity_factor),
        ]
        if self.msp_library_path:
            args.extend(("--msp-library-path", self.msp_library_path))
        return args


@dataclass(frozen=True)
class MzmlAlignmentSample:
    file_id: int
    file_name: str
    input_path: str


@dataclass(frozen=True)
class MzmlAlignedValue:
    file_id: int
    detected: bool
    gap_filled: bool
    peak_id: int
    precursor_mz: float
    rt_left: float
    rt: float
    rt_right: float
    height: float
    area: float
    signal_to_noise: float
    ms1_scan: int
    ms2_scan: int
    # Preserved from the single-file detector for gap-filling parity.
    estimated_noise: float = 1.0
    ms1_eic: dict[str, Any] | None = None


@dataclass(frozen=True)
class Ms2CollisionEnergySpectrum:
    collision_energy: float
    raw_spectrum_id: int
    spectrum: tuple[Ms2Peak, ...]


def _ce_json(feature, camel_case=False):
    flags = {"blankFiltered" if camel_case else "blank_filtered": True} if feature.blank_filtered else {}
    if not feature.ms2_by_collision_energy:
        return flags
    return {**flags, "ms2ByCollisionEnergy" if camel_case else "ms2_by_collision_energy":[{
        "collisionEnergy" if camel_case else "collision_energy": item.collision_energy,
        "rawSpectrumId" if camel_case else "raw_spectrum_id": item.raw_spectrum_id,
        "spectrum":[{"mz":p.mz,"intensity":p.intensity} for p in item.spectrum],
    } for item in feature.ms2_by_collision_energy],
        "primaryCollisionEnergy" if camel_case else "primary_collision_energy":feature.primary_collision_energy}


@dataclass(frozen=True)
class MzmlAlignedFeature:
    alignment_id: int
    precursor_mz: float
    rt: float
    representative_file_id: int
    representative_peak_id: int
    detected_count: int
    fill_percentage: float
    ms2: tuple[Ms2Peak, ...]
    values: tuple[MzmlAlignedValue, ...]
    ms2_by_collision_energy: tuple[Ms2CollisionEnergySpectrum, ...] = ()
    primary_collision_energy: float | None = None
    blank_filtered: bool = False


@dataclass(frozen=True)
class MzmlAlignmentResult:
    ion_mode: str
    reference_file_id: int
    samples: tuple[MzmlAlignmentSample, ...]
    features: tuple[MzmlAlignedFeature, ...]
    # Parameters are retained so the legacy writer can reproduce the old
    # MS-DIAL5 header instead of silently substituting defaults.
    alignment_parameters: dict[str, Any] | None = None
    alignment_name: str = "AlignResult"

    @property
    def ms2_features(self) -> tuple[MzmlAlignedFeature, ...]:
        return tuple(feature for feature in self.features if feature.ms2)

    def to_dict(self, *, camel_case: bool = False) -> dict[str, Any]:
        """Serialize the complete alignment matrix.

        ``camel_case=True`` is the historical LipidExplorer matrix form
        (``alignmentId``, ``precursorMz``, ``signalToNoise`` ...). The old
        MS-DIAL5 Website JSON has a different header and reduced value rows;
        use :meth:`to_legacy_dict` for that exact field layout.
        """
        if camel_case:
            sample_rows = [
                {"fileId": sample.file_id, "fileName": sample.file_name,
                 "inputPath": sample.input_path}
                for sample in self.samples
            ]
            feature_rows = []
            for feature in self.features:
                values = [
                    {"fileId": value.file_id, "detected": value.detected,
                     "gapFilled": value.gap_filled, "peakId": value.peak_id,
                     "precursorMz": value.precursor_mz, "rtLeft": value.rt_left,
                     "rt": value.rt, "rtRight": value.rt_right,
                     "height": value.height, "area": value.area,
                     "signalToNoise": value.signal_to_noise,
                     "estimatedNoise": value.estimated_noise,
                     "ms1Scan": value.ms1_scan, "ms2Scan": value.ms2_scan}
                    for value in feature.values
                ]
                feature_rows.append({
                    **_ce_json(feature, True),
                    "alignmentId": feature.alignment_id,
                    "precursorMz": feature.precursor_mz,
                    "rt": feature.rt,
                    "representativeFileId": feature.representative_file_id,
                    "representativePeakId": feature.representative_peak_id,
                    "detectedCount": feature.detected_count,
                    "fillPercentage": feature.fill_percentage,
                    "ms2": [{"mz": peak.mz, "intensity": peak.intensity,
                              **({"comment": peak.comment} if peak.comment is not None else {})}
                             for peak in feature.ms2],
                    "values": values,
                })
            return {"ionMode": self.ion_mode,
                    "referenceFileId": self.reference_file_id,
                    "alignmentName": self.alignment_name,
                    "alignmentParameters": self.alignment_parameters,
                    "samples": sample_rows, "features": feature_rows}

        return {
            "ion_mode": self.ion_mode,
            "reference_file_id": self.reference_file_id,
            "alignment_name": self.alignment_name,
            "alignment_parameters": self.alignment_parameters,
            "samples": [
                {"file_id": sample.file_id, "file_name": sample.file_name,
                 "input_path": sample.input_path}
                for sample in self.samples
            ],
            "features": [
                {
                    **_ce_json(feature),
                    "alignment_id": feature.alignment_id,
                    "precursor_mz": feature.precursor_mz,
                    "rt": feature.rt,
                    "representative_file_id": feature.representative_file_id,
                    "representative_peak_id": feature.representative_peak_id,
                    "detected_count": feature.detected_count,
                    "fill_percentage": feature.fill_percentage,
                    "ms2": [
                        {"mz": peak.mz, "intensity": peak.intensity,
                         **({"comment": peak.comment} if peak.comment is not None else {})}
                        for peak in feature.ms2
                    ],
                    "values": [
                        {
                            "file_id": value.file_id,
                            "detected": value.detected,
                            "gap_filled": value.gap_filled,
                            "peak_id": value.peak_id,
                            "precursor_mz": value.precursor_mz,
                            "rt_left": value.rt_left,
                            "rt": value.rt,
                            "rt_right": value.rt_right,
                            "height": value.height,
                            "area": value.area,
                            "signal_to_noise": value.signal_to_noise,
                            "estimated_noise": value.estimated_noise,
                            "ms1_scan": value.ms1_scan,
                            "ms2_scan": value.ms2_scan,
                        }
                        for value in feature.values
                    ],
                }
                for feature in self.features
            ],
        }

    def write_json(
        self,
        path: str | Path,
        *,
        camel_case: bool = True,
        indent: int | None = None,
    ) -> Path:
        """Write a complete alignment JSON file.

        This writes the native LipidExplorer matrix contract. Use
        :meth:`write_legacy_json` when an old MS-DIAL5 consumer requires its
        header and reduced per-file value layout.
        """
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(
            json.dumps(self.to_dict(camel_case=camel_case), ensure_ascii=False,
                       indent=indent, separators=None if indent is not None else (",", ":"))
            + "\n",
            encoding="utf-8",
        )
        return target

    def to_legacy_dict(
        self,
        *,
        alignment_name: str | None = None,
        format_name: str = "msdial_alignment",
        version: str = "1.0",
        parameters: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Serialize the field layout emitted by the old MS-DIAL5 runner.

        The runner's alignment JSON is snake-case and deliberately contains a
        smaller per-file value object than the native LipidExplorer contract.
        Keeping this as an explicit serializer lets callers compare or feed
        legacy consumers without dropping the richer native fields in
        :meth:`to_dict`.
        """
        if alignment_name is None:
            alignment_name = self.alignment_name
        if parameters is None and self.alignment_parameters is not None:
            parameters = dict(self.alignment_parameters)
        if parameters is None:
            parameters = {
                "rt_tolerance": 0.1,
                "rt_factor": 0.5,
                "ms1_tolerance": 0.015,
                "ms1_factor": 0.5,
                "spectrum_similarity_tolerance": 0.8,
                "spectrum_similarity_factor": 0.5,
                "gap_filling": True,
                "peak_count_filter": 0.0,
                "detected_in_one_group": 0.0,
            }
        samples = [
            {"file_id": sample.file_id, "name": sample.file_name}
            for sample in self.samples
        ]
        features = []
        for feature in self.features:
            values = []
            for value in feature.values:
                values.append({
                    "file_id": value.file_id,
                    "peak_id": value.peak_id,
                    "master_peak_id": value.peak_id,
                    "detected": value.detected,
                    "gap_filled": value.gap_filled,
                    "rt": value.rt,
                    "precursor_mz": value.precursor_mz,
                    "height": value.height,
                    "area": value.area,
                    "sn": _single_json_number(value.signal_to_noise),
                })
            features.append({
                "alignment_id": feature.alignment_id,
                "master_alignment_id": feature.alignment_id,
                "rt": feature.rt,
                "precursor_mz": feature.precursor_mz,
                "representative_file_id": feature.representative_file_id,
                "representative_peak_id": feature.representative_peak_id,
                "representative_master_peak_id": feature.representative_peak_id,
                "fill_percentage": _single_json_number(feature.fill_percentage),
                "detected_count": feature.detected_count,
                "ms2": [
                    {"mz": peak.mz, "intensity": peak.intensity}
                    for peak in feature.ms2
                ],
                "values": values,
            })
        return {
            "format": format_name,
            "version": version,
            "alignment_name": alignment_name,
            "ion_mode": self.ion_mode,
            "reference_file_id": self.reference_file_id,
            "parameters": parameters,
            "samples": samples,
            "features": features,
        }

    def write_legacy_json(
        self,
        path: str | Path,
        *,
        alignment_name: str | None = None,
        format_name: str = "msdial_alignment",
        version: str = "1.0",
        parameters: dict[str, Any] | None = None,
        indent: int | None = None,
    ) -> Path:
        """Write the old MS-DIAL5 alignment JSON field layout."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(
            json.dumps(
                self.to_legacy_dict(
                    alignment_name=alignment_name,
                    format_name=format_name,
                    version=version,
                    parameters=parameters,
                ),
                ensure_ascii=False,
                indent=indent,
                separators=None if indent is not None else (",", ":"),
            ) + "\n",
            encoding="utf-8",
        )
        return target

    def write_rulelib_json(
        self,
        output_dir: str | Path,
        *,
        precursor_tol_ppm: float = 5.0,
        product_tol_ppm: float = 8.0,
        product_threshold: float = 0.0,
        top_n: int = 20,
        all_collision_energies: bool = False,
    ) -> Path:
        """Write one rulelib input for each aligned feature with representative MS2."""
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        if all_collision_energies:
            energies = tuple(dict.fromkeys(ce.collision_energy for feature in self.features
                                           for ce in feature.ms2_by_collision_energy))
            if energies:
                manifests = []
                for energy in energies:
                    selected = []
                    for feature in self.features:
                        item = next((ce for ce in feature.ms2_by_collision_energy
                                     if ce.collision_energy == energy), None)
                        if item is not None:
                            selected.append(replace(feature, ms2=item.spectrum, primary_collision_energy=energy))
                    directory = out / f"ce_{round(energy*100)}"
                    manifest = replace(self, features=tuple(selected)).write_rulelib_json(
                        directory, precursor_tol_ppm=precursor_tol_ppm, product_tol_ppm=product_tol_ppm,
                        product_threshold=product_threshold, top_n=top_n)
                    manifests.append({"collision_energy":energy,"manifest":str(manifest.relative_to(out))})
                target = out / "collision_energies.json"
                target.write_text(json.dumps(manifests,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
                return target
        rows = [
            "json_file\talignment_id\trt\tprecursor_mz\tms2_peaks\tdetected_count"
            "\tfill_percentage\trepresentative_file_id\trepresentative_peak_id"
        ]
        for feature in self.ms2_features:
            filename = f"alignment_{feature.alignment_id:06d}.json"
            payload = {
                "precursor_mz": feature.precursor_mz,
                "precursor_tol_ppm": precursor_tol_ppm,
                "product_tol_ppm": product_tol_ppm,
                "product_threshold": product_threshold,
                "top_n": top_n,
                "polarity": self.ion_mode,
                "ms2": [
                    {"mz": peak.mz, "intensity": peak.intensity}
                    for peak in feature.ms2
                ],
                "rt": feature.rt,
                "metadata": {
                    "peak_id": feature.alignment_id,
                    "alignment_id": feature.alignment_id,
                    "rt": feature.rt,
                    "representative_file_id": feature.representative_file_id,
                    "representative_peak_id": feature.representative_peak_id,
                    "detected_count": feature.detected_count,
                    "fill_percentage": feature.fill_percentage,
                    "source_mzml": [sample.input_path for sample in self.samples],
                    **({"collision_energy":feature.primary_collision_energy}
                       if feature.primary_collision_energy is not None else {}),
                    **({"blank_filtered":True} if feature.blank_filtered else {}),
                },
            }
            if feature.primary_collision_energy is not None:
                spectrum = next((c for c in feature.ms2_by_collision_energy
                                 if c.collision_energy == feature.primary_collision_energy), None)
                if spectrum is not None:
                    payload["metadata"]["ms2_raw_spectrum_id"] = spectrum.raw_spectrum_id
            (out / filename).write_text(
                json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                encoding="utf-8",
            )
            rows.append("\t".join([
                filename, str(feature.alignment_id), f"{feature.rt:.9f}",
                f"{feature.precursor_mz:.8f}", str(len(feature.ms2)),
                str(feature.detected_count), f"{feature.fill_percentage:.6f}",
                str(feature.representative_file_id), str(feature.representative_peak_id),
            ]))
        manifest = out / "manifest.tsv"
        manifest.write_text("\n".join(rows) + "\n", encoding="utf-8")
        return manifest




def alignment_from_json(payload: dict[str, Any]) -> MzmlAlignmentResult:
    samples = tuple(
        MzmlAlignmentSample(
            file_id=int(_get(item, "file_id", "FileId", default=0)),
            file_name=str(_get(item, "file_name", "FileName", "name", "Name", default="")),
            input_path=str(_get(item, "input_path", "InputPath", default="")),
        )
        for item in (_get(payload, "samples", "Samples", default=[]) or [])
    )
    features: list[MzmlAlignedFeature] = []
    for raw in (_get(payload, "features", "Features", default=[]) or []):
        peaks = tuple(
            Ms2Peak(
                mz=float(_get(peak, "mz", "Mz", default=0.0)),
                intensity=float(_get(peak, "intensity", "Intensity", default=0.0)),
                comment=_get(peak, "comment", "Comment"),
            )
            for peak in (_get(raw, "ms2", "Ms2", default=[]) or [])
        )
        values = tuple(
            MzmlAlignedValue(
                file_id=int(_get(value, "file_id", "FileId", default=0)),
                detected=bool(_get(value, "detected", "Detected", default=False)),
                gap_filled=bool(_get(value, "gap_filled", "GapFilled", default=False)),
                peak_id=int(_get(value, "peak_id", "PeakId", default=-1)),
                precursor_mz=float(_get(value, "precursor_mz", "PrecursorMz", default=0.0)),
                rt_left=float(_get(value, "rt_left", "RtLeft", default=0.0)),
                rt=float(_get(value, "rt", "Rt", default=0.0)),
                rt_right=float(_get(value, "rt_right", "RtRight", default=0.0)),
                height=float(_get(value, "height", "Height", default=0.0)),
                area=float(_get(value, "area", "Area", default=0.0)),
                signal_to_noise=float(_get(value, "signal_to_noise", "SignalToNoise", "sn", "SN", default=0.0)),
                estimated_noise=_noise_from_json(value),
                ms1_scan=int(_get(value, "ms1_scan", "Ms1Scan", default=-1)),
                ms2_scan=int(_get(value, "ms2_scan", "Ms2Scan", default=-1)),
            )
            for value in (_get(raw, "values", "Values", default=[]) or [])
        )
        features.append(MzmlAlignedFeature(
            alignment_id=int(_get(raw, "alignment_id", "AlignmentId", default=-1)),
            precursor_mz=float(_get(raw, "precursor_mz", "PrecursorMz", default=0.0)),
            rt=float(_get(raw, "rt", "Rt", default=0.0)),
            representative_file_id=int(_get(raw, "representative_file_id", "RepresentativeFileId", default=-1)),
            representative_peak_id=int(_get(raw, "representative_peak_id", "RepresentativePeakId", default=-1)),
            detected_count=int(_get(raw, "detected_count", "DetectedCount", default=0)),
            fill_percentage=float(_get(raw, "fill_percentage", "FillPercentage", default=0.0)),
            ms2=peaks,
            values=values,
            ms2_by_collision_energy=tuple(Ms2CollisionEnergySpectrum(
                float(_get(c,'collision_energy','collisionEnergy')),
                int(_get(c,'raw_spectrum_id','rawSpectrumId')),_ms2_peaks_from_json(c['spectrum']))
                for c in _get(raw,'ms2_by_collision_energy','ms2ByCollisionEnergy',default=())),
            primary_collision_energy=_get(raw,'primary_collision_energy','primaryCollisionEnergy'),
            blank_filtered=bool(_get(raw,'blank_filtered','blankFiltered',default=False)),
        ))
    return MzmlAlignmentResult(
        ion_mode=str(_get(payload, "ion_mode", "IonMode", default="Negative")),
        reference_file_id=int(_get(payload, "reference_file_id", "ReferenceFileId", default=0)),
        samples=samples,
        features=tuple(features),
        alignment_parameters=(
            dict(_get(payload, "alignment_parameters", "alignmentParameters", "parameters", "Parameters"))
            if _get(payload, "alignment_parameters", "alignmentParameters", "parameters", "Parameters") is not None
            else None
        ),
        alignment_name=str(
            _get(payload, "alignment_name", "AlignmentName", default="AlignResult")
        ),
    )
