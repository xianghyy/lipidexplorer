from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields, is_dataclass, replace
import os
from pathlib import Path
import uuid
from typing import Any, Iterable


def _dataclass_json_fields(value):
    """Expose one dataclass at a time, preserving asdict field order."""
    if is_dataclass(value) and not isinstance(value, type):
        return {f.name: getattr(value, f.name) for f in fields(value)}
    raise TypeError(f'Object of type {type(value).__name__} is not JSON serializable')


@dataclass(frozen=True)
class Ms2Peak:
    mz: float
    intensity: float
    comment: str | None = None


@dataclass(frozen=True)
class MzmlFeature:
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
    ion_mode: str
    precursor_type: str = ""
    name: str = "Unknown"
    ms2: tuple[Ms2Peak, ...] = field(default_factory=tuple)
    # Isotope metadata is required by the alignment cleanup stage. Older JSON
    # files omit it and are read as zero.
    isotope_weight_number: int = 0
    # Noise estimated by the MS-DIAL peak detector on the full EIC. The
    # tolerance recalculation reuses this value; it is not recomputed from
    # the shortened recalculation window. It is appended to preserve the old
    # positional MzmlFeature construction contract.
    estimated_noise: float = 1.0
    # MS-DIAL carries both PeakAreaAboveZero (`area`) and
    # PeakAreaAboveBaseline into alignment. Older exported feature JSON does
    # not contain the latter, so None means the baseline-specific value is
    # unavailable and callers should fall back to `area`.
    area_above_baseline: float | None = None
    # PeakSpotting records the CE candidates across both assignment passes.
    # The selected MSDec spectrum may have a different scan from ms2_scan when
    # a caller explicitly requests a collision energy.
    ms2_scan_ce: tuple[tuple[int, float], ...] = field(default_factory=tuple)
    ms2_raw_spectrum_id: int = -1
    # Actual EIC passed to final quantification, including its smoothing window.
    # This is display/export data and never participates in peak scoring.
    ms1_eic: dict[str, Any] | None = None

    @property
    def has_ms2(self) -> bool:
        return bool(self.ms2)

    def to_rulelib_payload(
        self,
        *,
        polarity: str | None = None,
        precursor_tol_ppm: float = 5.0,
        product_tol_ppm: float = 8.0,
        product_threshold: float = 0.0,
        top_n: int = 20,
        source: str | None = None,
    ) -> dict[str, Any]:
        """Convert one processed MS2 feature to the rulelib input contract."""
        resolved_polarity = polarity or self.ion_mode
        return {
            "precursor_mz": self.precursor_mz,
            "precursor_tol_ppm": precursor_tol_ppm,
            "product_tol_ppm": product_tol_ppm,
            "product_threshold": product_threshold,
            "top_n": top_n,
            "polarity": resolved_polarity,
            "ms2": [
                {"mz": peak.mz, "intensity": peak.intensity}
                for peak in self.ms2
            ],
            "metadata": {
                "peak_id": self.peak_id,
                "rt": self.rt,
                "rt_left": self.rt_left,
                "rt_right": self.rt_right,
                "precursor_type_from_msdial": self.precursor_type or None,
                "ion_mode": self.ion_mode,
                "height": self.height,
                "area": self.area,
                "sn": self.signal_to_noise,
                "estimated_noise": self.estimated_noise,
                "ms1_scan": self.ms1_scan,
                "ms2_scan": self.ms2_scan,
                "name_from_msdial": self.name,
                "source_mzml": source,
            },
        }


@dataclass(frozen=True)
class MzmlProcessingOptions:
    """Options matching the historical LipidExplorer MS-DIAL run.

    The old parameter template omitted ``Smoothing level``. MS-DIAL therefore
    used its constructor default of 3; retaining that value is required for
    feature parity with the archived run. Set it explicitly to experiment with
    another processing method.
    """

    ion_mode: str = "Negative"
    smoothing_level: int = 1
    minimum_amplitude: float = 1000.0
    minimum_datapoints: float = 3.0
    mass_slice_width: float = 0.010
    retention_time_begin: float = 0.0
    retention_time_end: float = 20.0
    mass_range_begin: float = 100.0
    mass_range_end: float = 1500.0
    ms2_mass_range_begin: float = 50.0
    ms2_mass_range_end: float = 1500.0
    centroid_ms1_tolerance: float = 0.005
    centroid_ms2_tolerance: float = 0.010
    max_charge_number: int = 2
    # MS-DIAL ChromDecBaseParam defaults. They matter even for DDA because
    # Ms2Dec first curates the top scan with these cutoffs before returning
    # the raw MS/MS spectrum.
    ms2_amplitude_cutoff: float = 0.0
    ms2_relative_amplitude_cutoff: float = 0.0
    remove_after_precursor: bool = True
    kept_isotope_range: float = 5.0
    # DIA is accepted as an alias for MS-DIAL's SWATH acquisition enum.
    acquisition_type: str = "DDA"
    # None selects the source workflow default: off for DDA, on for SWATH/AIF.
    do_ms2_chrom_deconvolution: bool | None = None
    # Optional legacy export quirk. The default MS-DIAL provider compatibility
    # already removes the terminal raw centroid before processing; enabling
    # this applies an additional output-side drop and is not source parity.
    ms2_terminal_point_compat: bool = False
    # Multi-threaded worker pool default. Set above 1 to use unlocked worker pools.
    # Runtime clamps it to the processor quota.
    num_threads: int = 4
    ms2_data_type: str = "Auto"  # Auto reads the per-spectrum profile CV term.
    target_collision_energy: float = -1.0
    ms2_sigma_window: float = 0.5
    ms2_average_peak_width: float = 30.0
    keep_original_precursor_isotopes: bool = False
    # Auto follows SpectrumDeconvolutionProcess (one collection per AIF CE).
    # Single exposes the explicit Ms2Dec core call used by the first port.
    ms2_collection_mode: str = "auto"
    # Auto adapts AIF activation CE when the provider spectrum CE is missing.
    # DDA/SWATH stay provider-compatible. Provider selects strict old semantics;
    # precursor explicitly selects mzML activation metadata for every MSn scan.
    collision_energy_source: str = "auto"
    consider_br_cl_isotopes: bool = False

    def to_cli_args(self) -> list[str]:
        return [
            "--ion-mode", self.ion_mode,
            "--smoothing-level", str(self.smoothing_level),
            "--minimum-amplitude", str(self.minimum_amplitude),
            "--minimum-datapoints", str(self.minimum_datapoints),
            "--mass-slice-width", str(self.mass_slice_width),
            "--rt-begin", str(self.retention_time_begin),
            "--rt-end", str(self.retention_time_end),
            "--ms1-begin", str(self.mass_range_begin),
            "--ms1-end", str(self.mass_range_end),
            "--ms2-begin", str(self.ms2_mass_range_begin),
            "--ms2-end", str(self.ms2_mass_range_end),
            "--ms1-tolerance", str(self.centroid_ms1_tolerance),
            "--ms2-tolerance", str(self.centroid_ms2_tolerance),
            "--max-charge", str(self.max_charge_number),
            "--ms2-amplitude-cutoff", str(self.ms2_amplitude_cutoff),
            "--ms2-relative-amplitude-cutoff", str(self.ms2_relative_amplitude_cutoff),
            "--remove-after-precursor", str(self.remove_after_precursor),
            "--kept-isotope-range", str(self.kept_isotope_range),
            "--acquisition-type", self.acquisition_type,
            "--do-ms2-chrom-deconvolution", str(
                self.acquisition_type.upper() != "DDA" if self.do_ms2_chrom_deconvolution is None
                else self.do_ms2_chrom_deconvolution),
            "--ms2-data-type", self.ms2_data_type,
            "--target-collision-energy", str(self.target_collision_energy),
            "--ms2-sigma-window", str(self.ms2_sigma_window),
            "--ms2-average-peak-width", str(self.ms2_average_peak_width),
            "--keep-original-precursor-isotopes", str(self.keep_original_precursor_isotopes),
            "--ms2-collection-mode", self.ms2_collection_mode,
            "--consider-br-cl-isotopes", str(self.consider_br_cl_isotopes),
            "--collision-energy-source", self.collision_energy_source,
            "--ms2-terminal-point-compat", str(self.ms2_terminal_point_compat),
            "--threads", str(self.num_threads),
        ]


@dataclass(frozen=True)
class Ms2DeconvolutionSpectrum:
    peak_id: int
    raw_spectrum_id: int
    spectrum: tuple[Ms2Peak, ...]


@dataclass(frozen=True)
class Ms2DeconvolutionCollection:
    collision_energy: float
    spectra: tuple[Ms2DeconvolutionSpectrum, ...]

    @property
    def suffix(self) -> str:
        # MSDecResultCollection.SerializeWithCEAsync, banker's rounding.
        return str(round(self.collision_energy * 100.0))


@dataclass(frozen=True)
class MzmlProcessingResult:
    input_path: str
    features: tuple[MzmlFeature, ...]
    ms2_collections: tuple[Ms2DeconvolutionCollection, ...] = ()
    primary_collision_energy: float | None = None

    def write_json(self, path: str | Path, *, indent: int | None = 2) -> Path:
        """Write full precision features and every CE collection."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        # Dense AIF results contain millions of ions. Stream the same JSON
        # schema without a complete recursive asdict copy and giant string.
        # Replace only after serialization succeeds, retaining the previous
        # target if any invalid numeric value or write error is encountered.
        temporary = None
        try:
            temporary = target.with_name('.' + target.name + '.' + uuid.uuid4().hex + '.tmp')
            descriptor = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
            with os.fdopen(descriptor, 'w', encoding='utf-8') as stream:
                if target.exists():
                    os.chmod(temporary, target.stat().st_mode & 0o777)
                json.dump(self, stream, default=_dataclass_json_fields,
                          ensure_ascii=False, indent=indent, allow_nan=False)
                stream.write('\n')
            os.replace(temporary, target)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
        return target

    def for_collision_energy(self, collision_energy: float) -> "MzmlProcessingResult":
        collections = tuple(c for c in self.ms2_collections if c.collision_energy==collision_energy)
        if len(collections)!=1:
            raise ValueError(f"expected one collection for CE {collision_energy}; found {len(collections)}")
        spectra = {s.peak_id:s for s in collections[0].spectra}
        features = tuple(replace(f, ms2=spectra[f.peak_id].spectrum,
                                  ms2_raw_spectrum_id=spectra[f.peak_id].raw_spectrum_id) for f in self.features)
        return replace(self, features=features, ms2_collections=collections,
                       primary_collision_energy=collision_energy)

    @property
    def ms2_features(self) -> tuple[MzmlFeature, ...]:
        return tuple(feature for feature in self.features if feature.has_ms2)

    @staticmethod
    def _msdial_feature_dict(feature: MzmlFeature) -> dict[str, Any]:
        # This is the schema used by the archived LipidExplorer runner's
        # ``internal_features.json``.  Keep PascalCase and the integer IonMode
        # value so old comparison and import tools can consume native output.
        ion_mode = {"positive": 0, "negative": 1, "both": 2}.get(
            feature.ion_mode.strip().lower(), 1
        )
        return {
            "PeakId": feature.peak_id,
            "PrecursorMz": feature.precursor_mz,
            "RtLeft": feature.rt_left,
            "Rt": feature.rt,
            "RtRight": feature.rt_right,
            "Height": feature.height,
            "Area": feature.area,
            "SignalToNoise": feature.signal_to_noise,
            "Ms1Scan": feature.ms1_scan,
            "Ms2Scan": feature.ms2_scan,
            "IonMode": ion_mode,
            "PrecursorType": feature.precursor_type,
            "Name": feature.name,
            "Ms2": [
                {"Mz": peak.mz, "Intensity": peak.intensity,
                 "Comment": peak.comment}
                for peak in feature.ms2
            ],
        }

    def to_msdial_dict(self) -> dict[str, Any]:
        """Return the archived ``internal_features.json`` contract."""
        features = [self._msdial_feature_dict(feature) for feature in self.features]
        return {
            "InputPath": self.input_path,
            "Features": features,
            "Ms2Features": [
                feature for feature in features if feature["Ms2"]
            ],
        }

    def write_msdial_json(
        self,
        path: str | Path,
        *,
        indent: int | None = None,
    ) -> Path:
        """Write a PascalCase file compatible with old runner output."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(
            json.dumps(self.to_msdial_dict(), ensure_ascii=False,
                       indent=indent,
                       separators=None if indent is not None else (",", ":"))
            + "\n",
            encoding="utf-8",
        )
        return target

    def write_rulelib_json(
        self,
        output_dir: str | Path,
        *,
        polarity: str | None = None,
        precursor_tol_ppm: float = 5.0,
        product_tol_ppm: float = 8.0,
        product_threshold: float = 0.0,
        top_n: int = 20,
        all_collision_energies: bool = False,
    ) -> Path:
        """Write one rulelib JSON per MS2 feature and a deterministic manifest."""
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        if all_collision_energies and self.ms2_collections:
            rows = []
            for c in self.ms2_collections:
                selected = self.for_collision_energy(c.collision_energy)
                manifest = selected.write_rulelib_json(out / ("ce_"+c.suffix), polarity=polarity,
                    precursor_tol_ppm=precursor_tol_ppm,product_tol_ppm=product_tol_ppm,
                    product_threshold=product_threshold,top_n=top_n)
                rows.append({"collision_energy":c.collision_energy,"features":len(selected.ms2_features),
                             "manifest":str(manifest.relative_to(out))})
            manifest = out / 'collision_energy_manifest.json'
            manifest.write_text(json.dumps(rows,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
            return manifest
        rows: list[str] = [
            "json_file\tpeak_id\trt\tprecursor_mz\tprecursor_type\tms2_peaks"
            "\theight\tarea\tsn\tms1_scan\tms2_scan\tname"
        ]
        source = self.input_path
        for feature in self.ms2_features:
            filename = (
                f"peak_{feature.peak_id:05d}_mz_{feature.precursor_mz:.5f}"
                f"_rt_{feature.rt:.3f}.json"
            )
            path = out / filename
            payload = feature.to_rulelib_payload(
                polarity=polarity,
                precursor_tol_ppm=precursor_tol_ppm,
                product_tol_ppm=product_tol_ppm,
                product_threshold=product_threshold,
                top_n=top_n,
                source=source,
            )
            if self.primary_collision_energy is not None and self.primary_collision_energy>0:
                payload['metadata']['collision_energy'] = self.primary_collision_energy
                payload['metadata']['ms2_raw_spectrum_id'] = feature.ms2_raw_spectrum_id
            path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            rows.append("\t".join([
                filename, str(feature.peak_id), f"{feature.rt:.9f}",
                f"{feature.precursor_mz:.8f}", feature.precursor_type or "None",
                str(len(feature.ms2)), str(feature.height), str(feature.area),
                str(feature.signal_to_noise), str(feature.ms1_scan),
                str(feature.ms2_scan), feature.name,
            ]))
        manifest = out / "manifest.tsv"
        manifest.write_text("\n".join(rows) + "\n", encoding="utf-8")
        return manifest


def _get(obj: dict[str, Any], *names: str, default: Any = None) -> Any:
    """Read a field from PascalCase, camelCase, or snake_case JSON."""
    for name in names:
        if name in obj:
            return obj[name]
    normalized = {
        "".join(character for character in str(key).lower() if character.isalnum()): value
        for key, value in obj.items()
    }
    for name in names:
        key = "".join(character for character in name.lower() if character.isalnum())
        if key in normalized:
            return normalized[key]
    return default


def _ms2_peaks_from_json(peaks) -> tuple[Ms2Peak, ...]:
    return tuple(Ms2Peak(float(_get(p, "mz", "Mz", default=0.0)),
                         float(_get(p, "intensity", "Intensity", default=0.0)),
                         _get(p, "comment", "Comment")) for p in peaks or ())


def _noise_from_json(payload: dict[str, Any]) -> float:
    value = _get(payload, "estimated_noise", "EstimatedNoise", default=None)
    return 1.0 if value is None else float(value)


def result_from_json(payload: dict[str, Any]) -> MzmlProcessingResult:
    raw_features = _get(payload, "features", "Features", default=[])
    features: list[MzmlFeature] = []
    for raw in raw_features:
        raw_peaks = _get(raw, "ms2", "Ms2", default=[]) or []
        peaks = tuple(
            Ms2Peak(
                mz=float(_get(peak, "mz", "Mz", default=0.0)),
                intensity=float(_get(peak, "intensity", "Intensity", default=0.0)),
                comment=_get(peak, "comment", "Comment"),
            )
            for peak in raw_peaks
        )
        ion_mode = _get(raw, "ion_mode", "IonMode", default="Negative")
        if isinstance(ion_mode, int):
            ion_mode = {0: "Positive", 1: "Negative", 2: "Both"}.get(ion_mode, "Negative")
        feature_area = float(_get(raw, "area", "Area", default=0.0))
        raw_baseline_area = _get(raw, "area_above_baseline", "AreaAboveBaseline", default=None)
        features.append(MzmlFeature(
            peak_id=int(_get(raw, "peak_id", "PeakId", default=-1)),
            precursor_mz=float(_get(raw, "precursor_mz", "PrecursorMz", default=0.0)),
            rt_left=float(_get(raw, "rt_left", "RtLeft", default=0.0)),
            rt=float(_get(raw, "rt", "Rt", default=0.0)),
            rt_right=float(_get(raw, "rt_right", "RtRight", default=0.0)),
            height=float(_get(raw, "height", "Height", default=0.0)),
            area=feature_area,
            area_above_baseline=(float(raw_baseline_area) if raw_baseline_area is not None else None),
            signal_to_noise=float(_get(raw, "signal_to_noise", "SignalToNoise", default=0.0)),
            estimated_noise=_noise_from_json(raw),
            ms1_scan=int(_get(raw, "ms1_scan", "Ms1Scan", default=-1)),
            ms2_scan=int(_get(raw, "ms2_scan", "Ms2Scan", default=-1)),
            ion_mode=str(ion_mode),
            precursor_type=str(_get(raw, "precursor_type", "PrecursorType", default="") or ""),
            name=str(_get(raw, "name", "Name", default="Unknown") or "Unknown"),
            ms2=peaks,
            isotope_weight_number=int(_get(raw, "isotope_weight_number", "IsotopeWeightNumber", default=0) or 0),
            ms2_scan_ce=tuple((int(scan),float(ce)) for scan,ce in _get(raw,"ms2_scan_ce",default=())),
            ms2_raw_spectrum_id=int(_get(raw,"ms2_raw_spectrum_id",default=-1)),
        ))
    return MzmlProcessingResult(
        input_path=str(_get(payload, "input_path", "InputPath", default="")),
        features=tuple(features),
        ms2_collections=tuple(Ms2DeconvolutionCollection(float(c['collision_energy']),tuple(
            Ms2DeconvolutionSpectrum(int(s['peak_id']),int(s['raw_spectrum_id']),
                                    _ms2_peaks_from_json(s['spectrum'])) for s in c['spectra']))
            for c in _get(payload,'ms2_collections',default=())),
        primary_collision_energy=_get(payload,'primary_collision_energy',default=None),
    )
