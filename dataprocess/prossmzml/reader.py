"""Small, dependency-light mzML reader used by the native Python backend.

The MS-DIAL bridge used to delegate all mzML decoding to the .NET
``StandardDataProvider``.  This module is deliberately limited to the mzML
contract that LipidExplorer needs: scan metadata, centroid m/z/intensity
arrays, polarity, retention time, and MS2 precursor information. It does not
interpret lipid annotations. By default it preserves all decoded centroid
pairs; the processing pipeline requests a separate MS-DIAL5 provider-compatibility
mode when reproducing the deployed C# processing boundary.

The reader uses ``xml.etree`` and ``numpy`` when available.  A tuple based
fallback keeps the module importable in minimal Python installations, although
the native feature extractor requires numpy for practical sized files.
"""

from __future__ import annotations

import base64
import binascii
import hashlib
import os
import pickle
import re
import struct
import tempfile
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator
from xml.etree import ElementTree as ET

from .numpress import NumpressError, decode_numpress

try:  # numpy is an optional import for the reader itself.
    import numpy as np
except ImportError:  # pragma: no cover - exercised only in minimal installs
    np = None  # type: ignore[assignment]

try:  # Optional XML accelerator; all numerical decoding is shared.
    from lxml import etree as _lxml
except ImportError:  # pragma: no cover - minimal installation
    _lxml = None


MZML_NS = "http://psi.hupo.org/ms/mzml"
_SCAN_NUMBER = re.compile(r"(?:^|\s)scan[= :](\d+)", re.IGNORECASE)


class MzmlFormatError(ValueError):
    """Raised when an mzML spectrum cannot be decoded."""


@dataclass(frozen=True)
class MzmlSpectrum:
    """One decoded mzML spectrum.

    ``index`` is the zero-based spectrum index from mzML.  It is the stable
    identifier used by the native backend for ``ms1_scan`` and ``ms2_scan``.
    ``scan_number`` retains the vendor scan number when the native id exposes
    one.
    """

    index: int
    spectrum_id: str
    scan_number: int
    ms_level: int
    rt: float
    polarity: str
    mz: object
    intensity: object
    precursor_mz: float | None = None
    precursor_scan_ref: str | None = None
    isolation_lower: float | None = None
    isolation_upper: float | None = None
    centroided: bool | None = None
    isolation_target_mz: float | None = None
    collision_energy: float = 0.0
    precursor_collision_energy: float = 0.0

    @property
    def is_ms1(self) -> bool:
        return self.ms_level == 1

    @property
    def is_ms2(self) -> bool:
        return self.ms_level == 2


@dataclass(frozen=True)
class MzmlRun:
    """Decoded spectra and file level polarity metadata."""

    input_path: str
    spectra: tuple[MzmlSpectrum, ...]

    @property
    def ms1(self) -> tuple[MzmlSpectrum, ...]:
        return tuple(spectrum for spectrum in self.spectra if spectrum.is_ms1)

    @property
    def ms2(self) -> tuple[MzmlSpectrum, ...]:
        return tuple(spectrum for spectrum in self.spectra if spectrum.is_ms2)

    @property
    def polarity(self) -> str:
        modes = {s.polarity for s in self.spectra if s.polarity in {"Positive", "Negative"}}
        if len(modes) == 1:
            return next(iter(modes))
        if len(modes) > 1:
            return "Mixed"
        return "Unknown"


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _children(element: ET.Element, name: str) -> Iterator[ET.Element]:
    # ElementTree filters a qualified tag in C. mzML descendants share the
    # document namespace; avoid a Python split/test for every unrelated node.
    namespace = element.tag.rsplit("}", 1)[0] + "}" if "}" in element.tag else ""
    yield from element.iter(namespace + name)


def _cv_params(element: ET.Element, wanted: frozenset[str] | None = None) -> dict[str, tuple[str, str]]:
    """Return accession/name -> (value, unit accession) for an element."""
    values: dict[str, tuple[str, str]] = {}
    for child in _children(element, "cvParam"):
        accession = child.attrib.get("accession", "")
        name = child.attrib.get("name", "").lower()
        use_accession = bool(accession) and (wanted is None or accession in wanted)
        use_name = bool(name) and (wanted is None or name in wanted)
        if not use_accession and not use_name:
            continue
        value = child.attrib.get("value", "")
        unit = child.attrib.get("unitAccession") or child.attrib.get("unitName", "")
        if use_accession:
            values[accession] = (value, unit)
        if use_name:
            values[name] = (value, unit)
    return values


_SPECTRUM_CV = frozenset({'MS:1000511', 'ms level', 'MS:1000129', 'negative scan',
    'MS:1000130', 'positive scan', 'MS:1000128', 'MS:1000127', 'MS:1000827', 'MS:1000045'})
_RT_CV = frozenset({'MS:1000016', 'scan start time'})
_PRECURSOR_CV = frozenset({'MS:1000744', 'selected ion m/z', 'MS:1000827',
    'isolation window target m/z', 'MS:1000828', 'isolation window lower offset',
    'MS:1000829', 'isolation window upper offset'})


def _float(value: str | None, default: float | None = None) -> float | None:
    if value is None or value == "":
        return default
    try:
        return float(value)
    except ValueError:
        return default


def _decode_array(binary: str, *, compressed: bool, bits: int,
                  integer: bool = False, numpress: str | None = None) -> object:
    try:
        raw = base64.b64decode("".join(binary.split()), validate=True)
    except (binascii.Error, ValueError) as exc:
        raise MzmlFormatError("invalid base64 binary array in mzML") from exc
    if compressed:
        try:
            raw = zlib.decompress(raw)
        except zlib.error as exc:
            raise MzmlFormatError("invalid zlib-compressed binary array in mzML") from exc
    if numpress is not None:
        try:
            decoded = decode_numpress(raw, numpress)
        except NumpressError as exc:
            raise MzmlFormatError(str(exc)) from exc
        return np.asarray(decoded, dtype=np.float64) if np is not None else decoded
    if bits not in (32, 64):
        raise MzmlFormatError(f"unsupported mzML floating point width: {bits}")
    item_size = bits // 8
    if len(raw) % item_size:
        raise MzmlFormatError("binary array byte length is not aligned to its data type")
    if np is not None:
        dtype = np.dtype(("<i" if integer else "<f") + str(item_size))
        return np.frombuffer(raw, dtype=dtype).copy()
    code = ("i" if bits == 32 else "q") if integer else ("f" if bits == 32 else "d")
    return tuple(struct.unpack(f"<{len(raw) // item_size}{code}", raw))


def _decode_binary_arrays(spectrum: ET.Element) -> tuple[object, object]:
    mz_array: object = np.empty(0, dtype=float) if np is not None else ()
    intensity_array: object = np.empty(0, dtype=float) if np is not None else ()
    arrays = list(_children(spectrum, "binaryDataArray"))
    for array in arrays:
        params = _cv_params(array)
        is_mz = "MS:1000514" in params or "m/z array" in params
        is_intensity = "MS:1000515" in params or "intensity array" in params
        if not (is_mz or is_intensity):
            continue
        numpress_terms = {
            "MS:1002312": ("linear", False), "MS:1002313": ("pic", False),
            "MS:1002314": ("slof", False), "MS:1002746": ("linear", True),
            "MS:1002747": ("pic", True), "MS:1002748": ("slof", True),
        }
        encodings = [value for key, value in numpress_terms.items() if key in params]
        modes = {value[0] for value in encodings}
        if len(modes) > 1:
            raise MzmlFormatError("mzML array declares conflicting Numpress modes")
        numpress = next(iter(modes), None)
        float32 = "MS:1000521" in params or "32-bit float" in params
        float64 = "MS:1000523" in params or "64-bit float" in params
        int32 = "MS:1000519" in params or "32-bit integer" in params
        int64 = "MS:1000522" in params or "64-bit integer" in params
        types = [float32, float64, int32, int64]
        if sum(types) > 1 or (not numpress and sum(types) != 1):
            raise MzmlFormatError("mzML m/z/intensity array must declare exactly one numeric type")
        bits = 64 if float64 or int64 else 32

        compression_names = {
            name for name in params
            if "compression" in name.lower() and not name.startswith("MS:")
        }
        supported_names = {"zlib compression", "no compression",
            "ms-numpress linear prediction compression", "ms-numpress positive integer compression",
            "ms-numpress short logged float compression",
            "ms-numpress linear prediction compression followed by zlib compression",
            "ms-numpress positive integer compression followed by zlib compression",
            "ms-numpress short logged float compression followed by zlib compression"}
        unsupported_compression = compression_names - supported_names
        if unsupported_compression:
            raise MzmlFormatError(
                "unsupported mzML m/z/intensity compression: "
                + ", ".join(sorted(unsupported_compression))
            )
        has_zlib = ("MS:1000574" in params or "zlib compression" in params
                    or any(value[1] for value in encodings))
        has_no_compression = "MS:1000576" in params or "no compression" in params
        if has_no_compression and (has_zlib or numpress is not None):
            raise MzmlFormatError("mzML array declares conflicting compression modes")
        compressed = has_zlib
        binary = next((node.text or "" for node in _children(array, "binary")), "")
        decoded = _decode_array(binary, compressed=compressed, bits=bits,
                                integer=int32 or int64, numpress=numpress)
        if is_mz:
            mz_array = decoded
        elif is_intensity:
            intensity_array = decoded
    if len(mz_array) != len(intensity_array):
        raise MzmlFormatError("mzML m/z and intensity arrays have different lengths")
    return mz_array, intensity_array


def _scan_rt(spectrum: ET.Element) -> float:
    for scan in _children(spectrum, "scan"):
        params = _cv_params(scan, _RT_CV)
        value, unit = params.get("MS:1000016", params.get("scan start time", ("0", "")))
        rt = _float(value, 0.0) or 0.0
        unit_name = "".join(str(unit).lower().split())
        # UO:0000031 is minute; UO:0000010 is second.  Some exporters only
        # provide a unitName, which is represented by the normalized key here.
        if unit_name in {"uo:0000010", "second", "seconds", "s"}:
            rt /= 60.0
        return rt
    return 0.0


def _polarity(params: dict[str, tuple[str, str]]) -> str:
    if "MS:1000129" in params or "negative scan" in params:
        return "Negative"
    if "MS:1000130" in params or "positive scan" in params:
        return "Positive"
    return "Unknown"


def _precursor(spectrum: ET.Element) -> tuple[float | None, str | None, float | None, float | None]:
    precursor = next(iter(_children(spectrum, "precursor")), None)
    if precursor is None:
        return None, None, None, None
    selected = _cv_params(precursor, _PRECURSOR_CV)
    mz = _float(selected.get("MS:1000744", selected.get("selected ion m/z", (None, "")))[0])
    if mz is None:
        mz = _float(selected.get("MS:1000827", selected.get("isolation window target m/z", (None, "")))[0])
    lower = _float(selected.get("MS:1000828", selected.get("isolation window lower offset", (None, "")))[0])
    upper = _float(selected.get("MS:1000829", selected.get("isolation window upper offset", (None, "")))[0])
    return mz, precursor.attrib.get("spectrumRef"), lower, upper


def _parse_spectrum(
    element: ET.Element, fallback_index: int, *, msdial_provider_compat: bool = False,
) -> MzmlSpectrum:
    attrs = element.attrib
    index = int(attrs.get("index", fallback_index))
    spectrum_id = attrs.get("id", str(index))
    match = _SCAN_NUMBER.search(spectrum_id)
    scan_number = int(match.group(1)) if match else index + 1
    params = _cv_params(element, _SPECTRUM_CV)
    level = int(float(params.get("MS:1000511", params.get("ms level", ("1", "")))[0] or 1))
    mz, intensity = _decode_binary_arrays(element)
    declared_length = attrs.get("defaultArrayLength")
    if declared_length is not None and len(mz) != int(declared_length):
        raise MzmlFormatError(f"spectrum {spectrum_id}: defaultArrayLength does not match decoded arrays")
    if msdial_provider_compat and len(mz):
        # The deployed MS-DIAL5 RawDataAccess provider returns the same mzML
        # centroid arrays with their final pair omitted. This was verified
        # against all 9,846 CB_10min_1, 9,750 CB_10min_2, and 10,392
        # CB_10min_3 spectra by hashing each C# array against the Python prefix.
        mz = mz[:-1]
        intensity = intensity[:-1]
    precursor_mz, precursor_ref, lower, upper = _precursor(element)
    return MzmlSpectrum(
        index=index,
        spectrum_id=spectrum_id,
        scan_number=scan_number,
        ms_level=level,
        rt=_scan_rt(element),
        polarity=_polarity(params),
        mz=mz,
        intensity=intensity,
        precursor_mz=precursor_mz,
        precursor_scan_ref=precursor_ref,
        isolation_lower=lower,
        isolation_upper=upper,
        centroided=(False if "MS:1000128" in params else True if "MS:1000127" in params else None),
        isolation_target_mz=_float(params.get("MS:1000827", (None, ""))[0]),
        # RawDataAccess's mzML reader stores activation CE in RawPrecursor,
        # leaving RawSpectrum.CollisionEnergy at its default zero. MS-DIAL's
        # assignment and MS2Dec read the latter. Keep the actual metadata too.
        collision_energy=(0.0 if msdial_provider_compat else
                          _float(params.get("MS:1000045", ("0", ""))[0]) or 0.0),
        precursor_collision_energy=_float(params.get("MS:1000045", ("0", ""))[0]) or 0.0,
    )


def iter_spectra(
    path: str | Path, *, msdial_provider_compat: bool = False,
) -> Iterator[MzmlSpectrum]:
    """Stream decoded spectra, optionally matching MS-DIAL5 RawDataAccess."""
    source = Path(path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    count = 0
    parameter_groups: dict[str, tuple[dict[str, str], ...]] = {}
    has_group_ref = False
    try:
        with source.open("rb") as handle:
            fast_xml = _can_filter_xml_events(handle)
            events = (_lxml.iterparse(handle, events=("end",),
                       tag=("{*}spectrum", "spectrum", "{*}referenceableParamGroup", "referenceableParamGroup",
                            "{*}referenceableParamGroupRef", "referenceableParamGroupRef"),
                       no_network=True, resolve_entities=False, remove_comments=True,
                       remove_pis=True, huge_tree=True)
                      if fast_xml else ET.iterparse(handle, events=("end",)))
            for event, element in events:
                kind = _local_name(element.tag)
                if kind == "referenceableParamGroupRef":
                    has_group_ref = True
                    continue
                if kind == "referenceableParamGroup":
                    parameter_groups[element.attrib["id"]] = tuple(
                        dict(cv.attrib) for cv in _children(element, "cvParam")
                    )
                    element.clear()
                    continue
                if kind != "spectrum":
                    continue
                # Resolve references at their own scope (scan/binary array/
                # spectrum) before extracting metadata. No process-global map.
                if has_group_ref:
                    for parent in list(element.iter()):
                        for child in list(parent):
                            if _local_name(child.tag) == "referenceableParamGroupRef":
                                key = child.attrib.get("ref", "")
                                if key not in parameter_groups:
                                    raise MzmlFormatError(f"undefined referenceableParamGroup: {key}")
                                for attrs in parameter_groups[key]:
                                    tag = parent.tag.rsplit("}", 1)[0] + "}cvParam" if "}" in parent.tag else "cvParam"
                                    parent.append(parent.makeelement(tag, attrs))
                has_group_ref = False
                yield _parse_spectrum(element, count, msdial_provider_compat=msdial_provider_compat)
                count += 1
                element.clear()
                if fast_xml:
                    # Release completed siblings; decoded arrays own their
                    # data and do not depend on the XML tree's lifetime.
                    while element.getprevious() is not None:
                        del element.getparent()[0]
    except _XML_PARSE_ERRORS as exc:
        raise MzmlFormatError(f"cannot parse mzML XML: {source}") from exc


_XML_PARSE_ERRORS = (ET.ParseError,) if _lxml is None else (ET.ParseError, _lxml.XMLSyntaxError)


def _can_filter_xml_events(handle) -> bool:
    """Use C event filtering only for ordinary mzML without a DTD.

    XML declarations, comments and the real root are checked with the original
    parser. DTD/entity and UTF-16 inputs retain its behavior. Explicit etree
    selection and installations without lxml keep the original reader.
    """
    if _lxml is None or os.environ.get('LIPIDEXPLORER_XML_BACKEND', 'auto').lower() == 'etree':
        return False
    prefix = handle.read(65536)
    handle.seek(0)
    if b'\x00' in prefix or b'<!DOCTYPE' in prefix or b'<!ENTITY' in prefix:
        return False
    parser = ET.XMLPullParser(events=('start',))
    try:
        parser.feed(prefix)
        first = next(parser.read_events(), None)
    except ET.ParseError:
        return False
    return first is not None and _local_name(first[1].tag) in {'mzML', 'indexedmzML'}


_DECODE_CACHE_VERSION = 5


def _decode_cache_path(
    source: Path,
    *,
    msdial_provider_compat: bool,
    cache_dir: str | Path | None,
) -> Path | None:
    """Return a content-versioned cache path, or ``None`` when disabled."""
    disabled = os.environ.get("LIPIDEXPLORER_MZML_CACHE", "0").strip().lower()
    if disabled in {"0", "false", "off", "no"}:
        return None
    root_value = cache_dir or os.environ.get("LIPIDEXPLORER_MZML_CACHE_DIR")
    if root_value is None:
        root = Path(tempfile.gettempdir()) / "lipidexplorer_mzml_cache"
    else:
        root = Path(root_value).expanduser()
    try:
        stat = source.stat()
    except OSError:
        return None
    identity = (
        str(source), stat.st_size, stat.st_mtime_ns,
        _DECODE_CACHE_VERSION, bool(msdial_provider_compat),
    )
    digest = hashlib.sha256(repr(identity).encode("utf-8")).hexdigest()
    return root / f"{digest}.pickle"


def _load_decode_cache(
    cache_path: Path | None,
    source: Path,
    *,
    msdial_provider_compat: bool,
) -> MzmlRun | None:
    if cache_path is None or not cache_path.is_file():
        return None
    try:
        with cache_path.open("rb") as handle:
            payload = pickle.load(handle)
        stat = source.stat()
        if payload.get("version") != _DECODE_CACHE_VERSION:
            return None
        if payload.get("source") != str(source):
            return None
        if payload.get("size") != stat.st_size or payload.get("mtime_ns") != stat.st_mtime_ns:
            return None
        if bool(payload.get("provider_compat")) != bool(msdial_provider_compat):
            return None
        run = payload.get("run")
        return run if isinstance(run, MzmlRun) else None
    except (OSError, EOFError, pickle.PickleError, AttributeError, KeyError, TypeError, ValueError):
        return None


def _store_decode_cache(
    cache_path: Path | None,
    source: Path,
    run: MzmlRun,
    *,
    msdial_provider_compat: bool,
) -> None:
    if cache_path is None:
        return
    try:
        stat = source.stat()
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "version": _DECODE_CACHE_VERSION,
            "source": str(source),
            "size": stat.st_size,
            "mtime_ns": stat.st_mtime_ns,
            "provider_compat": bool(msdial_provider_compat),
            "run": run,
        }
        # Atomic replacement prevents concurrent alignment workers from seeing
        # a partial pickle. A failed cache write never affects processing.
        with tempfile.NamedTemporaryFile(
            mode="wb", dir=cache_path.parent,
            prefix=cache_path.name + ".", suffix=".tmp", delete=False,
        ) as handle:
            temporary = Path(handle.name)
            pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(temporary, cache_path)
    except (OSError, pickle.PickleError, TypeError, ValueError):
        try:
            if "temporary" in locals():
                temporary.unlink(missing_ok=True)
        except OSError:
            pass


def read_mzml(
    path: str | Path,
    *,
    msdial_provider_compat: bool = False,
    cache_dir: str | Path | None = None,
) -> MzmlRun:
    """Decode one mzML into an immutable run.

    ``msdial_provider_compat=True`` drops the terminal m/z-intensity pair
    from each spectrum, matching the deployed MS-DIAL5 raw-data provider.
    Decoded spectra are cached by source path, size, mtime and compatibility
    mode. The cache stores the exact NumPy arrays produced by the reader and
    therefore does not alter any processing operation or floating point order.
    Set ``LIPIDEXPLORER_MZML_CACHE=0`` to disable it, or provide ``cache_dir``
    for an explicit cache location.
    """
    source = Path(path).expanduser().resolve()
    cache_path = _decode_cache_path(
        source, msdial_provider_compat=msdial_provider_compat, cache_dir=cache_dir,
    )
    cached = _load_decode_cache(
        cache_path, source, msdial_provider_compat=msdial_provider_compat,
    )
    if cached is not None:
        return cached
    spectra = tuple(iter_spectra(source, msdial_provider_compat=msdial_provider_compat))
    if not spectra:
        raise MzmlFormatError(f"mzML contains no spectra: {source}")
    run = MzmlRun(str(source), spectra)
    _store_decode_cache(
        cache_path, source, run, msdial_provider_compat=msdial_provider_compat,
    )
    return run


__all__ = ["MzmlFormatError", "MzmlRun", "MzmlSpectrum", "iter_spectra", "read_mzml"]
