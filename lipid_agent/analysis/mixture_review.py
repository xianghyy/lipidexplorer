"""Acquisition-grounded mixture warnings and optional bounded component extraction.

Warnings never delete a peak, change identification scores or confirm a lipid.
Component extraction reuses the scientific chromatogram model and returns a
separate derived spectrum; insufficient data and raw fallback remain explicit.
"""
from __future__ import annotations

from dataclasses import fields, replace
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

from .acquisition_context import (AcquisitionIndex, AcquisitionUnavailable, enrich_spectrum_context,
    source_file_for_spectrum)

PHOSPHOCHOLINE_MZ = 184.073321
CARBON13_DIFFERENCE = 1.003354835
VERSION = '1.0'


def _selection(package, feature_id, spectrum_id):
    feature = next((item for item in package.get('features', []) if item.get('feature_id') == feature_id), None)
    spectrum = next((item for item in package.get('spectra', []) if item.get('spectrum_id') == spectrum_id), None)
    if feature is None or spectrum is None or spectrum.get('feature_id') != feature_id:
        raise ValueError('spectrum does not belong to the selected feature/result')
    return feature, spectrum


def _window(context):
    window = context.get('isolation_window') or {}
    target, lower, upper = (window.get(key) for key in ('target_mz', 'lower_offset', 'upper_offset'))
    if any(value is None or not math.isfinite(value) for value in (target, lower, upper)):
        return None
    if target <= 0 or lower < 0 or upper < 0 or lower + upper <= 0:
        return None
    return target - lower, target + upper


def _ce(metadata):
    records = [record for record in metadata.get('collision_energy_records', [])
        if record.get('value') is not None and record.get('unit')]
    if len(records) != 1:
        return None
    return records[0]


def _headgroup_peaks(spectrum, ppm=10.):
    if str(spectrum.get('polarity', '')).lower() not in ('positive', '+', 'pos'):
        return []
    return [{'peak_id': peak.get('peak_id'), 'mz': peak['mz'], 'intensity': peak['intensity'],
        'ppm_to_reference': (peak['mz'] - PHOSPHOCHOLINE_MZ) / PHOSPHOCHOLINE_MZ * 1e6,
        'meaning': 'phosphocholine-related signal; shared by PC, SM and other compatible species'}
        for peak in spectrum.get('peaks', [])
        if abs(peak['mz'] - PHOSPHOCHOLINE_MZ) / PHOSPHOCHOLINE_MZ * 1e6 <= ppm][:8]


def _scope(package, feature_id, spectrum_id):
    return {'project_id': package.get('project_id'), 'result_id': package.get('result_id'),
        'feature_id': feature_id, 'spectrum_id': spectrum_id}


def inspect_mixture(package, feature_id, spectrum_id, source_files, cache_root, candidate_profile=None):
    """Return a bounded mixture warning; only registered, result-bound files are read."""
    feature, spectrum = _selection(package, feature_id, spectrum_id)
    source, reason = source_file_for_spectrum(package, spectrum, source_files)
    context = enrich_spectrum_context(spectrum, source, cache_root) if source else {
        'status': 'unavailable', 'reason': reason, 'source_sha256_verified': False}
    related = _headgroup_peaks(spectrum)
    candidates = [item for item in package.get('candidates', []) if item.get('spectrum_id') == spectrum_id]
    selected_ids = (candidate_profile or {}).get('candidate_ids')
    if selected_ids:
        candidates = [item for item in candidates if item.get('candidate_id') in selected_ids]
    classes = sorted({item.get('class_key') for item in candidates if item.get('class_key')})
    non_choline_candidates = any(value in ('PE', 'PA', 'PG', 'PI', 'PS', 'TG', 'DG', 'MG', 'Cer') for value in classes)
    warnings = []
    if related and non_choline_candidates:
        warnings.append('phosphocholine_signal_alongside_noncholine_candidates')
    result = {'version': VERSION, 'scope': _scope(package, feature_id, spectrum_id),
        'status': 'not_assessed', 'mixture_confirmed': False, 'fragment_origin_confirmed': False,
        'acquisition_context': context, 'candidate_classes_in_scope': classes,
        'phosphocholine_related_peaks': related, 'warnings': warnings,
        'co_isolation_opportunity': 'unknown', 'precursor_window_summary': None,
        'repeated_ms2_summary': {'status': 'unknown'},
        'deconvolution': {'status': 'not_requested', 'actual_saved_status': spectrum.get('deconvolution_status', 'unknown')},
        'limitations': ['A single m/z 184 signal does not identify PC or establish a mixture.',
            'Co-isolation conditions do not determine the origin of an individual fragment.',
            'Identical m/z or completely coeluting species can remain unresolved.'],
        'source_peaks_changed': False, 'engine_scores_changed': False, 'model_calls': 0}
    if context['status'] != 'available' or not context.get('source_sha256_verified'):
        result['status'] = 'suspected' if warnings else 'not_assessed'
        return result
    if not context.get('single_precursor_context', False):
        result['limitations'].append('Multiple precursor declarations are not resolved to one isolation event.')
        result['status'] = 'suspected' if warnings else 'unresolved'
        return result
    index = AcquisitionIndex(source, cache_root)
    try:
        metadata = index.metadata(context['scan_index'], context['native_id'])
        ms1, ms1_selection = index.precursor_ms1(metadata)
        window = _window(context)
        precursor_mz = context.get('selected_precursor_mz')
        if window and ms1 and precursor_mz is not None:
            raw_meta, masses, intensities = index.raw_spectrum(scan_index=ms1['scan_index'], native_id=ms1['native_id'])
            if raw_meta.get('centroided') is not True:
                result['limitations'].append('Profile or unspecified MS1 centroid state: ion counting and purity are not calculated.')
            elif raw_meta.get('polarity') not in ('positive', 'negative') or raw_meta.get('polarity') != context.get('polarity'):
                result['limitations'].append('The linked MS1 polarity is unknown or differs from the selected MS2; signal fraction is not calculated.')
            else:
                selected = sorted([(float(mass), float(intensity)) for mass, intensity in zip(masses, intensities)
                    if window[0] <= mass <= window[1] and intensity > 0], key=lambda item: item[1], reverse=True)
                tolerance = max(precursor_mz * 10e-6, .001)
                target_signals = [item for item in selected if abs(item[0] - precursor_mz) <= tolerance]
                target_intensity = sum(item[1] for item in target_signals)
                total_intensity = sum(item[1] for item in selected)
                charge = context.get('precursor_charge')
                charge_known = isinstance(charge, int) and 1 <= abs(charge) <= 4
                neighbor_records = []
                for mass, intensity in selected:
                    if abs(mass - precursor_mz) <= tolerance:
                        continue
                    isotope = charge_known and any(abs(mass - precursor_mz - CARBON13_DIFFERENCE * n / abs(charge))
                        <= tolerance for n in (1, 2, 3))
                    neighbor_records.append({'mz': mass, 'intensity': intensity,
                        'relative_to_selected_precursor': intensity / target_intensity if target_intensity > 0 else None,
                        'relation': 'possible_target_isotope' if isotope else 'additional_unassigned_signal'})
                additional = [row for row in neighbor_records if row['relation'] == 'additional_unassigned_signal']
                result['precursor_window_summary'] = {'ms1_scan_index': ms1['scan_index'], 'ms1_native_id': ms1['native_id'],
                    'ms1_selection': ms1_selection, 'window_mz': list(window), 'selected_precursor_mz': precursor_mz,
                    'ms1_rt': ms1.get('rt'), 'ms2_rt': context.get('rt'),
                    'ms1_ms2_rt_delta_min': context.get('precursor_ms1', {}).get('rt_delta_min'),
                    'positive_signal_count': len(selected), 'additional_unassigned_signal_count': len(additional),
                    'possible_target_isotope_count': len(neighbor_records) - len(additional),
                    'selected_precursor_signal_fraction_estimate': target_intensity / total_intensity
                        if target_intensity > 0 and total_intensity > 0 else None,
                    'estimate_meaning': 'MS1 signal fraction in recorded isolation window; not chemical confidence or MS2 fragment contribution',
                    'isotope_charge_known': charge_known, 'neighbors': neighbor_records[:12],
                    'neighbors_total': len(neighbor_records), 'neighbors_truncated': len(neighbor_records) > 12}
                result['co_isolation_opportunity'] = 'observed_additional_signal_in_window' if additional else 'no_additional_resolved_signal_observed'
                if additional:
                    warnings.append('additional_ms1_signal_inside_recorded_isolation_window')
        else:
            result['limitations'].append('Recorded isolation bounds, a precursor MS1 or selected precursor m/z is unavailable.')
        if context.get('rt') is not None and _ce(context):
            width = max(float(feature.get('rt_right') or context['rt']) - float(feature.get('rt_left') or context['rt']), .05)
            scans, truncated = index.scan_metadata(ms_level=2, rt_left=context['rt'] - width,
                rt_right=context['rt'] + width, limit=256)
            current_ce = _ce(context)
            consistent = [scan for scan in scans if _ce(scan) and _ce(scan)['accession'] == current_ce['accession']
                and _ce(scan)['unit'] == current_ce['unit'] and abs(_ce(scan)['value'] - current_ce['value']) <= .01
                and scan.get('selected_precursor_mz') is not None and precursor_mz is not None
                and abs(scan['selected_precursor_mz'] - precursor_mz) <= max(precursor_mz * 10e-6, .001)
                and scan.get('polarity') == context.get('polarity')]
            result['repeated_ms2_summary'] = {'status': 'metadata_only', 'consistent_scan_count': len(consistent),
                'scan_indices': [scan['scan_index'] for scan in consistent[:20]], 'scan_indices_total': len(consistent),
                'scan_window_truncated': truncated, 'raw_fragment_traces_extracted': False}
        else:
            result['limitations'].append('RT or activation energy value/unit is missing; repeated MS2 comparability is unknown.')
        result['status'] = 'suspected' if warnings else 'unresolved'
    except (AcquisitionUnavailable, OSError, ValueError) as exc:
        result['limitations'].append(str(exc))
        result['status'] = 'suspected' if warnings else 'unresolved'
    return result


def deconvolve_selected_spectrum(package, feature_id, spectrum_id, source_files, cache_root,
                                options=None, *, minimum_repeat_scans=7, max_products=256):
    """Execute bounded scientific component extraction, explicitly preserving raw fallback.

    This is an explicit analysis action, not part of ordinary inspect_mixture.
    A returned component is not a chemically validated assignment to PE/PC.
    """
    feature, spectrum = _selection(package, feature_id, spectrum_id)
    result = {'version': VERSION, 'scope': _scope(package, feature_id, spectrum_id),
        'status': 'unsupported', 'source_peaks_changed': False, 'engine_scores_changed': False,
        'mixture_resolved': False, 'chemical_origin_confirmed': False,
        'derived_spectrum': None, 'diagnostics': {}, 'reason': None, 'model_calls': 0}
    source, reason = source_file_for_spectrum(package, spectrum, source_files)
    if source is None:
        result['reason'] = reason
        return result
    context = enrich_spectrum_context(spectrum, source, cache_root)
    result['acquisition_context'] = context
    if context['status'] != 'available' or not context.get('source_sha256_verified'):
        result['reason'] = context.get('reason') or 'source_sha256_not_verified'
        return result
    try:
        if minimum_repeat_scans < 7 or not 1 <= max_products <= 512:
            raise ValueError('component extraction requires at least 7 repeat scans and at most 512 products')
        if not context.get('single_precursor_context'):
            raise AcquisitionUnavailable('multiple precursor declarations are unsupported')
        acquisition = str(spectrum.get('acquisition_type') or package.get('method', {}).get('processing', {}).get('acquisition_type') or '').upper()
        if acquisition not in ('DDA', 'DIA', 'SWATH', 'AIF'):
            raise AcquisitionUnavailable('acquisition type is not explicitly available')
        energy = _ce(context)
        if not energy:
            raise AcquisitionUnavailable('activation CE value/unit/type is missing or ambiguous')
        rt = context.get('rt')
        left, right = feature.get('rt_left'), feature.get('rt_right')
        precursor_mz = context.get('selected_precursor_mz') or feature.get('precursor_mz')
        if any(value is None for value in (rt, left, right, precursor_mz)) or not left <= rt <= right or right <= left:
            raise AcquisitionUnavailable('a valid source RT and feature peak range are required')
        if context.get('centroided') is not True:
            raise AcquisitionUnavailable('component extraction requires explicit centroid MS2 data')
        index = AcquisitionIndex(source, cache_root)
        scans, truncated = index.scan_metadata(ms_level=2, rt_left=left-(right-left), rt_right=right+(right-left), limit=256)
        if truncated:
            raise AcquisitionUnavailable('component extraction scan window exceeds bounded scan limit')
        compatible = []
        for scan in scans:
            scan_ce = _ce(scan)
            if not scan_ce or scan_ce['accession'] != energy['accession'] or scan_ce['unit'] != energy['unit']:
                continue
            if abs(scan_ce['value'] - energy['value']) > .01 or scan['polarity'] != context['polarity']:
                continue
            if not scan.get('single_precursor_context') or scan.get('centroided') is not True:
                continue
            if acquisition == 'AIF':
                compatible.append(scan)
            elif acquisition == 'DDA':
                mz = scan.get('selected_precursor_mz')
                if mz is not None and abs(mz - precursor_mz) <= max(precursor_mz * 10e-6, .001):
                    compatible.append(scan)
            else:
                window = _window(scan)
                if window and window[0] <= precursor_mz <= window[1]:
                    compatible.append(scan)
        result['diagnostics']['compatible_scan_count'] = len(compatible)
        if len(compatible) < minimum_repeat_scans:
            raise AcquisitionUnavailable('insufficient comparable repeat MS2 scans for chromatographic component extraction')
        from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
        from LipidExplorer.dataprocess.prossmzml.acquisition import retrieve_product_intensities
        from LipidExplorer.dataprocess.prossmzml.ms2_model import deconvolve_chromatograms
        from LipidExplorer.dataprocess.prossmzml.processor import _moving_average, _curate_ms2_peaks, _validate_options
        import numpy as np
        if isinstance(options, MzmlProcessingOptions):
            settings = options
        else:
            names = {field.name for field in fields(MzmlProcessingOptions)}
            if options is not None and not isinstance(options, dict):
                raise ValueError('component extraction options must be a processing options object')
            if options and set(options) - names:
                raise ValueError('unknown component extraction setting: ' + ', '.join(sorted(set(options) - names)))
            raw_options = {key: value for key, value in package.get('method', {}).get('processing', {}).items() if key in names}
            raw_options.update(options or {})
            settings = MzmlProcessingOptions(**{key: value for key, value in raw_options.items() if key in names})
        settings = replace(settings, acquisition_type=acquisition, do_ms2_chrom_deconvolution=True)
        _validate_options(settings)
        _, source_masses, source_intensities = index.raw_spectrum(context['scan_index'], context['native_id'])
        curated = _curate_ms2_peaks(SimpleNamespace(mz=source_masses, intensity=source_intensities, centroided=True),
            precursor_mz, settings)
        original = [(peak.mz, peak.intensity) for peak in curated]
        if not original:
            raise AcquisitionUnavailable('source spectrum has no evaluable centroid products')
        if len(original) > max_products:
            raise AcquisitionUnavailable('source spectrum exceeds bounded product limit; no silent peak selection')
        original.sort()
        products = [item[0] for item in original]
        times = [scan['rt'] for scan in compatible]
        if any(times[i] >= times[i+1] for i in range(len(times)-1)):
            raise AcquisitionUnavailable('repeat MS2 retention times must strictly increase')
        columns = []
        for scan in compatible:
            _, masses, intensities = index.raw_spectrum(scan['scan_index'], scan['native_id'])
            if any(masses[i] > masses[i+1] for i in range(len(masses)-1)):
                raise AcquisitionUnavailable('raw centroid masses must be sorted for source-compatible extraction')
            columns.append(retrieve_product_intensities(products, SimpleNamespace(mz=masses, intensity=intensities),
                settings.centroid_ms2_tolerance))
        traces = np.asarray(columns, dtype=np.float64).T
        traces = np.asarray([_moving_average(trace, settings.smoothing_level) for trace in traces])
        top = min(range(len(times)), key=lambda i: abs(times[i] - rt))
        if top < 3 or len(times)-top-1 < 3:
            raise AcquisitionUnavailable('target scan lacks sufficient product-trace points on both sides')
        diagnostics = {}
        derived = deconvolve_chromatograms(times, traces, products, top, settings, diagnostics)
        result['diagnostics'].update({'source_scan_indices': [scan['scan_index'] for scan in compatible],
            'target_scan_position': top, 'product_count': len(products),
            'model_count': len(diagnostics.get('models', [])), 'pattern': diagnostics.get('pattern'),
            'original_product_count': len(original), 'minimum_repeat_scans': minimum_repeat_scans,
            'gate_meaning': 'engineering minimum; not a validated chemical identification threshold'})
        parameters = {field.name: getattr(settings, field.name) for field in fields(settings)}
        result['method'] = {'name': 'existing_native_ms2_chromatogram_model', 'parameters': parameters,
            'chemical_validation': 'not_calibrated_for_fragment_origin_assignment',
            'raw_provider_compatibility': 'original_mzml_arrays_then_existing_native_curation',
            'implementation_sha256': {name: hashlib.sha256(Path(function.__code__.co_filename).read_bytes()).hexdigest()
                for name, function in [('ms2_model', deconvolve_chromatograms), ('acquisition', retrieve_product_intensities),
                    ('processor', _curate_ms2_peaks)]}}
        if derived is None or not len(derived):
            result['status'] = 'raw_fallback'
            result['reason'] = 'chromatogram model could not produce an evaluable component; source spectrum retained'
            return result
        if settings.keep_original_precursor_isotopes:
            boundary = precursor_mz - float(np.float32(settings.centroid_ms2_tolerance))
            derived = [item for item in derived if item[0] < boundary] + [item for item in original if item[0] >= boundary]
            derived.sort(key=lambda item: item[0])
        rows = [{'mz': float(item[0]), 'intensity': float(item[1])} for item in derived]
        if any(not math.isfinite(row['mz']) or not math.isfinite(row['intensity']) or row['intensity'] < 0 for row in rows):
            result['status'] = 'raw_fallback'
            result['reason'] = 'component model returned invalid values; source spectrum retained'
            return result
        identity = {'scope': result['scope'], 'source_sha256': context['source_sha256'],
            'scans': result['diagnostics']['source_scan_indices'], 'parameters': parameters, 'peaks': rows}
        derived_id = 'derived_spectrum_' + hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(',', ':')).encode()).hexdigest()[:32]
        result['status'] = 'derived_spectrum'
        result['derived_spectrum'] = {'spectrum_id': derived_id, 'source_spectrum_id': spectrum_id,
            'feature_id': feature_id, 'source_sha256': context['source_sha256'],
            'representation': 'chromatographic_component', 'peaks': rows,
            'collision_energy_record': energy, 'source_scan_indices': result['diagnostics']['source_scan_indices']}
        result['reason'] = 'component extraction succeeded; chemical fragment origin and mixture resolution remain unconfirmed'
        return result
    except (AcquisitionUnavailable, OSError, ValueError, TypeError, RuntimeError) as exc:
        result['reason'] = str(exc)
        return result
