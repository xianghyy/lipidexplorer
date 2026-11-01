"""MS-DIAL PeakCount/QC/group and BlankFilter predicates (LGPL-3.0)."""
from collections import Counter
import numpy as np


def metadata(options, count):
    classes = tuple(options.sample_classes) or ("sample",)*count
    types = tuple(options.sample_types) or ("Sample",)*count
    if len(classes) != count or len(types) != count:
        raise ValueError("sample_classes and sample_types must match the effective input order")
    if any(t not in {"Sample", "QC", "Blank", "Standard"} for t in types):
        raise ValueError("sample_types must be Sample, QC, Blank, or Standard")
    if options.blank_filter_mode not in {"SampleMaxOverBlankAve", "SampleAveOverBlankAve"}:
        raise ValueError("unknown blank_filter_mode")
    return classes, types


def detection_passes(detected, options, classes, types):
    count = len(detected)
    # These two parameter expressions are computed as Single before their
    # constructor promotes the threshold to double.
    peak_threshold = float(np.float32(np.float32(options.peak_count_filter_percent)/np.float32(100)) * np.float32(count))
    if sum(detected) < peak_threshold:
        return False
    if options.qc_at_least_filter and any(t == "QC" and not d for d,t in zip(detected,types)):
        return False
    ratio = float(np.float32(options.minimum_detected_in_one_group_percent)/np.float32(100))
    totals = Counter(classes)
    counts = Counter(c for d,c in zip(detected,classes) if d)
    return any(counts[c] >= size * ratio for c,size in totals.items())


def blank_decision(heights, types, options, *, reference=False, suggested=False):
    """Return (keep, IsBlankFiltered), preserving the source zero-blank rule."""
    blanks = [h for h,t in zip(heights,types) if t == "Blank"]
    if not blanks:
        return True, False
    blank_mean = sum(blanks)/len(blanks)
    if blank_mean == 0:
        tiny = [h for h in heights if h < .0001]
        blank_mean = min(tiny)*.1 if tiny else 1.0
    threshold = blank_mean * float(np.float32(options.blank_fold_change))
    samples = [h for h,t in zip(heights,types) if t == "Sample"]
    if options.blank_filter_mode == "SampleMaxOverBlankAve":
        value = max(samples) if samples else 0.0
    else:
        value = sum(samples)/len(samples) if samples else 0.0
    if value < threshold:
        if options.keep_reference_matched_features and reference:
            return True, False
        if options.keep_suggested_features and suggested:
            return True, False
        return options.keep_removable_features, options.keep_removable_features
    return True, False
