"""MS-DIAL SpectralCentroiding/DataAccess profile-spectrum path.

MS1 chromatograms integrate the provider's original profile points. The local
maximum method is applied to MS2 spectra, after the configured mass range is
selected, exactly where DataAccess.GetCentroidMassSpectra invokes it.
"""
from __future__ import annotations

import numpy as np

from .kernels import compile_scalar


@compile_scalar
def spectrum_smoothing(values, level=3):
    # This overload scatters in source-point order; the chromatogram overload
    # interleaves the updates differently. Do not substitute a convolution.
    n = len(values)
    work = np.zeros(n + level * 2 + 2, dtype=np.float64)
    for i in range(n):
        work[i] += values[i]
        work[i + level + 1] -= values[i] * 2.0
        work[i + level * 2 + 2] += values[i]
    for i in range(1, len(work)):
        work[i] += work[i - 1]
    for i in range(1, len(work)):
        work[i] += work[i - 1]
    for i in range(min(level, n)):
        work[i + level] += values[i] * ((level - i + 1) * (level - i) // 2)
    for i in range(min(level, n)):
        work[n - 1 - i + level] += values[n - 1 - i] * ((level - i + 1) * (level - i) // 2)
    return work[level:level + n] / ((level + 1) * (level + 1))


@compile_scalar
def local_maximum_indices(smoothed, margin=2.0, absolute=0.0, relative=0.0):
    maxima = []
    peak_max = -np.finfo(np.float64).max
    for i in range(2, len(smoothed) - 2):
        a, b, c, d, e = smoothed[i - 2:i + 3]
        if c > peak_max:
            peak_max = c
        if ((c > b and c > d) or (a < b and b <= c and c > d)
                or (e < d and d <= c and c > b)):
            maxima.append(i)
    selected = []
    i = 0
    # Source intentionally does not emit an unpaired final local maximum.
    while i < len(maxima) - 1:
        top = maxima[i]
        if maxima[i + 1] - top <= margin:
            if smoothed[top] <= smoothed[maxima[i + 1]]:
                top = maxima[i + 1]
            i += 1
        if smoothed[top] >= absolute and smoothed[top] >= peak_max * relative / 100.0:
            selected.append(top)
        i += 1
    return np.asarray(selected, dtype=np.int64)


def centroid_profile(mz, intensity, threshold=0.0):
    """DataAccess profile path, including its original-spectrum fallback."""
    mz = np.asarray(mz, dtype=np.float64)
    intensity = np.asarray(intensity, dtype=np.float64)
    smoothed = spectrum_smoothing(intensity)
    indices = local_maximum_indices(smoothed, absolute=float(threshold))
    if len(indices):
        return mz[indices], smoothed[indices]
    return mz, intensity
