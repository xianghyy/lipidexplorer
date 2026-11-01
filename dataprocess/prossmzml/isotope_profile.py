"""Reachable C/H nominal isotope simulation from MS-DIAL IsotopeCalculator.

This retains BasicMathematics' unchecked UInt64 products and the original
left-to-right element multiplication. See licenses/MSDIAL-NOTICE.txt.
"""
from functools import lru_cache
import math


def binomial_u64(n, k):
    if k == 0 or n == k:
        return 1
    mask = (1 << 64) - 1
    numerator = denominator = 1
    for i in range(n-k+1, n+1):
        numerator = numerator * i & mask
    for i in range(1, k+1):
        denominator = denominator * i & mask
    return numerator // denominator if denominator else 1


def _element(n, ratio, mass_difference, size):
    abundance, masses = [0.0]*size, [0]*size
    for i in range(n+1):
        value = float(binomial_u64(n, i)) * math.pow(ratio, i)
        mass = round(mass_difference * i)
        if abs(mass) > size-1:
            break
        abundance[mass] += value
        masses[mass] = mass
    return abundance, masses


@lru_cache(maxsize=512)
def alkane_nominal_profile(carbon_count, size=16):
    carbon_count = max(1, carbon_count)
    # These are the archived DLL's embedded IUPAC database values, retained
    # rather than substituting a newer abundance/mass table.
    carbon, cm = _element(carbon_count, 1.07/98.93, 13.0033548378-12.0, size)
    hydrogen, hm = _element(carbon_count*2, .0115/99.9885, 2.0141017778-1.00782503207, size)
    output = [0.0]*size
    for i in range(size):
        for j in range(size):
            mass = cm[i]+hm[j]
            if mass <= size-1:
                output[mass] += carbon[i]*hydrogen[j]
    return tuple(value*100.0 for value in output)
