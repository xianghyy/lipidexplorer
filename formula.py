from __future__ import annotations

import functools
import re
from dataclasses import dataclass


# Monoisotopic masses (aka exact mass) for the most common elements.
# Values are standard NIST-like monoisotopic masses.
_MONO_MASS = {
    "H": 1.00782503223,
    # Deuterium (2H). The library sometimes uses 'D' explicitly.
    "D": 2.01410177812,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "F": 18.99840316273,
    "Cl": 34.968852682,
    "Br": 78.9183376,
    "I": 126.9044719,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "Li": 7.0160034366,
}

# Electron mass for charge correction when converting neutral exact mass to ion m/z.
_ELECTRON_MASS = 0.000548579909065


_formula_token = re.compile(r"([A-Z][a-z]?)([-+]?\d+)")
_packed_formula = re.compile(r"^([A-Z][a-z]?[-+]?\d+)+$")


@dataclass(frozen=True)
class Formula:
    """A minimal chemical formula with integer atom counts (can be negative).

    This is intentionally lightweight for LipidExplorer's expression needs.
    """

    atoms: dict[str, int]

    def exact_mass(self) -> float:
        mass = 0.0
        for el, n in self.atoms.items():
            if n == 0:
                continue
            if el not in _MONO_MASS:
                raise ValueError(f"Unsupported element in formula: {el}")
            mass += _MONO_MASS[el] * n
        return mass


@functools.lru_cache(maxsize=16384)
def parse_formula(text: str) -> Formula:
    """Parse a simple formula string like "C5 H6 N5" or "H-3 O-1".

    Notes:
    - The library uses spaces between tokens.
    - Counts may be negative (e.g. H-2), meaning subtraction.
    - This parser expects explicit counts (as seen in library.xml expressions).
    """

    t = (text or "").strip()
    if not t:
        return Formula(atoms={})

    atoms: dict[str, int] = {}
    parts = t.split()
    # Support packed form without spaces, e.g. "H2O1" or "C6H13".
    if len(parts) == 1 and _packed_formula.match(parts[0]):
        packed = parts[0]
        parts = [m.group(0) for m in _formula_token.finditer(packed)]
    i = 0
    while i < len(parts):
        part = parts[i]
        i += 1

        # Some library entries may contain combined tokens like "HO-1" or "NH4".
        # Normalize them into supported element tokens.
        if part.startswith("HO") and len(part) > 2:
            # e.g. HO-1 -> H-1 O-1
            suffix = part[2:]
            parts.extend([f"H{suffix}", f"O{suffix}"])
            continue
        if part.startswith("NH") and len(part) > 2:
            # e.g. NH4 -> N1 H4
            suffix = part[2:]
            parts.extend(["N1", f"H{suffix}"])
            continue

        m = _formula_token.fullmatch(part)
        if not m:
            raise ValueError(f"Invalid formula token: {part!r} (from {text!r})")
        el = m.group(1)
        n = int(m.group(2))
        atoms[el] = atoms.get(el, 0) + n

    return Formula(atoms=atoms)


def ion_mz_from_neutral_mass(neutral_mass: float, charge: int) -> float:
    """Convert neutral exact mass to ion m/z by electron mass correction.

    For positive ions (charge > 0): m/z = (M - z*me) / z
    For negative ions (charge < 0): m/z = (M + |z|*me) / |z|

    This is a small correction but helps ppm-level matching.
    """

    if charge == 0:
        raise ValueError("charge cannot be 0")

    z = abs(charge)
    if charge > 0:
        return (neutral_mass - z * _ELECTRON_MASS) / z
    return (neutral_mass + z * _ELECTRON_MASS) / z


def neutral_mass_from_ion_mz(mz: float, charge: int) -> float:
    """Inverse of :func:`ion_mz_from_neutral_mass`.

    The returned value is the ion's neutral-equivalent mass before division by
    charge.  For precursor candidate search the caller then subtracts the
    adduct formula mass to obtain the neutral molecule mass.
    """

    if charge == 0:
        raise ValueError("charge cannot be 0")

    z = abs(charge)
    if charge > 0:
        return float(mz) * z + z * _ELECTRON_MASS
    return float(mz) * z - z * _ELECTRON_MASS
