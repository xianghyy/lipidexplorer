"""Formula and mass calculation helpers for N-acyl serotonin."""
from __future__ import annotations

import re

MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400
MASS_ELECTRON = 0.0005485799

# Serotonin core is C10 H12 N2 O (MW 176.09496)
# Serotonin radical coupled to fatty acyl: C10 H11 N2 O
# Fatty acyl is C_c H_{2c - 2db + 1} O
# Total neutral formula: C_{c+10} H_{2c - 2db + 12} N2 O2


def parse_fa_chain(chain_str: str) -> tuple[int, int]:
    """Parse chain specification 'C:DB' into (carbons, double_bonds)."""
    m = re.match(r"^(\d+):(\d+)", str(chain_str).strip())
    if not m:
        raise ValueError(f"Invalid FA chain specification: {chain_str}")
    return int(m.group(1)), int(m.group(2))


def calculate_n_acyl_serotonin_neutral_mass(chain_str: str) -> float:
    """Calculate the neutral monoisotopic mass of N-acyl serotonin."""
    c, db = parse_fa_chain(chain_str)
    total_c = c + 10
    total_h = 2 * c - 2 * db + 12
    return total_c * MASS_C + total_h * MASS_H + 2 * MASS_N + 2 * MASS_O


def calculate_n_acyl_serotonin_ion_mz(chain_str: str, adduct: str = "+H") -> float:
    """Calculate the theoretical m/z of an N-acyl serotonin ion."""
    neutral = calculate_n_acyl_serotonin_neutral_mass(chain_str)
    adduct = str(adduct).strip()
    if adduct in ("+H", "[M+H]+"):
        return neutral + MASS_H - MASS_ELECTRON
    elif adduct in ("-H", "[M-H]-"):
        return neutral - MASS_H + MASS_ELECTRON
    elif adduct in ("+NH4", "[M+NH4]+"):
        return neutral + MASS_N + 4 * MASS_H - MASS_ELECTRON
    elif adduct in ("+Na", "[M+Na]+"):
        return neutral + 22.98976928 - MASS_ELECTRON
    else:
        return neutral + MASS_H - MASS_ELECTRON
