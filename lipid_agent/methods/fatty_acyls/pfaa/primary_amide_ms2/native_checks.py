"""Formula and mass calculation helpers for PFAA (Primary fatty acid amides)."""
from __future__ import annotations

import re

MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400
MASS_P = 30.97376163
MASS_ELECTRON = 0.0005485799


def parse_fa_chain(chain_str: str) -> tuple[int, int]:
    """Parse chain specification 'C:DB' into (carbons, double_bonds)."""
    m = re.match(r"^(\d+):(\d+)", str(chain_str).strip())
    if not m:
        raise ValueError(f"Invalid FA chain specification: {chain_str}")
    return int(m.group(1)), int(m.group(2))


def calculate_pfaa_neutral_mass(chain_str: str) -> float:
    """Calculate the neutral monoisotopic mass of primary amide R-CONH2.
    Formula: C_c H_{2c - 2db + 1} N O
    """
    c, db = parse_fa_chain(chain_str)
    h = 2 * c - 2 * db + 1
    return c * MASS_C + h * MASS_H + MASS_N + MASS_O


def calculate_pfaa_ion_mz(chain_str: str, adduct: str = "+H") -> float:
    """Calculate the theoretical m/z of a PFAA ion."""
    neutral = calculate_pfaa_neutral_mass(chain_str)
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
