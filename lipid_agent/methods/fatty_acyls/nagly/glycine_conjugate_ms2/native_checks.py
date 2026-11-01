"""Formula and mass calculation helpers for NAGly (N-acyl glycines and FAHFA glycines)."""
from __future__ import annotations

import re

MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400
MASS_ELECTRON = 0.0005485799


def parse_fa_chain(chain_str: str) -> tuple[int, int]:
    """Parse chain specification 'C:DB' into (carbons, double_bonds)."""
    m = re.match(r"^(\d+):(\d+)", str(chain_str).strip())
    if not m:
        raise ValueError(f"Invalid FA chain specification: {chain_str}")
    return int(m.group(1)), int(m.group(2))


def calculate_nagly_neutral_mass(r1_str: str, r2_str: str | None = None) -> float:
    """Calculate neutral monoisotopic mass of NAGly:
    - N-acyl glycine (1 chain): R1-CO-NH-CH2-COOH -> C_{c+2} H_{2c - 2db + 3} N O3
    - FAHFA glycine (2 chains): R1-COO-R2-CO-NH-CH2-COOH -> C_{c1+c2+2} H_{2(c1+c2) - 2(db1+db2) + 3} N O5
    """
    c1, db1 = parse_fa_chain(r1_str)
    if r2_str:
        c2, db2 = parse_fa_chain(r2_str)
        total_c = c1 + c2 + 2
        total_h = 2 * (c1 + c2) - 2 * (db1 + db2) + 3
        total_o = 5
    else:
        total_c = c1 + 2
        total_h = 2 * c1 - 2 * db1 + 3
        total_o = 3
    return total_c * MASS_C + total_h * MASS_H + MASS_N + total_o * MASS_O


def calculate_nagly_ion_mz(r1_str: str, r2_str: str | None = None, adduct: str = "-H") -> float:
    """Calculate theoretical m/z of a NAGly ion."""
    neutral = calculate_nagly_neutral_mass(r1_str, r2_str)
    adduct = str(adduct).strip()
    if adduct in ("-H", "[M-H]-"):
        return neutral - MASS_H + MASS_ELECTRON
    elif adduct in ("+H", "[M+H]+"):
        return neutral + MASS_H - MASS_ELECTRON
    elif adduct in ("+NH4", "[M+NH4]+"):
        return neutral + MASS_N + 4 * MASS_H - MASS_ELECTRON
    elif adduct in ("+Na", "[M+Na]+"):
        return neutral + 22.98976928 - MASS_ELECTRON
    else:
        return neutral - MASS_H + MASS_ELECTRON
