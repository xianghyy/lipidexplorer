"""Formula and mass calculation helpers for NAGln (N-acyl glutamines)."""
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


def calculate_nagln_neutral_mass(r1_str: str) -> float:
    """Calculate neutral monoisotopic mass of NAGln:
    N-acyl glutamines (1 chain): R1-CO-NH-CH(CCC(=O)N)-COOH
    Formula: C_{c1+5} H_{2c1 - 2db1 + 8} N2 O4
    """
    c1, db1 = parse_fa_chain(r1_str)
    total_c = c1 + 5
    total_h = 2 * c1 - 2 * db1 + 8
    total_n = 2
    total_o = 4
    return total_c * MASS_C + total_h * MASS_H + total_n * MASS_N + total_o * MASS_O


def calculate_nagln_ion_mz(r1_str: str, adduct: str = "-H") -> float:
    """Calculate theoretical m/z of a NAGln ion."""
    neutral = calculate_nagln_neutral_mass(r1_str)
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
