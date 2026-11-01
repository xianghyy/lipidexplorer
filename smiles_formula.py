from __future__ import annotations

"""Lightweight SMILES -> approximate formula counter.

This project primarily needs a *practical* precursor m/z estimate for gating.
`library.xml` stores many structures as SMILES and uses regex-like replacements.
A full cheminformatics parser (RDKit) would be ideal but is heavy.

This module implements a conservative subset:
- Counts elements from SMILES.
- Supports parentheses branches, ring closure digits, '='/'#' bond symbols.
- Supports bracket atoms like [NH4+], [O-], [Na+].

Hydrogen handling:
- We compute an *approximate implicit H* based on typical valences and
  observed bond orders in the SMILES graph.
- It is not guaranteed correct for aromatic, unusual valences, or resonance.

It is good enough to avoid wild precursor mismatches and enables iterative
improvements without external dependencies.
"""

from dataclasses import dataclass
from functools import lru_cache

from .formula import Formula
from .aliphatic_formula import fast_atom_items


# Common valences (typical organic SMILES). Extend when needed.
_VALENCE = {
    "H": 1,
    "C": 4,
    "N": 3,
    "O": 2,
    "P": 5,
    # Neutral organic sulfur is most commonly divalent (e.g. thioethers).
    # Higher-valence forms already express their =O bonds explicitly; using 6
    # here incorrectly added four implicit hydrogens to a plain ``SCC`` site.
    "S": 2,
    "F": 1,
    "Cl": 1,
    "Br": 1,
    "I": 1,
    "Na": 1,
    "K": 1,
    "Li": 1,
}


@dataclass
class SmilesFormula:
    atoms: dict[str, int]

    def merge(self, other: "SmilesFormula") -> "SmilesFormula":
        out = dict(self.atoms)
        for k, v in other.atoms.items():
            out[k] = out.get(k, 0) + int(v)
        return SmilesFormula(out)

    def to_formula(self) -> Formula:
        return Formula(atoms={k: int(v) for k, v in self.atoms.items() if int(v) != 0})


class SmilesParseError(ValueError):
    pass


def _read_element(s: str, i: int) -> tuple[str, int, bool]:
    """Read element symbol starting at position i.

    Returns (element_symbol, new_position, is_aromatic).
    Aromatic atoms (c, n, o, s, p) are flagged so that implicit-H
    calculation treats them as valence-saturated (no implicit H added).
    """
    # Two-letter elements must be checked explicitly before single-letter fallback.
    # This avoids reading 'Cc' as a two-letter element when C is followed by 
    # aromatic 'c' (a ring atom, not an element suffix).
    _TWO_LETTER = {"Cl", "Br", "Na", "Ca", "Co", "Cu", "Fe", "Mg", "Mn",
                   "Ni", "Zn", "Si", "Se", "As", "Li", "Al", "Ba", "Bi", "Pb", "Sn"}
    candidate = s[i : i + 2] if i + 1 < len(s) else ""
    if candidate in _TWO_LETTER:
        return candidate, i + 2, False

    ch = s[i]
    if not ch.isalpha():
        raise SmilesParseError(f"expected element at {i}: {s!r}")

    # Aromatic lower-case: treat as upper-case element (c,n,o,s,p)
    # Mark as aromatic so implicit-H is skipped for them.
    if ch in "cnosp":
        return ch.upper(), i + 1, True

    # Single-letter upper-case element
    if ch.isupper():
        return ch, i + 1, False

    raise SmilesParseError(f"unexpected element start at {i}: {s!r}")


def _read_int(s: str, i: int) -> tuple[int, int]:
    j = i
    while j < len(s) and s[j].isdigit():
        j += 1
    if j == i:
        return 0, i
    return int(s[i:j]), j


def _parse_bracket_atom(token: str) -> tuple[dict[str, int], int, int, bool]:
    """Parse inside [ ... ] .

    Very small subset:
    - element symbol, optional H count (H or H4)
    - parse charge part like +, -, +2, -3

    Returns (atom_counts, explicit_H, charge, is_aromatic)
    The charge is used by the caller to adjust effective valence so that
    charged atoms (e.g. [O-], [N+]) get the correct implicit-H count.
    The is_aromatic flag is used for [nH]-style bracket atoms where the
    element is aromatic (lowercase) and should not get extra implicit H.
    For example, [O-] has one fewer bond than neutral O, so its effective
    valence for implicit-H purposes is valence - 1 = 1.
    """

    t = token.strip()
    if not t:
        raise SmilesParseError("empty bracket atom")

    # Find where charge part starts: first '+' or '-' that is not element start
    cut = len(t)
    charge_str = ""
    for k, ch in enumerate(t):
        if ch in "+-" and k > 0:
            cut = k
            charge_str = t[k:]
            break
    core = t[:cut]

    # Parse charge: +, -, +2, -3, ++, -- etc.
    charge = 0
    if charge_str:
        # Count net charge directly from the charge string:
        # "+" → +1, "-" → -1, "+2" → +2, "-3" → -3, "++" → +2, "--" → -2
        digits = "".join(c for c in charge_str if c.isdigit())
        if digits:
            mag = int(digits)
            charge = mag if charge_str[0] == "+" else -mag
        else:
            # Count signs directly
            charge = charge_str.count("+") - charge_str.count("-")

    i = 0
    # Optional leading isotope number (e.g. 2 in [2H], 13 in [13C])
    isotope_num = 0
    if core and core[0].isdigit():
        isotope_num, i = _read_int(core, 0)

    el, i, br_aro = _read_element(core, i)
    if isotope_num == 2 and el == "H":
        el = "D"
    atoms: dict[str, int] = {el: 1}

    explicit_h = 0
    # Parse remaining like H, H4, D, D4
    while i < len(core):
        if core[i] == "H":
            i += 1
            n, i2 = _read_int(core, i)
            i = i2
            explicit_h += (n if n else 1)
        elif core[i] == "D":
            i += 1
            n, i2 = _read_int(core, i)
            i = i2
            atoms["D"] = atoms.get("D", 0) + (n if n else 1)
        else:
            i += 1

    if explicit_h:
        atoms["H"] = atoms.get("H", 0) + explicit_h

    return atoms, explicit_h, charge, br_aro


def smiles_to_formula(smiles: str) -> SmilesFormula:
    """Reuse parsed structures while returning independent mutable formulas."""
    return SmilesFormula(dict(_smiles_atom_items((smiles or '').strip())))


@lru_cache(maxsize=32768)
def _smiles_atom_items(smiles: str) -> tuple[tuple[str, int], ...]:
    # Preserve atom insertion order so exact-mass summation remains unchanged.
    # Only immutable tuples enter the cache; callers may freely edit atoms.
    accelerated = fast_atom_items(smiles, _VALENCE)
    if accelerated is not None:
        return accelerated
    return tuple(_parse_smiles_to_formula(smiles).atoms.items())


def _parse_smiles_to_formula(smiles: str) -> SmilesFormula:
    """Convert SMILES into an approximate molecular formula.

    This builds a minimal bond graph to estimate implicit H counts:
    implicit_H(atom) = max(0, effective_valence - sum(bond_order))

    Effective valence adjusts for ionic charge:
    - [O-] has effective_valence = 2 - 1 = 1  (one fewer bond needed)
    - [N+] has effective_valence = 3 + 1 = 4  (one more bond needed, no implicit H)

    Limitations: aromatic atoms may be slightly off. Still useful for gating.
    """

    s = (smiles or "").strip()
    if not s:
        return SmilesFormula({})

    # We'll store atoms list, bond order sum per atom, and charge per atom.
    atom_elems: list[str] = []
    bond_sum: list[int] = []
    atom_charges: list[int] = []  # ionic charge per graph node (+1, -1, 0 ...)
    atom_aromatic: list[bool] = []  # True for aromatic atoms (c,n,o,s,p) — skip implicit H
    atom_explicit_h: list[int] = []  # explicit H in bracket (e.g. 4 for [NH4+]) — pre-counted, skip in implicit H

    # Explicit atoms from bracket groups (e.g. [NH4+]) that are not represented as
    # graph nodes (H, isotopes). We accumulate them separately.
    explicit_atoms: dict[str, int] = {}

    branch_stack: list[int] = []
    ring_open: dict[str, tuple[int, int]] = {}  # ring_id -> (atom_idx, bond_order)

    cur_atom: int | None = None
    pending_bond = 1

    def add_atom(el: str, charge: int = 0, aromatic: bool = False, explicit_h: int = 0) -> int:
        atom_elems.append(el)
        bond_sum.append(0)
        atom_charges.append(charge)
        atom_aromatic.append(aromatic)
        atom_explicit_h.append(explicit_h)
        return len(atom_elems) - 1

    i = 0
    while i < len(s):
        ch = s[i]

        if ch.isspace():
            i += 1
            continue

        if ch in "-=#":
            pending_bond = {"-": 1, "=": 2, "#": 3}[ch]
            i += 1
            continue

        if ch == ".":
            # disconnected component
            cur_atom = None
            pending_bond = 1
            i += 1
            continue

        if ch == "(":
            if cur_atom is None:
                raise SmilesParseError("branch with no current atom")
            branch_stack.append(cur_atom)
            i += 1
            continue

        if ch == ")":
            if not branch_stack:
                raise SmilesParseError("unmatched ')' ")
            cur_atom = branch_stack.pop()
            pending_bond = 1
            i += 1
            continue

        # Ring closure digits (support multi-digit like %10)
        if ch == "%":
            if i + 2 >= len(s) or not s[i + 1 : i + 3].isdigit():
                raise SmilesParseError("invalid % ring closure")
            ring_id = s[i + 1 : i + 3]
            if cur_atom is None:
                raise SmilesParseError("ring id with no current atom")
            if ring_id in ring_open:
                a2, bond2 = ring_open.pop(ring_id)
                order = pending_bond if pending_bond != 1 else bond2
                bond_sum[cur_atom] += order
                bond_sum[a2] += order
            else:
                ring_open[ring_id] = (cur_atom, pending_bond)
            pending_bond = 1
            i += 3
            continue

        if ch.isdigit():
            if cur_atom is None:
                raise SmilesParseError("ring digit with no current atom")
            ring_id = ch
            if ring_id in ring_open:
                a2, bond2 = ring_open.pop(ring_id)
                order = pending_bond if pending_bond != 1 else bond2
                bond_sum[cur_atom] += order
                bond_sum[a2] += order
            else:
                ring_open[ring_id] = (cur_atom, pending_bond)
            pending_bond = 1
            i += 1
            continue

        if ch == "[":
            j = s.find("]", i + 1)
            if j == -1:
                raise SmilesParseError("unclosed bracket atom")
            inside = s[i + 1 : j]
            atom_map, br_exph, br_charge, br_aro = _parse_bracket_atom(inside)
            # Choose the first non-H element as the node element.
            non_h = [k for k in atom_map.keys() if k != "H"]
            if not non_h:
                # Pure hydrogen atom like [H] — treat as explicit H only.
                # Add a phantom graph node so the neighbour atom's bond_sum is
                # correctly decremented even when [H] appears at the start of
                # the SMILES string (cur_atom is None).
                n_h = atom_map.get("H", 1)
                explicit_atoms["H"] = explicit_atoms.get("H", 0) + n_h
                if cur_atom is not None:
                    # [H] is bonded to cur_atom; consume one bond on cur_atom.
                    bond_sum[cur_atom] += pending_bond
                else:
                    # [H] starts the chain: add a phantom H node so the *next*
                    # atom can be connected and its bond_sum incremented.
                    phantom_idx = add_atom("H")   # phantom — element H, valence 1
                    cur_atom = phantom_idx
                pending_bond = 1
                i = j + 1
                continue
            el = non_h[0]
            idx = add_atom(el, charge=br_charge, aromatic=br_aro, explicit_h=br_exph)
            # connect
            if cur_atom is not None:
                bond_sum[cur_atom] += pending_bond
                bond_sum[idx] += pending_bond
            cur_atom = idx
            pending_bond = 1

            # Account explicit atoms inside bracket (e.g. H in [NH4+]).
            for k, v in atom_map.items():
                if k == el:
                    continue
                explicit_atoms[k] = explicit_atoms.get(k, 0) + int(v)
            i = j + 1
            continue

        # Normal element
        if ch.isalpha():
            el, i2, is_aro = _read_element(s, i)
            idx = add_atom(el, aromatic=is_aro)
            if cur_atom is not None:
                bond_sum[cur_atom] += pending_bond
                bond_sum[idx] += pending_bond
            cur_atom = idx
            pending_bond = 1
            i = i2
            continue

        # ignore stereochemistry and other punctuation
        if ch in "@\\/":
            i += 1
            continue

        # Ignore charge signs outside bracket
        if ch in "+-":
            i += 1
            continue

        raise SmilesParseError(f"unsupported SMILES char {ch!r} in {s!r}")

    if ring_open:
        # tolerate incomplete rings (seen rarely); treat as parse error for now.
        raise SmilesParseError(f"unclosed rings: {sorted(ring_open.keys())}")

    atoms: dict[str, int] = {}
    for el in atom_elems:
        if el == "H":
            # Phantom H nodes added for [H]-started chains are already counted
            # in explicit_atoms; don't double-count them here.
            continue
        atoms[el] = atoms.get(el, 0) + 1

    # Add explicit atoms from bracket groups (e.g. [NH4+])
    for k, v in explicit_atoms.items():
        atoms[k] = atoms.get(k, 0) + int(v)

    # Implicit H estimate.
    # Effective valence = standard valence + charge:
    #   [O-]: valence=2, charge=-1 -> effective=1  (one fewer bond slot -> no implicit H)
    #   [N+]: valence=3, charge=+1 -> effective=4  (one more bond slot used)
    # Aromatic atoms (c,n,o,s,p) are valence-saturated by the ring system;
    # skip implicit-H for them entirely to avoid double-counting.
    # Bracket atoms with explicit H (e.g. [NH4+], [nH]): their explicit H is
    # already counted in explicit_atoms; subtract from valence before computing
    # additional implicit H (usually 0 for such atoms since valence is saturated).
    h = 0
    for el, bsum, chrg, aro, exph in zip(atom_elems, bond_sum, atom_charges, atom_aromatic, atom_explicit_h):
        if el == "H":
            # Phantom H nodes (from chain-starting [H]) — skip implicit H;
            # they are already in explicit_atoms.
            continue
        if aro:
            # Aromatic atom: implicit H is handled by the ring electron system.
            # We add exactly 1 H per aromatic C with only 2 ring bonds (e.g. benzene CH).
            # For other aromatic heteroatoms (n,o,s) we skip implicit H.
            # [nH]-style bracket aromatic atoms have explicit H (exph>0); those are
            # already counted, so skip.
            if el == "C" and int(bsum) == 2 and exph == 0:
                h += 1  # benzene-like aromatic C: 2 ring bonds + 1 H
            # else: substituted aromatic C or heteroaromatic: no implicit H
            continue
        val = _VALENCE.get(el)
        if val is None:
            # Unknown element: skip implicit H.
            continue
        effective_val = val + chrg  # +1 charge → +1 valence; -1 charge → -1 valence
        # Explicit H from bracket (e.g. 4 for N in [NH4+]) occupies valence slots.
        # Any remaining slots after bonds are the implicit H (usually 0 when saturated).
        h += max(0, effective_val - int(bsum) - exph)
    if h:
        atoms["H"] = atoms.get("H", 0) + int(h)

    return SmilesFormula(atoms)
