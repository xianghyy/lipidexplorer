"""Exact integer graph counting for the parser's aliphatic subset.

Unsupported syntax returns None and stays on the original Python parser.
No mass, scoring or candidate-selection arithmetic is performed here.
"""
import re

_SUPPORTED = re.compile(r'(?:[CNOPSFIK0-9()=.#\-+@/\\ \t\r\n\v\f]|%[0-9]{2})+\Z')
_ELEMENTS = ('C', 'N', 'O', 'P', 'S', 'F', 'I', 'K')
_KERNEL = None
_UNAVAILABLE = False


def _count_graph(text, valences):
    # Imports are resolved by the njit wrapper below, not by the kernel.
    size = len(text)
    elements = np.empty(size, dtype=np.int64)
    bonds = np.zeros(size, dtype=np.int64)
    branches = np.empty(size, dtype=np.int64)
    counts = np.zeros(8, dtype=np.int64)
    order = np.empty(8, dtype=np.int64)
    order_size = 0
    atom_count = 0
    branch_size = 0
    ring_atoms = np.full(110, -1, dtype=np.int64)
    ring_bonds = np.empty(110, dtype=np.int64)
    open_rings = 0
    current = -1
    pending = 1

    position = 0
    while position < size:
        char = text[position]
        position += 1
        element = -1
        if char == 'C':
            element = 0
        elif char == 'N':
            element = 1
        elif char == 'O':
            element = 2
        elif char == 'P':
            element = 3
        elif char == 'S':
            element = 4
        elif char == 'F':
            element = 5
        elif char == 'I':
            element = 6
        elif char == 'K':
            element = 7
        elif char == '-':
            pending = 1
        elif char == '=':
            pending = 2
        elif char == '#':
            pending = 3
        elif char == '.':
            current = -1
            pending = 1
        elif char == '(':
            if current < 0:
                return -1, counts, order, 0, 0
            branches[branch_size] = current
            branch_size += 1
        elif char == ')':
            if branch_size == 0:
                return -1, counts, order, 0, 0
            branch_size -= 1
            current = branches[branch_size]
            pending = 1
        elif char == '%' or ('0' <= char <= '9'):
            if current < 0:
                return -1, counts, order, 0, 0
            if char == '%':
                # %01 and 1 are distinct ring labels in the original parser.
                ring = 10 + (ord(text[position]) - 48) * 10 + ord(text[position + 1]) - 48
                position += 2
            else:
                ring = ord(char) - 48
            previous = ring_atoms[ring]
            if previous >= 0:
                bond = pending if pending != 1 else ring_bonds[ring]
                bonds[current] += bond
                bonds[previous] += bond
                ring_atoms[ring] = -1
                open_rings -= 1
            else:
                ring_atoms[ring] = current
                ring_bonds[ring] = pending
                open_rings += 1
            pending = 1
        # Whitespace, stereo punctuation and unbracketed '+' are ignored by
        # the established parser. The whitelist excludes every other token.
        if element >= 0:
            elements[atom_count] = element
            if counts[element] == 0:
                order[order_size] = element
                order_size += 1
            counts[element] += 1
            if current >= 0:
                bonds[current] += pending
                bonds[atom_count] += pending
            current = atom_count
            atom_count += 1
            pending = 1

    if open_rings:
        return -1, counts, order, 0, 0
    hydrogen = 0
    for index in range(atom_count):
        slots = valences[elements[index]] - bonds[index]
        if slots > 0:
            hydrogen += slots
    # Like the original parser, tolerate unmatched opening branches.
    return 0, counts, order, order_size, hydrogen


def fast_atom_items(text, valences=None):
    global _KERNEL, _UNAVAILABLE, np
    if _UNAVAILABLE or not _SUPPORTED.fullmatch(text):
        return None
    if valences is None:
        from .smiles_formula import _VALENCE
        valences = _VALENCE
    values = tuple(valences.get(element) for element in _ELEMENTS)
    if any(value is not None and type(value) is not int for value in values):
        return None
    values = tuple(value if value is not None else 0 for value in values)
    if _KERNEL is None:
        try:
            import numpy as np
            from numba import njit
            _KERNEL = njit(cache=True)(_count_graph)
        except ImportError:
            _UNAVAILABLE = True
            return None
    try:
        status, counts, order, size, hydrogen = _KERNEL(text, values)
    except Exception:
        # Optional acceleration must never prevent the established evaluator
        # from running when compilation/cache loading is unavailable.
        _UNAVAILABLE = True
        return None
    if status:
        return None
    items = [(_ELEMENTS[int(order[index])], int(counts[order[index]]))
             for index in range(size)]
    if hydrogen:
        items.append(('H', int(hydrogen)))
    return tuple(items)
