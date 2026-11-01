"""Exact compiled interval joins; candidate arithmetic stays in Python.

Only immutable native indexes with finite binary64 masses are eligible. The
kernel returns references to original half entries, never calculated masses.
Unsupported inputs and unavailable compilation use the complete Python query.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
from math import isfinite

import numpy as np

try:
    from numba import njit
except Exception:
    njit = None


def _left_bound(masses, refs, begin, end, value):
    while begin < end:
        middle = (begin + end) // 2
        if masses[refs[middle]] < value:
            begin = middle + 1
        else:
            end = middle
    return begin


def _right_bound(masses, refs, begin, end, value):
    while begin < end:
        middle = (begin + end) // 2
        if value < masses[refs[middle]]:
            end = middle
        else:
            begin = middle + 1
    return begin


def _join(left_mass, right_mass, left_composition, right_composition,
          left_known, right_known, bounds, bounds_known,
          left_blocks, left_offsets, block_refs, block_offsets, low, high):
    # Same outer bisections and subtraction order as the Python query.
    begin, end = 0, len(left_mass)
    value = low - right_mass[-1]
    while begin < end:
        middle = (begin + end) // 2
        if left_mass[middle] < value:
            begin = middle + 1
        else:
            end = middle
    first = begin
    begin, end = 0, len(left_mass)
    value = high - right_mass[0]
    while begin < end:
        middle = (begin + end) // 2
        if value < left_mass[middle]:
            end = middle
        else:
            begin = middle + 1
    last = begin
    pairs = np.empty((64, 2), dtype=np.int64)
    used = 0
    for left in range(first, last):
        low_right = low - left_mass[left]
        high_right = high - left_mass[left]
        for choice in range(left_offsets[left], left_offsets[left + 1]):
            block = left_blocks[choice]
            start, stop = block_offsets[block], block_offsets[block + 1]
            lo = _left_bound(right_mass, block_refs, start, stop, low_right)
            hi = _right_bound(right_mass, block_refs, start, stop, high_right)
            for position in range(lo, hi):
                right = block_refs[position]
                allowed = True
                for dimension in range(2):
                    if left_known[left, dimension] and right_known[right, dimension]:
                        total = (left_composition[left, dimension]
                                 + right_composition[right, dimension])
                        if bounds_known[dimension, 0] and total < bounds[dimension, 0]:
                            allowed = False
                            break
                        if bounds_known[dimension, 1] and total > bounds[dimension, 1]:
                            allowed = False
                            break
                if not allowed:
                    continue
                if used == len(pairs):
                    enlarged = np.empty((2 * len(pairs), 2), dtype=np.int64)
                    enlarged[:used] = pairs
                    pairs = enlarged
                pairs[used, 0] = left
                pairs[used, 1] = right
                used += 1
    return pairs[:used]


if njit is not None:
    _left_bound = njit(cache=True, inline="always", fastmath=False)(_left_bound)
    _right_bound = njit(cache=True, inline="always", fastmath=False)(_right_bound)
    _join = njit(cache=True, nogil=True, fastmath=False)(_join)


@dataclass(frozen=True)
class _PackedIndex:
    index: object
    mapping_items: tuple
    arrays: tuple
    nbytes: int


_CACHE: OrderedDict[int, _PackedIndex] = OrderedDict()
_CACHE_BYTES = 0
_CACHE_LIMIT_BYTES = 16 * 1024 * 1024
_CACHE_LIMIT_ITEMS = 4096
_COMPILATION_AVAILABLE = njit is not None


def _native_count(value):
    # Leave ample headroom for the sum of two entries; custom huge Python
    # integers must keep arbitrary-precision Python arithmetic.
    return value is None or (type(value) is int and -(1 << 50) < value < (1 << 50))


def _composition(entries):
    values = np.zeros((len(entries), 2), dtype=np.int64)
    known = np.zeros((len(entries), 2), dtype=np.bool_)
    for position, entry in enumerate(entries):
        for dimension, value in enumerate((entry.sum_c, entry.sum_u)):
            if not _native_count(value):
                return None
            if value is not None:
                values[position, dimension] = value
                known[position, dimension] = True
    return values, known


def _pack(index):
    from .candidate_mass_index import HalfEntry, MassBlock, RuleCandidateIndex

    if (type(index) is not RuleCandidateIndex
            or type(index.compatible_blocks) is not dict
            or type(index.left_entries) is not tuple
            or type(index.left_masses) is not tuple
            or type(index.right_all) is not MassBlock
            or type(index.right_all.entries) is not tuple
            or type(index.right_all.masses) is not tuple):
        return None
    left = index.left_entries
    right = index.right_all.entries
    if not left or not right or len(left) != len(index.left_masses):
        return None
    if len(right) != len(index.right_all.masses):
        return None
    # Conservative pre-allocation bound, including the largest possible CSR.
    if (len(left) + len(right)) * 128 > _CACHE_LIMIT_BYTES:
        return None
    for masses, entries in ((index.left_masses, left), (index.right_all.masses, right)):
        previous = float("-inf")
        for mass, entry in zip(masses, entries):
            if (type(entry) is not HalfEntry or type(mass) is not float
                    or type(entry.mass) is not float or not isfinite(mass)
                    or mass != entry.mass or mass < previous):
                return None
            previous = mass
    left_data, right_data = _composition(left), _composition(right)
    bound_values = ((index.min_sum_c, index.max_sum_c),
                    (index.min_sum_u, index.max_sum_u))
    if left_data is None or right_data is None or any(
            not _native_count(value) for row in bound_values for value in row):
        return None
    bounds = np.asarray([[0 if value is None else value for value in row]
                         for row in bound_values], dtype=np.int64)
    bounds_known = np.asarray([[value is not None for value in row]
                               for row in bound_values], dtype=np.bool_)
    right_position = {id(entry): position for position, entry in enumerate(right)}
    # Repeated references could have distinct array positions. The generic
    # path also supports unusual hand-built indexes, so decline those here.
    if len(right_position) != len(right):
        return None
    block_position = {}
    block_refs, block_offsets = [], [0]
    left_blocks, left_offsets = [], [0]
    mapping_items = tuple(index.compatible_blocks.items())
    if any(type(value) is not tuple for _, value in mapping_items):
        return None
    for entry in left:
        blocks = index.compatible_blocks.get((entry.sum_c, entry.sum_u), (index.right_all,))
        if len(blocks) > 4:
            blocks = (index.right_all,)
        for block in blocks:
            position = block_position.get(id(block))
            if position is None:
                if (type(block) is not MassBlock or type(block.masses) is not tuple
                        or type(block.entries) is not tuple
                        or len(block.masses) != len(block.entries)):
                    return None
                position = len(block_position)
                block_position[id(block)] = position
                previous = float("-inf")
                for mass, right_entry in zip(block.masses, block.entries):
                    right_index = right_position.get(id(right_entry))
                    if (right_index is None or type(mass) is not float
                            or mass != right_entry.mass or not isfinite(mass)
                            or mass < previous):
                        return None
                    block_refs.append(right_index)
                    previous = mass
                block_offsets.append(len(block_refs))
            left_blocks.append(position)
        left_offsets.append(len(left_blocks))
    arrays = (np.asarray(index.left_masses, dtype=np.float64),
              np.asarray(index.right_all.masses, dtype=np.float64),
              left_data[0], right_data[0], left_data[1], right_data[1],
              bounds, bounds_known,
              np.asarray(left_blocks, dtype=np.int64),
              np.asarray(left_offsets, dtype=np.int64),
              np.asarray(block_refs, dtype=np.int64),
              np.asarray(block_offsets, dtype=np.int64))
    nbytes = sum(array.nbytes for array in arrays)
    if nbytes > _CACHE_LIMIT_BYTES:
        return None
    return _PackedIndex(index, mapping_items, arrays, nbytes)


def _mapping_unchanged(packed):
    mapping = packed.index.compatible_blocks
    return (type(mapping) is dict and len(mapping) == len(packed.mapping_items)
            and all(mapping.get(key) is value for key, value in packed.mapping_items))


def exact_half_entry_pairs(index, low, high):
    """Return exact original entry references, or None to run the Python join."""
    global _CACHE_BYTES, _COMPILATION_AVAILABLE
    if (not _COMPILATION_AVAILABLE or type(low) is not float or type(high) is not float
            or not isfinite(low) or not isfinite(high) or len(index.left_entries) < 16):
        return None
    key = id(index)
    packed = _CACHE.get(key)
    if packed is not None and (packed.index is not index or not _mapping_unchanged(packed)):
        _CACHE_BYTES -= packed.nbytes
        del _CACHE[key]
        packed = None
    if packed is None:
        packed = _pack(index)
        if packed is None:
            return None
        while _CACHE and (_CACHE_BYTES + packed.nbytes > _CACHE_LIMIT_BYTES
                          or len(_CACHE) >= _CACHE_LIMIT_ITEMS):
            _, evicted = _CACHE.popitem(last=False)
            _CACHE_BYTES -= evicted.nbytes
        _CACHE[key] = packed
        _CACHE_BYTES += packed.nbytes
    else:
        _CACHE.move_to_end(key)
    try:
        return _join(*packed.arrays, low, high)
    except Exception:
        # No partial results: a compiler/runtime failure reruns the whole
        # original query and disables further compiled attempts in this worker.
        _COMPILATION_AVAILABLE = False
        return None
