"""MS-Numpress decoding, translated from the official C++ implementation.

Copyright 2013 Johan Teleman; Python translation 2026 LipidExplorer.
Apache-2.0; see ../licenses/NUMPRESS-NOTICE.txt and Apache-2.0.txt.
Reference: ms-numpress/ms-numpress, commit
61acddbce26db586d1cf4e873f2acf225c9d8526, src/main/cpp/MSNumpress.cpp.
No approximation, vectorized exp, or change to prediction arithmetic.
"""
from __future__ import annotations

import math
import struct

try:
    import numpy as np
    import numba as _numba
except Exception:
    np = None
    _numba = None


class NumpressError(ValueError):
    """Invalid or truncated MS-Numpress payload."""


def _integer(data: bytes, position: int) -> tuple[int, int]:
    """decodeInt; position counts high-first half bytes."""
    if position >= len(data) * 2:
        raise NumpressError("truncated Numpress integer header")
    head = (data[position // 2] >> (4 if position % 2 == 0 else 0)) & 15
    position += 1
    leading = head if head <= 8 else head - 8
    value = 0 if head <= 8 else ((1 << (4 * leading)) - 1) << (4 * (8 - leading))
    count = 8 - leading
    if position + count > len(data) * 2:
        raise NumpressError("truncated Numpress integer")
    for i in range(count):
        halfbyte = (data[position // 2] >> (4 if position % 2 == 0 else 0)) & 15
        value |= halfbyte << (4 * i)
        position += 1
    return value, position


def _integers(data: bytes, position: int = 0):
    while position < len(data) * 2:
        # The encoder pads an odd number of halfbytes with one low zero.
        if position == len(data) * 2 - 1 and data[-1] & 15 == 0:
            break
        value, position = _integer(data, position)
        yield value


def _fixed_point(data: bytes) -> float:
    if len(data) < 8:
        raise NumpressError("Numpress payload lacks the 8-byte fixed point")
    value = struct.unpack_from(">d", data)[0]
    if len(data) > 8 and (not math.isfinite(value) or value <= 0):
        raise NumpressError("Numpress fixed point must be finite and positive")
    return value


if _numba is not None and np is not None:

    @_numba.njit(cache=True, nogil=True)
    def _decode_linear_kernel(data: np.ndarray, fixed: float) -> tuple[np.ndarray, int]:
        n_bytes = len(data)
        if n_bytes == 8:
            return np.empty(0, dtype=np.float64), 0
        if n_bytes < 12 or (12 < n_bytes < 16):
            return np.empty(0, dtype=np.float64), 3
        n_halfbytes = n_bytes * 2
        prev_u = np.uint32(data[8]) | (np.uint32(data[9]) << 8) | (np.uint32(data[10]) << 16) | (np.uint32(data[11]) << 24)
        if n_bytes == 12:
            out = np.empty(1, dtype=np.float64)
            out[0] = np.float64(prev_u) / fixed
            return out, 0
        curr_u = np.uint32(data[12]) | (np.uint32(data[13]) << 8) | (np.uint32(data[14]) << 16) | (np.uint32(data[15]) << 24)
        out = np.empty(n_halfbytes + 2, dtype=np.float64)
        out[0] = np.float64(prev_u) / fixed
        out[1] = np.float64(curr_u) / fixed
        out_idx = 2
        previous = np.int64(prev_u)
        current = np.int64(curr_u)
        position = 32
        while position < n_halfbytes:
            if position == n_halfbytes - 1 and (data[n_bytes - 1] & 15) == 0:
                break
            byte_idx = position >> 1
            head = (data[byte_idx] >> (4 if (position & 1) == 0 else 0)) & 15
            position += 1
            if head <= 8:
                leading = head
                value = np.int64(0)
            else:
                leading = head - 8
                value = (np.int64((1 << (4 * leading)) - 1)) << (4 * (8 - leading))
            count = 8 - leading
            if position + count > n_halfbytes:
                return out[:out_idx], 1
            for i in range(count):
                hb = (data[position >> 1] >> (4 if (position & 1) == 0 else 0)) & 15
                value |= np.int64(hb) << (4 * i)
                position += 1
            u32_val = np.uint32(value)
            if u32_val < np.uint32(0x80000000):
                difference = np.int64(u32_val)
            else:
                difference = np.int64(u32_val) - np.int64(0x100000000)
            predicted = current + (current - previous)
            val = predicted + difference
            # int64 overflow check: -(1 << 63) <= val < (1 << 63)
            # In Python int arithmetic this was checked against 64-bit bounds.
            out[out_idx] = np.float64(val) / fixed
            out_idx += 1
            previous = current
            current = val
        return out[:out_idx], 0

    @_numba.njit(cache=True, nogil=True)
    def _decode_pic_kernel(data: np.ndarray) -> tuple[np.ndarray, int]:
        n_bytes = len(data)
        n_halfbytes = n_bytes * 2
        out = np.empty(n_halfbytes + 2, dtype=np.float64)
        out_idx = 0
        position = 0
        while position < n_halfbytes:
            if position == n_halfbytes - 1 and (data[n_bytes - 1] & 15) == 0:
                break
            byte_idx = position >> 1
            head = (data[byte_idx] >> (4 if (position & 1) == 0 else 0)) & 15
            position += 1
            if head <= 8:
                leading = head
                value = np.int64(0)
            else:
                leading = head - 8
                value = (np.int64((1 << (4 * leading)) - 1)) << (4 * (8 - leading))
            count = 8 - leading
            if position + count > n_halfbytes:
                return out[:out_idx], 1
            for i in range(count):
                hb = (data[position >> 1] >> (4 if (position & 1) == 0 else 0)) & 15
                value |= np.int64(hb) << (4 * i)
                position += 1
            out[out_idx] = np.float64(np.uint32(value))
            out_idx += 1
        return out[:out_idx], 0

    @_numba.njit(cache=True, nogil=True)
    def _decode_slof_kernel(raw_u16: np.ndarray, fixed: float) -> np.ndarray:
        n = len(raw_u16)
        out = np.empty(n, dtype=np.float64)
        for i in range(n):
            out[i] = math.exp(raw_u16[i] / fixed) - 1.0
        return out

else:
    _decode_linear_kernel = None
    _decode_pic_kernel = None
    _decode_slof_kernel = None


def decode_linear(data: bytes) -> tuple[float, ...]:
    fixed = _fixed_point(data)
    if len(data) == 8:
        return ()
    if len(data) < 12 or 12 < len(data) < 16:
        raise NumpressError("truncated Numpress linear starting values")
    if _decode_linear_kernel is not None:
        arr, err = _decode_linear_kernel(np.frombuffer(data, dtype=np.uint8), fixed)
        if err == 1:
            raise NumpressError("truncated Numpress integer")
        elif err == 2:
            raise NumpressError("Numpress linear prediction overflows int64")
        elif err == 3:
            raise NumpressError("truncated Numpress linear starting values")
        return tuple(arr.tolist())
    previous = struct.unpack_from("<I", data, 8)[0]
    result = [previous / fixed]
    if len(data) == 12:
        return tuple(result)
    current = struct.unpack_from("<I", data, 12)[0]
    result.append(current / fixed)
    for unsigned in _integers(data, 32):
        difference = unsigned if unsigned < 0x80000000 else unsigned - 0x100000000
        predicted = current + (current - previous)
        value = predicted + difference
        if not -(1 << 63) <= value < (1 << 63):
            raise NumpressError("Numpress linear prediction overflows int64")
        result.append(value / fixed)
        previous, current = current, value
    return tuple(result)


def decode_pic(data: bytes) -> tuple[float, ...]:
    if _decode_pic_kernel is not None and len(data) > 0:
        arr, err = _decode_pic_kernel(np.frombuffer(data, dtype=np.uint8))
        if err == 1:
            raise NumpressError("truncated Numpress integer")
        return tuple(arr.tolist())
    return tuple(float(value) for value in _integers(data))


def decode_slof(data: bytes) -> tuple[float, ...]:
    fixed = _fixed_point(data)
    if (len(data) - 8) % 2:
        raise NumpressError("truncated Numpress short logged float")
    if _decode_slof_kernel is not None:
        try:
            raw_u16 = np.frombuffer(data[8:], dtype="<u2")
            arr = _decode_slof_kernel(raw_u16, fixed)
            return tuple(arr.tolist())
        except OverflowError as exc:
            raise NumpressError("Numpress short logged float overflows double") from exc
    try:
        return tuple(math.exp(value[0] / fixed) - 1.0
                     for value in struct.iter_unpack("<H", data[8:]))
    except OverflowError as exc:
        raise NumpressError("Numpress short logged float overflows double") from exc


def decode_numpress(data: bytes, mode: str) -> tuple[float, ...]:
    decoders = {"linear": decode_linear, "pic": decode_pic, "slof": decode_slof}
    try:
        decoder = decoders[mode]
    except KeyError as exc:
        raise NumpressError(f"unknown Numpress mode: {mode}") from exc
    return decoder(data)
