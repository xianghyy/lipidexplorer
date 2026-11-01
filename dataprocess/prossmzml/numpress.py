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


def decode_linear(data: bytes) -> tuple[float, ...]:
    fixed = _fixed_point(data)
    if len(data) == 8:
        return ()
    if len(data) < 12 or 12 < len(data) < 16:
        raise NumpressError("truncated Numpress linear starting values")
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
    return tuple(float(value) for value in _integers(data))


def decode_slof(data: bytes) -> tuple[float, ...]:
    fixed = _fixed_point(data)
    if (len(data) - 8) % 2:
        raise NumpressError("truncated Numpress short logged float")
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
