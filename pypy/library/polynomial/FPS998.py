# Library: https://github.com/tyuyu-62/cp-library
"""Combined polynomial and formal power series operations over 998244353.

This module combines polynomial arithmetic, multipoint evaluation,
formal power series operations, linear recurrences, factorization,
and root finding. NTT-based
operations require their transform length to be at most 2^23.
"""


from array import array
import random
from typing import Sequence, overload

MOD = 998244353
_IMAG = 911660635
_IIMAG = 86583718
_INV2 = 499122177
_RATE2 = (
    0, 911660635, 509520358, 369330050, 332049552, 983190778,
    123842337, 238493703, 975955924, 603855026, 856644456,
    131300601, 842657263, 730768835, 942482514, 806263778,
    151565301, 510815449, 503497456, 743006876, 741047443,
    56250497, 867605899, 0,
)
_IRATE2 = (
    0, 86583718, 372528824, 373294451, 645684063, 112220581,
    692852209, 155456985, 797128860, 90816748, 860285882,
    927414960, 354738543, 109331171, 293255632, 535113200,
    308540755, 121186627, 608385704, 438932459, 359477183,
    824071951, 103369235, 0,
)
_RATE3 = (
    0, 372528824, 337190230, 454590761, 816400692, 578227951,
    180142363, 83780245, 6597683, 70046822, 623238099,
    183021267, 402682409, 631680428, 344509872, 689220186,
    365017329, 774342554, 729444058, 102986190, 128751033,
    395565204, 0,
)
_IRATE3 = (
    0, 509520358, 929031873, 170256584, 839780419, 282974284,
    395914482, 444904435, 72135471, 638914820, 66769500,
    771127074, 985925487, 262319669, 262341272, 625870173,
    768022760, 859816005, 914661783, 430819711, 272774365,
    530924681, 0,
)
_RATE4 = (
    0, 929031873, 87557064, 598423874, 616982011, 201593568,
    232511089, 753620195, 456920719, 839775312, 121789031, 478859567,
    973577082, 235091259, 218629620, 137583412, 285594834, 801846683,
    675450866, 932092967, 424208178, 0,
)
_IRATE4 = (
    0, 337190230, 452798380, 320678134, 895916570, 983211893,
    817235580, 407057022, 506517522, 435664044, 370847318, 910834781,
    237271015, 763328711, 842971555, 379840935, 383893893, 737422053,
    724467863, 255520286, 56688345, 0,
)
_PRODUCT_RATE = (
    0, 998244352, 86583718, 488723995, 628914303, 666194801,
    15053575, 874402016, 759750650, 22288429, 394389327,
    141599897, 866943752, 155587090, 267475518, 55761839,
    191980575, 846679052, 487428904, 494746897, 255237477,
    257196910, 0,
)


def _pow998(x: int, y: int) -> int:
    result = 1
    while y:
        if y & 1:
            result = result * x % 998244353
        x = x * x % 998244353
        y >>= 1
    return result


def _inv998(x: int) -> int:
    x2 = x * x % 998244353
    x3 = x2 * x % 998244353
    x6 = x3 * x3 % 998244353
    x7 = x6 * x % 998244353
    x14 = x7 * x7 % 998244353
    x15 = x14 * x % 998244353
    y = x14 * x14 % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    x118 = y * x6 % 998244353
    y = x15 * x15 % 998244353
    y = y * y % 998244353
    x120 = y * y % 998244353
    x127 = x120 * x7 % 998244353
    y = x120 * x120 % 998244353
    x255 = y * x15 % 998244353
    y = x255 * x255 % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    x65535 = y * x255 % 998244353
    y = x118 * x118 % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    x15231 = y * x127 % 998244353
    y = x15231 * x15231 % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    y = y * y % 998244353
    return y * x65535 % 998244353


def _butterfly_blocks(a, zero_half):
    n = len(a)
    h = (n - 1).bit_length()
    length = (h - 2) % 3 if h >= 2 else h
    if length == 1:
        half = n >> 1
        if zero_half > 0 and n > 2:
            for i in range(half):
                a[i + half] = a[i]
        elif zero_half < 0:
            for i in range(half):
                value = a[i + half]
                a[i] = value % MOD
                a[i + half] = -value % MOD
        else:
            for i in range(half):
                left = a[i]
                right = a[i + half]
                a[i] = (left + right) % MOD
                a[i + half] = (left - right) % MOD
    elif length == 2:
        p = n >> 2
        if zero_half > 0:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                imag = a1 * _IMAG
                a[i] = (a0 + a1) % MOD
                a[i + p] = (a0 - a1) % MOD
                a[i + 2 * p] = (a0 + imag) % MOD
                a[i + 3 * p] = (a0 - imag) % MOD
        elif zero_half < 0:
            for i in range(p):
                a2 = a[i + 2 * p]
                a3 = a[i + 3 * p]
                imag = a3 * _IMAG
                a[i] = (a2 + a3) % MOD
                a[i + p] = (a2 - a3) % MOD
                a[i + 2 * p] = (-a2 - imag) % MOD
                a[i + 3 * p] = (-a2 + imag) % MOD
        else:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                a2 = a[i + 2 * p]
                a3 = a[i + 3 * p]
                imag = (a1 - a3) * _IMAG
                a[i] = (a0 + a2 + a1 + a3) % MOD
                a[i + p] = (a0 + a2 - a1 - a3) % MOD
                a[i + 2 * p] = (a0 - a2 + imag) % MOD
                a[i + 3 * p] = (a0 - a2 - imag) % MOD
    while length + 2 < h:
        p = 1 << (h - length - 3)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % MOD
            rot3 = rot2 * rot1 % MOD
            rot4 = rot2 * rot2 % MOD
            rot5 = rot4 * rot1 % MOD
            rot6 = rot3 * rot3 % MOD
            rot7 = rot6 * rot1 % MOD
            offset1 = offset + p
            offset2 = offset + p * 2
            offset3 = offset + p * 3
            offset4 = offset + p * 4
            offset5 = offset + p * 5
            offset6 = offset + p * 6
            offset7 = offset + p * 7
            i = 0
            while i < p:
                a0 = a[offset + i]
                a1 = a[offset1 + i] * rot1
                a2 = a[offset2 + i] * rot2
                a3 = a[offset3 + i] * rot3
                a4 = a[offset4 + i] * rot4
                a5 = a[offset5 + i] * rot5
                a6 = a[offset6 + i] * rot6
                a7 = a[offset7 + i] * rot7
                s0 = a0 + a4
                s1 = a1 + a5
                s2 = a2 + a6
                s3 = a3 + a7
                d0 = a0 - a4
                d1 = ((a1 - a5) % MOD) * 372528824
                d2 = ((a2 - a6) % MOD) * _IMAG
                d3 = ((a3 - a7) % MOD) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % MOD) * _IMAG
                a[offset + i] = (even + odd) % MOD
                a[offset1 + i] = (even - odd) % MOD
                a[offset2 + i] = (diff + imag) % MOD
                a[offset3 + i] = (diff - imag) % MOD
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % MOD) * _IMAG
                a[offset4 + i] = (even + odd) % MOD
                a[offset5 + i] = (even - odd) % MOD
                a[offset6 + i] = (diff + imag) % MOD
                a[offset7 + i] = (diff - imag) % MOD
                i += 1
                a0 = a[offset + i]
                a1 = a[offset1 + i] * rot1
                a2 = a[offset2 + i] * rot2
                a3 = a[offset3 + i] * rot3
                a4 = a[offset4 + i] * rot4
                a5 = a[offset5 + i] * rot5
                a6 = a[offset6 + i] * rot6
                a7 = a[offset7 + i] * rot7
                s0 = a0 + a4
                s1 = a1 + a5
                s2 = a2 + a6
                s3 = a3 + a7
                d0 = a0 - a4
                d1 = ((a1 - a5) % MOD) * 372528824
                d2 = ((a2 - a6) % MOD) * _IMAG
                d3 = ((a3 - a7) % MOD) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % MOD) * _IMAG
                a[offset + i] = (even + odd) % MOD
                a[offset1 + i] = (even - odd) % MOD
                a[offset2 + i] = (diff + imag) % MOD
                a[offset3 + i] = (diff - imag) % MOD
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % MOD) * _IMAG
                a[offset4 + i] = (even + odd) % MOD
                a[offset5 + i] = (even - odd) % MOD
                a[offset6 + i] = (diff + imag) % MOD
                a[offset7 + i] = (diff - imag) % MOD
                i += 1
            rot1 = rot1 * _RATE4[(~block & -~block).bit_length()] % MOD
        length += 3


def _butterfly(a: list[int], zero_half: int = 0) -> None:
    """Transform in place. zero_half is 1 for a zero upper half, -1 for a zero lower half."""
    _butterfly_blocks(a, zero_half)
    n = len(a)
    rot = 1
    for block in range(n >> 2):
        i = block << 2
        rot2 = rot * rot % MOD
        rot3 = rot2 * rot % MOD
        a0 = a[i]
        a1 = a[i + 1] * rot
        a2 = a[i + 2] * rot2
        a3 = a[i + 3] * rot3
        imag = (a1 - a3) % MOD * _IMAG
        a[i] = (a0 + a2 + (a1 + a3)) % MOD
        a[i + 1] = (a0 + a2 - (a1 + a3)) % MOD
        a[i + 2] = (a0 - a2 + imag) % MOD
        a[i + 3] = (a0 - a2 - imag) % MOD
        rot = rot * _RATE3[(~block & -~block).bit_length()] % MOD


def _butterfly_inv(a: list[int]) -> None:
    n = len(a)
    irot = 1
    for block in range(n >> 2):
        i = block << 2
        irot2 = irot * irot % MOD
        irot3 = irot2 * irot % MOD
        a0 = a[i]
        a1 = a[i + 1]
        a2 = a[i + 2]
        a3 = a[i + 3]
        imag = (a2 - a3) * _IIMAG % MOD
        a[i] = (a0 + a1 + (a2 + a3)) % MOD
        a[i + 1] = (a0 - a1 + imag) * irot % MOD
        a[i + 2] = (a0 + a1 - (a2 + a3)) * irot2 % MOD
        a[i + 3] = (a0 - a1 - imag) * irot3 % MOD
        irot = irot * _IRATE3[(~block & -~block).bit_length()] % MOD
    _butterfly_blocks_inv(a)


def _butterfly_blocks_inv(a):
    n = len(a)
    h = (n - 1).bit_length()
    length = h - 2 if h >= 2 else h
    if length > 2:
        rot1 = 1
        for block, offset in enumerate(range(0, n, 32)):
            rot2 = rot1 * rot1 % MOD
            rot3 = rot2 * rot1 % MOD
            rot4 = rot2 * rot2 % MOD
            rot5 = rot4 * rot1 % MOD
            rot6 = rot3 * rot3 % MOD
            rot7 = rot6 * rot1 % MOD
            for i in range(4):
                a0 = a[offset + i]
                a1 = a[offset + i + 4]
                a2 = a[offset + i + 8]
                a3 = a[offset + i + 12]
                a4 = a[offset + i + 16]
                a5 = a[offset + i + 20]
                a6 = a[offset + i + 24]
                a7 = a[offset + i + 28]
                even = a0 + a1
                odd = a2 + a3
                diff = a0 - a1
                imag = (a2 - a3) * _IIMAG % MOD
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % MOD
                d0 = even + odd
                d1 = ((diff + imag) * 509520358) % MOD
                d2 = ((even - odd) * 86583718) % MOD
                d3 = ((diff - imag) * 625715529) % MOD
                a[offset + i] = (s0 + d0) % MOD
                a[offset + i + 16] = (s0 - d0) * rot4 % MOD
                a[offset + i + 4] = (s1 + d1) * rot1 % MOD
                a[offset + i + 20] = (s1 - d1) * rot5 % MOD
                a[offset + i + 8] = (s2 + d2) * rot2 % MOD
                a[offset + i + 24] = (s2 - d2) * rot6 % MOD
                a[offset + i + 12] = (s3 + d3) * rot3 % MOD
                a[offset + i + 28] = (s3 - d3) * rot7 % MOD
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % MOD
        length -= 3
    while length > 2:
        p = 1 << (h - length)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % MOD
            rot3 = rot2 * rot1 % MOD
            rot4 = rot2 * rot2 % MOD
            rot5 = rot4 * rot1 % MOD
            rot6 = rot3 * rot3 % MOD
            rot7 = rot6 * rot1 % MOD
            w1 = rot1 * 509520358 % MOD
            w5 = rot5 * 509520358 % MOD
            w2 = rot2 * 86583718 % MOD
            w6 = rot6 * 86583718 % MOD
            w3 = rot3 * 625715529 % MOD
            w7 = rot7 * 625715529 % MOD
            offset1 = offset + p
            offset2 = offset + p * 2
            offset3 = offset + p * 3
            offset4 = offset + p * 4
            offset5 = offset + p * 5
            offset6 = offset + p * 6
            offset7 = offset + p * 7
            i = 0
            while i < p:
                a0 = a[offset + i]
                a1 = a[offset1 + i]
                a2 = a[offset2 + i]
                a3 = a[offset3 + i]
                a4 = a[offset4 + i]
                a5 = a[offset5 + i]
                a6 = a[offset6 + i]
                a7 = a[offset7 + i]
                even = a0 + a1
                odd = a2 + a3
                diff = a0 - a1
                imag = (a2 - a3) * _IIMAG % MOD
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % MOD
                d0 = even + odd
                d1 = diff + imag
                d2 = even - odd
                d3 = diff - imag
                a[offset + i] = (s0 + d0) % MOD
                a[offset4 + i] = (s0 - d0) * rot4 % MOD
                a[offset1 + i] = (s1 * rot1 + d1 * w1) % MOD
                a[offset5 + i] = (s1 * rot5 - d1 * w5) % MOD
                a[offset2 + i] = (s2 * rot2 + d2 * w2) % MOD
                a[offset6 + i] = (s2 * rot6 - d2 * w6) % MOD
                a[offset3 + i] = (s3 * rot3 + d3 * w3) % MOD
                a[offset7 + i] = (s3 * rot7 - d3 * w7) % MOD
                i += 1
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % MOD
        length -= 3
    if length == 1:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % MOD
            a[i + half] = (left - right) % MOD
    elif length == 2:
        p = n >> 2
        for i in range(p):
            a0 = a[i]
            a1 = a[i + p]
            a2 = a[i + 2 * p]
            a3 = a[i + 3 * p]
            imag = (a2 - a3) * _IIMAG
            a[i] = (a0 + a1 + a2 + a3) % MOD
            a[i + p] = (a0 - a1 + imag) % MOD
            a[i + 2 * p] = (a0 + a1 - a2 - a3) % MOD
            a[i + 3 * p] = (a0 - a1 - imag) % MOD


def _multiply_blocks(x, y):
    root = 1
    for block, i in enumerate(range(0, len(x), 4)):
        a0 = x[i]
        a1 = x[i + 1]
        a2 = x[i + 2]
        a3 = x[i + 3]
        b0 = y[i]
        b1 = y[i + 1]
        b2 = y[i + 2]
        b3 = y[i + 3]
        x[i] = (a0 * b0 + root * ((a1 * b3 + a2 * b2 + a3 * b1) % MOD)) % MOD
        x[i + 1] = (a0 * b1 + a1 * b0 + root * ((a2 * b3 + a3 * b2) % MOD)) % MOD
        x[i + 2] = (a0 * b2 + a1 * b1 + a2 * b0 + root * (a3 * b3 % MOD)) % MOD
        x[i + 3] = (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) % MOD
        root = root * _PRODUCT_RATE[(~block & -~block).bit_length()] % MOD


def _convolution_overlap(short, long):
    overlap = len(short) - 1
    size = 8 << overlap.bit_length()
    step = size - overlap
    length = len(long) + overlap
    inverse = MOD - (MOD - 1) // (size >> 2)
    kernel = [v * inverse % MOD for v in short]
    kernel += [0] * (size - len(short))
    _butterfly_blocks(kernel, 1)
    result = []
    for start in range(0, length, step):
        if start:
            x = long[start - overlap:start + step]
        else:
            x = [0] * overlap + long[:step]
        x += [0] * (size - len(x))
        _butterfly_blocks(x, 0)
        _multiply_blocks(x, kernel)
        _butterfly_blocks_inv(x)
        result.extend(x[overlap:overlap + min(step, length - start)])
    return result


def _convolution(
    a: list[int],
    b: list[int],
) -> list[int]:
    n = len(a)
    m = len(b)
    if not n or not m:
        return []
    if n > m:
        a, b = b, a
        n, m = m, n
    if n == 1:
        value = a[0]
        return [value * v % MOD for v in b]
    result_size = n + m - 1
    if n <= 20 or (n <= 60 and m < 4096):
        result = [0] * result_size
        for i in range(n):
            value = a[i]
            if i & 7:
                for j in range(m):
                    result[i + j] += value * b[j]
            else:
                for j in range(m):
                    result[i + j] = (result[i + j] + value * b[j]) % MOD
        return [value % MOD for value in result]
    if m >= max(4096, 16 * n):
        return _convolution_overlap(a, b)
    size = 1 << (result_size - 1).bit_length()
    excess = result_size - (size >> 1)
    tail = None
    if excess == 1 or (size >= 1024 and excess < n and excess <= size >> 4):
        size >>= 1
        if excess == 1:
            tail = [a[-1] * b[-1] % MOD]
        else:
            left = a[-excess:]
            right = left if a is b else b[-excess:]
            tail = _convolution(left, right)[excess - 1:]
    x = a + [0] * (size - n)
    _butterfly_blocks(x, int(n <= size >> 1))
    if a is b:
        y = x
    else:
        y = b + [0] * (size - m)
        _butterfly_blocks(y, int(m <= size >> 1))
    _multiply_blocks(x, y)
    _butterfly_blocks_inv(x)
    inverse = MOD - (MOD - 1) // (size >> 2)
    if tail:
        result = [value * inverse % MOD for value in x]
        for i, value in enumerate(tail):
            result[i] = (result[i] - value) % MOD
        result += tail
        return result
    return [x[i] * inverse % MOD for i in range(result_size)]


def _mod_sqrt(value: int) -> int:
    value %= MOD
    if value < 2:
        return value
    if pow(value, (MOD - 1) >> 1, MOD) != 1:
        return -1
    q = 119
    m = 23
    c = pow(3, q, MOD)
    x = pow(value, (q + 1) >> 1, MOD)
    t = pow(value, q, MOD)
    while t != 1:
        i = 1
        current = t * t % MOD
        while current != 1:
            current = current * current % MOD
            i += 1
        b = pow(c, 1 << (m - i - 1), MOD)
        x = x * b % MOD
        c = b * b % MOD
        t = t * c % MOD
        m = i
    other = MOD - x
    return x if x < other else other


def fps_add(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return a + b modulo 998244353.

    Neither input list is modified. The result length is
    max(len(a), len(b)); trailing zeros are preserved.

    Time:
        O(N + M).

    Space:
        O(max(N, M)).
    """
    if len(a) < len(b):
        a, b = b, a
    result = a.copy()
    for i in range(len(b)):
        result[i] = (a[i] + b[i]) % MOD
    return result


def fps_sub(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return a - b modulo 998244353.

    Neither input list is modified. The result length is
    max(len(a), len(b)); trailing zeros are preserved.

    Time:
        O(N + M).

    Space:
        O(max(N, M)).
    """
    result = a.copy()
    for i in range(min(len(a), len(b))):
        result[i] = (a[i] - b[i]) % MOD
    if len(a) < len(b):
        result += [(-b[i]) % MOD for i in range(len(a), len(b))]
    return result


def fps_neg(a: list[int]) -> list[int]:
    """Return -a modulo 998244353.

    Time:
        O(N).

    Space:
        O(N).
    """
    return [MOD - value if value else 0 for value in a]


def fps_mul(
    a: list[int],
    b: list[int],
    deg: int = -1,
) -> list[int]:
    """Return a * b modulo x^deg.

    With deg = -1 return the full convolution. Otherwise return exactly
    deg coefficients, padding with zeros if necessary.

    Constraints:
        N = len(a), M = len(b), deg >= -1.
        The required transform length is at most 2^23.

    Time:
        O(N M) for small inputs or O((N + M) log(N + M)) otherwise,
        plus O(deg) for explicit padding.

    Space:
        O(N + M + max(deg, 0)).
    """
    if deg == 0:
        return []
    if deg < 0:
        return _convolution(a, b)
    if a is b:
        if len(a) > deg:
            a = a[:deg]
        result = _convolution(a, a)
    else:
        if len(a) > deg:
            a = a[:deg]
        if len(b) > deg:
            b = b[:deg]
        result = _convolution(a, b)
    if len(result) > deg:
        del result[deg:]
    elif len(result) < deg:
        result += [0] * (deg - len(result))
    return result


def _extend_quotient(result, start, a, b, terms, inverse):
    for i in range(start, len(result)):
        value = a[i] if i < len(a) else 0
        for j in range(1, min(i + 1, terms)):
            value -= b[j] * result[i - j]
            if j & 7 == 0:
                value %= MOD
        result[i] = value % MOD * inverse % MOD


def fps_inv(
    a: list[int],
    deg: int = -1,
) -> list[int]:
    """Return the multiplicative inverse of a modulo x^deg.

    Constraints:
        a[0] != 0.
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if not deg:
        return []
    result = [0] * deg
    result[0] = _inv998(a[0])
    input_size = min(len(a), deg)
    while input_size > 1 and not a[input_size - 1]:
        input_size -= 1
    if input_size == 1:
        return result
    if deg <= 16 or input_size <= 16:
        _extend_quotient(result, 1, (), a, input_size, result[0])
        return result
    length = 256 if deg >= 4096 else 8
    initial = result[:length]
    _extend_quotient(initial, 1, (), a, input_size, result[0])
    result[:length] = initial
    inverse_length = MOD - (MOD - 1) // (length >> 1)
    while length + 8 < deg:
        size = length << 1
        f = a[:min(size, input_size)]
        f += [0] * (size - len(f))
        g = result[:length] + [0] * length
        _butterfly_blocks(f, int(input_size <= length))
        _butterfly_blocks(g, 1)
        _multiply_blocks(f, g)
        _butterfly_blocks_inv(f)
        f[:length] = [0] * length
        _butterfly_blocks(f, -1)
        _multiply_blocks(f, g)
        _butterfly_blocks_inv(f)
        limit = size if size < deg else deg
        scale = -inverse_length * inverse_length % MOD
        for i in range(length, limit):
            result[i] = f[i] * scale % MOD
        length = size
        inverse_length = inverse_length * _INV2 % MOD
    if length < deg:
        _extend_quotient(result, length, (), a, input_size, result[0])
    return result


def fps_div(
    a: list[int],
    b: list[int],
    deg: int = -1,
) -> list[int]:
    """Return the formal power series quotient a / b modulo x^deg.

    Constraints:
        b[0] != 0.
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if not deg:
        return []
    if len(b) == 1:
        inverse = _inv998(b[0])
        result = [value * inverse % MOD for value in a[:deg]]
        result += [0] * (deg - len(result))
        return result
    size = 1 << (deg - 1).bit_length()
    half = size >> 1
    if len(b) <= 16:
        result = [0] * deg
        _extend_quotient(result, 0, a, b, len(b), _inv998(b[0]))
        return result
    if deg >= 256 and deg - half <= 8:
        result = fps_div(a, b, half)
        result += [0] * (deg - half)
        _extend_quotient(result, half, a, b, len(b), _inv998(b[0]))
        return result
    if deg >= 256 and min(deg, len(a)) > size - deg + 61:
        inverse = fps_inv(b, half) + [0] * half
        _butterfly_blocks(inverse, 1)
        low = a[:half] + [0] * (size - min(len(a), half))
        _butterfly_blocks(low, 1)
        _multiply_blocks(low, inverse)
        _butterfly_blocks_inv(low)
        scale = MOD - (MOD - 1) // (size >> 2)
        for i in range(half):
            low[i] = low[i] * scale % MOD
        result = low[:half]
        low[half:] = [0] * half
        residual = b[:deg] + [0] * (size - min(len(b), deg))
        _butterfly_blocks(low, 1)
        _butterfly_blocks(residual, int(len(b) <= half))
        _multiply_blocks(residual, low)
        del low
        _butterfly_blocks_inv(residual)
        residual[:half] = [0] * half
        for i in range(half, deg):
            value = a[i] if i < len(a) else 0
            residual[i] = (value - residual[i] * scale) % MOD
        _butterfly_blocks(residual, -1)
        _multiply_blocks(residual, inverse)
        _butterfly_blocks_inv(residual)
        result += [residual[i] * scale % MOD for i in range(half, deg)]
        return result
    result = _convolution(a[:deg], fps_inv(b, deg))
    result = result[:deg]
    if len(result) < deg:
        result += [0] * (deg - len(result))
    return result


def fps_newton(evaluate, y0: int, deg: int) -> list[int]:
    """Return deg coefficients of the solution Y to F(x, Y) = 0 with Y[0] = y0.
    evaluate(y, k) receives a read-only length-k coefficient list and returns
    (F(x, y), F_Y(x, y)) modulo x^k, with omitted trailing zeros allowed.

    Constraints:
        0 <= deg <= 2^23; coefficients are modulo 998244353.
        F admits a formal Taylor expansion in Y; F(0, y0) = 0 and F_Y(0, y0) != 0.
        evaluate must not mutate y; its own FPS operations must be defined.
        All NTT lengths used by evaluate must be at most 2^23.

    Time:
        O(deg log(deg + 1) + sum(E(k))) for callback time E(k),
        where k doubles from 2, with the last value capped at deg.

    Space:
        O(deg + max(S(k))) for callback auxiliary space S(k).
    """
    if not deg:
        return []
    result = [y0 % MOD]
    length = 1
    while length < deg:
        size = min(length * 2, deg)
        result += [0] * (size - length)
        value, derivative = evaluate(result, size)
        correction = fps_div(value[length:size], derivative, size - length)
        result[length:] = fps_neg(correction)
        length = size
    return result


def fps_diff(a: list[int]) -> list[int]:
    """Return the formal derivative of a.

    Time:
        O(N).

    Space:
        O(N).
    """
    return [
        i * a[i] % MOD
        for i in range(1, len(a))
    ]


def fps_integral(a: list[int]) -> list[int]:
    """Return the formal integral of a with constant term zero.

    Time:
        O(N).

    Space:
        O(N).
    """
    n = len(a)
    result = [0] * (n + 1)
    if not n:
        return result
    result[1] = 1
    for i in range(2, n + 1):
        quotient, remainder = divmod(MOD, i)
        result[i] = (
            MOD - result[remainder] * quotient % MOD
        )
    for i, value in enumerate(a, 1):
        result[i] = value * result[i] % MOD
    return result


def fps_log(
    a: list[int],
    deg: int = -1,
) -> list[int]:
    """Return log(a) modulo x^deg.

    Constraints:
        a[0] == 1.
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if not deg:
        return []
    if deg == 1:
        return [0]
    if len(a) == 1:
        return [0] * deg
    derivative = fps_diff(a[:deg])
    return fps_integral(fps_div(derivative, a, deg - 1))


def _integer_inverses(n):
    inverse = [0] * (n + 1)
    if n:
        inverse[1] = 1
    for i in range(2, n + 1):
        quotient, remainder = divmod(MOD, i)
        inverse[i] = MOD - inverse[remainder] * quotient % MOD
    return inverse


def fps_exp(
    a: list[int],
    deg: int = -1,
) -> list[int]:
    """Return exp(a) modulo x^deg.

    Constraints:
        a[0] == 0 when a is nonempty.
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    return _fps_exp(a, deg, None)


def _fps_exp(a, deg, inverse):
    if not deg:
        return []
    limit = min(len(a), deg)
    while limit > 1 and not a[limit - 1]:
        limit -= 1
    if limit <= 1:
        return [1] + [0] * (deg - 1)
    small = deg <= 32 or limit <= 17
    if inverse is None:
        inverse = _integer_inverses(deg - 1)

    initial = deg if small else 16
    derivative = [i * a[i] % MOD for i in range(1, min(limit, initial))]
    result = [1] + [0] * (initial - 1)
    for i in range(1, initial):
        value = 0
        for j in range(min(i, len(derivative))):
            value += derivative[j] * result[i - 1 - j]
            if j & 7 == 7:
                value %= MOD
        result[i] = value % MOD * inverse[i] % MOD
    if small:
        return result

    length = initial
    inverse_result = [1] + [0] * (length // 2 - 1)
    _extend_quotient(inverse_result, 1, (), result, len(inverse_result), 1)
    transformed_inverse = inverse_result + [0] * (length // 2)
    _butterfly_blocks(transformed_inverse, 1)
    while length + 8 < deg:
        size = length << 1
        transformed_result = result + [0] * length
        _butterfly_blocks(transformed_result, 1)
        work = transformed_result[:length]
        _multiply_blocks(work, transformed_inverse)
        _butterfly_blocks_inv(work)
        work[:length >> 1] = [0] * (length >> 1)
        _butterfly_blocks(work, -1)
        _multiply_blocks(work, transformed_inverse)
        _butterfly_blocks_inv(work)
        inv_length = inverse[length >> 2]
        scale = -inv_length * inv_length % MOD
        inverse_result += [work[i] * scale % MOD for i in range(length >> 1, length)]
        transformed_inverse = inverse_result + [0] * length
        _butterfly_blocks(transformed_inverse, 1)

        derivative = [0] * length
        for i in range(1, min(length, limit)):
            derivative[i] = a[i] * i % MOD
        _butterfly_blocks(derivative, int(limit <= length >> 1))
        _multiply_blocks(derivative, transformed_result)
        _butterfly_blocks_inv(derivative)
        for i in range(length):
            derivative[i] = (derivative[i] * inv_length - result[i] * i) % MOD
        derivative = [0] * length + derivative
        _butterfly_blocks(derivative, -1)
        _multiply_blocks(derivative, transformed_inverse)
        _butterfly_blocks_inv(derivative)
        inv_size = inverse[length >> 1]
        upper = min(size, deg)
        for i in range(length, upper):
            derivative[i] = derivative[i] * inv_size % MOD * inverse[i] % MOD
        derivative[:length] = [0] * length
        for i in range(length, min(upper, limit)):
            derivative[i] += a[i]
        _butterfly_blocks(derivative, -1)
        _multiply_blocks(derivative, transformed_result)
        _butterfly_blocks_inv(derivative)
        result += [derivative[i] * inv_size % MOD for i in range(length, upper)]
        length = size
    for i in range(length, deg):
        value = 0
        for j in range(1, min(i + 1, limit)):
            value += j * a[j] % MOD * result[i - j]
            if j & 7 == 0:
                value %= MOD
        result.append(value % MOD * inverse[i] % MOD)
    return result


def fps_pow(
    a: list[int],
    exponent: int,
    deg: int = -1,
) -> list[int]:
    """Return a^exponent modulo x^deg.

    Constraints:
        exponent >= 0.
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if not deg:
        return []
    if not exponent:
        return [1] + [0] * (deg - 1)
    if exponent == 1:
        result = a[:deg]
        result += [0] * (deg - len(result))
        return result
    limit = len(a)
    if limit > deg:
        limit = deg
    leading = 0
    while leading < limit and not a[leading]:
        leading += 1
    if leading == limit or leading * exponent >= deg:
        return [0] * deg
    shift = leading * exponent
    size = deg - shift
    limit = min(limit, leading + size)
    while limit > leading + 1 and not a[limit - 1]:
        limit -= 1
    if exponent <= 4 and size <= 1 << 22:
        source = a[leading:limit]
        result = _convolution(source, source)
        if exponent > 2:
            if len(result) > size:
                del result[size:]
            result = _convolution(result, source if exponent == 3 else result)
        if len(result) > size:
            del result[size:]
        elif len(result) < size:
            result += [0] * (size - len(result))
        return [0] * shift + result if shift else result

    constant = a[leading]
    coefficient = pow(constant, exponent, MOD)
    multiplier = exponent % MOD
    if limit == leading + 1 or not multiplier:
        result = [0] * deg
        result[shift] = coefficient
        return result
    inverse_constant = _inv998(constant)
    normalized = [
        a[i] * inverse_constant % MOD
        for i in range(leading, limit)
    ]
    if len(normalized) <= 24:
        result = [0] * deg
        result[shift] = coefficient
        inverse = [1] * size
        for i in range(2, size):
            q, r = divmod(MOD, i)
            inverse[i] = MOD - inverse[r] * q % MOD
        weights = [(multiplier + 1) * j % MOD for j in range(len(normalized))]
        for i in range(1, size):
            value = 0
            for j in range(1, min(i + 1, len(normalized))):
                value += normalized[j] * result[shift + i - j] % MOD * (weights[j] - i)
                if j & 7 == 0:
                    value %= MOD
            result[shift + i] = value % MOD * inverse[i] % MOD
        return result
    logarithm = fps_log(normalized, size)
    for i in range(size):
        logarithm[i] = logarithm[i] * multiplier % MOD
    result = fps_exp(logarithm, size)
    if coefficient != 1:
        for i in range(size):
            result[i] = result[i] * coefficient % MOD
    return [0] * shift + result if shift else result


def fps_pow_cyclic(
    a: list[int],
    exponent: int,
    log_size: int,
) -> list[int]:
    """Return a^exponent modulo x^(2^log_size) - 1.

    The result has length 2^log_size. Coefficients of a whose indices
    are congruent modulo 2^log_size are added before exponentiation.
    The input list is not modified.

    Constraints:
        exponent >= 0.
        0 <= log_size <= 23.

    Time:
        O(len(a) + 2^log_size *
        (log_size + log(exponent + 1))).

    Space:
        O(2^log_size).
    """
    size = 1 << log_size
    if not exponent:
        return [1] + [0] * (size - 1)
    if len(a) <= size:
        result = a.copy()
        result += [0] * (size - len(result))
    else:
        result = [0] * size
        mask = size - 1
        for i, value in enumerate(a):
            index = i & mask
            value += result[index]
            if value >= MOD:
                value -= MOD
            result[index] = value
    exponent = (exponent - 1) % (MOD - 1) + 1
    if exponent == 1:
        return result

    _butterfly(result)
    if exponent == 2:
        for i, value in enumerate(result):
            result[i] = value * value % MOD
    elif exponent == 3:
        for i, value in enumerate(result):
            result[i] = value * value % MOD * value % MOD
    elif exponent <= 32:
        for i, value in enumerate(result):
            result[i] = pow(value, exponent, MOD)
    else:
        for i, value in enumerate(result):
            result[i] = _pow998(value, exponent)
    _butterfly_inv(result)
    inverse = MOD - (MOD - 1) // size
    for i, value in enumerate(result):
        result[i] = value * inverse % MOD
    return result


def fps_sqrt(
    a: list[int],
    deg: int = -1,
) -> list[int]:
    """Return a square root of a modulo x^deg.

    The smaller modular square root is selected for the first nonzero
    coefficient. When leading coefficients are zero, coefficients from
    degree deg onward are treated as zero to select the otherwise
    non-unique trailing coefficients. None is returned when no square
    root exists.

    Constraints:
        deg >= 0, or deg == -1 to use len(a).

    Time:
        O(deg log deg).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if not deg:
        return []
    limit = len(a)
    if limit > deg:
        limit = deg
    leading = 0
    while leading < limit and not a[leading]:
        leading += 1
    if leading == limit:
        return [0] * deg
    if leading & 1:
        return None
    root = _mod_sqrt(a[leading])
    if root < 0:
        return None
    shift = leading >> 1
    size = deg - shift
    source = a[leading:deg]
    if len(source) < size:
        source += [0] * (size - len(source))
    result = [0] * size
    inverse = [0] * size
    result[0] = root
    inverse[0] = _inv998(root)
    if size <= 64:
        scale = inverse[0] * _INV2 % MOD
        for i in range(1, size):
            value = source[i]
            for j in range(1, i):
                value -= result[j] * result[i - j]
                if j & 7 == 0:
                    value %= MOD
            result[i] = value % MOD * scale % MOD
        return [0] * shift + result
    length = 1
    inverse_length = 1
    transformed_result = [root]
    while length < size:
        double_length = length << 1
        for i in range(length):
            value = transformed_result[i]
            transformed_result[i] = value * value % MOD
        _butterfly_inv(transformed_result)
        for i in range(length):
            transformed_result[i] = (
                transformed_result[i] * inverse_length % MOD
            )

        delta = [0] * double_length
        for i in range(length):
            value = transformed_result[i] - source[i]
            index = i + length
            if index < size:
                value -= source[index]
            delta[index] = value
        _butterfly(delta, -1)

        transformed_inverse = [0] * double_length
        transformed_inverse[:length] = inverse[:length]
        _butterfly(transformed_inverse, 1)
        for i in range(double_length):
            delta[i] = (
                delta[i] * transformed_inverse[i] % MOD
            )
        _butterfly_inv(delta)
        inverse_double_length = (
            inverse_length * _INV2 % MOD
        )
        upper = double_length
        if upper > size:
            upper = size
        for i in range(length, upper):
            result[i] = (
                -delta[i] * inverse_double_length
                % MOD * _INV2 % MOD
            )
        if double_length >= size:
            break

        transformed_result = result[:double_length]
        _butterfly(transformed_result)
        error = [
            transformed_result[i]
            * transformed_inverse[i] % MOD
            for i in range(double_length)
        ]
        _butterfly_inv(error)
        for i in range(length):
            error[i] = 0
        for i in range(length, double_length):
            error[i] = (
                error[i] * inverse_double_length % MOD
            )
        _butterfly(error, -1)
        for i in range(double_length):
            error[i] = (
                error[i] * transformed_inverse[i] % MOD
            )
        _butterfly_inv(error)
        for i in range(length, double_length):
            inverse[i] = (
                -error[i] * inverse_double_length % MOD
            )
        length = double_length
        inverse_length = inverse_double_length
    return [0] * shift + result


def fps_eval(a: list[int], x: int) -> int:
    """Return a(x) modulo 998244353.

    Time:
        O(N).

    Space:
        O(1).
    """
    x %= MOD
    x2 = x * x % MOD
    x3 = x2 * x % MOD
    x4 = x3 * x % MOD
    result = 0
    i = len(a)
    while i >= 4:
        i -= 4
        result = (result * x4 + a[i + 3] * x3 + a[i + 2] * x2 + a[i + 1] * x + a[i]) % MOD
    while i:
        i -= 1
        result = (result * x + a[i]) % MOD
    return result


def fps_compose(
    f: list[int],
    g: list[int],
    deg: int = -1,
) -> list[int]:
    """Return f(g(x)) modulo x**deg.

    Constraints:
        g[0] == 0 when g is nonempty.
        deg >= 0, or deg == -1 to use len(f).
        Required transform lengths are at most 2^23.

    Time:
        O(M(deg) log deg), where M(N) is the convolution
        complexity.

    Space:
        O(deg log deg).
    """
    if deg < 0:
        deg = len(f)
    if not deg:
        return []
    result = [0] * deg
    if not f:
        return result
    result[0] = f[0]
    limit_g = len(g)
    if limit_g > deg:
        limit_g = deg
    leading = 1
    while leading < limit_g and not g[leading]:
        leading += 1
    if leading == limit_g:
        return result

    nonzero_count = 0
    monomial_degree = 0
    monomial_value = 0
    for i in range(1, limit_g):
        if g[i]:
            nonzero_count += 1
            monomial_degree = i
            monomial_value = g[i]
            if nonzero_count > 1:
                break
    if nonzero_count == 1:
        limit_f = (deg - 1) // monomial_degree + 1
        if limit_f > len(f):
            limit_f = len(f)
        power = 1
        for i in range(limit_f):
            result[i * monomial_degree] = (
                f[i] * power % MOD
            )
            power = power * monomial_value % MOD
        return result

    if deg <= 32:
        source = g[:limit_g]
        power = [1]
        result = [0] * deg
        limit_f = len(f)
        if limit_f > deg:
            limit_f = deg
        for i in range(limit_f):
            coefficient = f[i]
            for j in range(len(power)):
                result[j] = (
                    result[j] + coefficient * power[j]
                ) % MOD
            power = _convolution(power, source)[:deg]
        return result

    size = 1 << (deg - 1).bit_length()
    inner = g[:deg]
    inner += [0] * (deg - len(inner))
    outer = f[:deg]
    outer += [0] * (size - len(outer))
    q = [MOD - value for value in inner]
    q += [0] * ((size << 1) - deg)

    def transposed_multiply(left, transformed):
        transform_size = len(transformed)
        left = [left[0], 0] + left[:0:-1]
        _butterfly(left)
        for i in range(transform_size):
            left[i] = left[i] * transformed[i ^ 1] % MOD
        _butterfly_inv(left)
        inverse_size = MOD - (MOD - 1) // transform_size
        return [left[0] * inverse_size % MOD] + [
            left[transform_size - i] * inverse_size % MOD
            for i in range(1, transform_size >> 1)
        ]

    def compose_inner(
        current: list[int],
        width: int,
        block_count: int,
    ) -> list[int]:
        if width == 1:
            values = [0] * (block_count << 1)
            values[0::2] = outer[::-1]
            return values
        full_size = (width * block_count) << 1
        transformed = current + [0] * full_size
        _butterfly(transformed, 1)
        product = [
            transformed[i] * transformed[i + 1] % MOD
            for i in range(0, full_size << 1, 2)
        ]
        _butterfly_inv(product)
        inverse_size = MOD - (MOD - 1) // full_size
        next_current = [0] * full_size
        for block in range(block_count << 1):
            offset = width * block
            for i in range(width >> 1):
                index = offset + i
                value = product[index] * inverse_size % MOD
                if index >= full_size >> 1:
                    value = (
                        value + (current[(index << 1) - full_size] << 1)
                    ) % MOD
                next_current[index] = value
        values = compose_inner(
            next_current,
            width >> 1,
            block_count << 1,
        )

        expanded = [0] * (full_size << 1)
        for block in range(block_count << 1):
            source_offset = width * block
            target_offset = (width << 1) * block
            for i in range(width >> 1):
                expanded[
                    target_offset + (i << 1) + 1
                ] = values[source_offset + i]
        result = expanded[full_size:]
        expanded.pop()
        correction = transposed_multiply(
            expanded, transformed
        )
        for i in range(full_size):
            result[i] = (
                result[i] + correction[i]
            ) % MOD
        return result

    p = compose_inner(q, size, 1)
    p = p[size - 1::-1]
    return p[:deg]


def fps_compositional_inverse(
    f: list[int],
    deg: int = -1,
) -> list[int]:
    """Return the compositional inverse of f modulo x**deg.

    Constraints:
        f[0] == 0.
        f[1] != 0.
        deg >= 2, or deg == -1 to use len(f).
        Required transform lengths are at most 2^23.

    Time:
        O(M(deg) log deg).

    Space:
        O(deg log deg).
    """
    if deg < 0:
        deg = len(f)
    if deg <= 1:
        return [0] * deg
    inverse_linear = _inv998(f[1])
    result = [0, inverse_linear]
    length = 2
    while length < deg:
        next_length = length << 1
        if next_length > deg:
            next_length = deg
        candidate = result + [0] * (
            next_length - length
        )
        composed = fps_compose(
            f[:next_length],
            candidate,
            next_length,
        )
        derivative_composed = fps_diff(composed)
        correction_size = next_length - length
        derivative_candidate = fps_diff(candidate)[:correction_size]
        numerator = _convolution(
            composed[length:], derivative_candidate
        )[:correction_size]
        correction = fps_div(
            numerator, derivative_composed, correction_size
        )
        for i in range(correction_size):
            candidate[length + i] = (
                candidate[length + i] - correction[i]
            ) % MOD
        result = candidate
        length = next_length
    return result


def online_convolution(
    f: list[int],
    g: list[int],
    h,
) -> list[int]:
    """Update and return f in place from left to right.

    Each f[i] becomes h(value, i) modulo 998244353, where value is its
    initial value plus the sum of f[i-j] * g[j] for 1 <= j <= i and
    j < len(g), using updated f and the original g, modulo 998244353.

    Constraints:
        Coefficients are residues modulo 998244353.
        The required transform lengths are at most 2^23.

    Time:
        O(N log^2 N) for N = len(f), excluding h.

    Space:
        O(N), excluding h.
    """
    n = len(f)
    if not n:
        return f
    if len(g) <= 1:
        for i in range(n):
            f[i] = h(f[i], i) % MOD
        return f
    if f is g:
        g = g.copy()

    support = len(g) - 1
    block_size = n if support <= 64 else 32
    kernels = {}
    for left in range(0, n, block_size):
        end = min(left + block_size, n)
        for i in range(left, end):
            value = f[i]
            limit = min(i - left, support)
            j = 1
            while j + 7 <= limit:
                value = (
                    value
                    + f[i - j] * g[j]
                    + f[i - j - 1] * g[j + 1]
                    + f[i - j - 2] * g[j + 2]
                    + f[i - j - 3] * g[j + 3]
                    + f[i - j - 4] * g[j + 4]
                    + f[i - j - 5] * g[j + 5]
                    + f[i - j - 6] * g[j + 6]
                    + f[i - j - 7] * g[j + 7]
                ) % MOD
                j += 8
            while j <= limit:
                value += f[i - j] * g[j]
                j += 1
            if limit:
                value %= MOD
            f[i] = h(value, i) % MOD
        if end == n:
            break

        length = min(end & -end, support)
        count = min(n - end, length)
        size = 1 << (length + count - 2).bit_length()
        kernel = kernels.get(size)
        if kernel is None:
            inverse = MOD - (MOD - 1) // (size >> 2)
            terms = min(support, size)
            kernel = [g[i] * inverse % MOD for i in range(1, terms + 1)]
            kernel += [0] * (size - terms)
            _butterfly_blocks(kernel, int(terms <= size >> 1))
            kernels[size] = kernel
        product = f[end - length:end] + [0] * (size - length)
        _butterfly_blocks(product, int(length <= size >> 1))
        _multiply_blocks(product, kernel)
        _butterfly_blocks_inv(product)
        for i in range(count):
            value = f[end + i] + product[length - 1 + i]
            if value >= MOD:
                value -= MOD
            f[end + i] = value
    return f


_RELAXED_BLOCK = 128


class _RelaxedProduct:
    __slots__ = ("_a", "_c", "_spectra")

    def __init__(self, n: int) -> None:
        """Reserve space for the first n product coefficients.

        Constraints: 0 <= n <= 2^23.
        Time: O(n).
        Space: O(n).
        """
        self._a = []
        self._c = [0] * n
        self._spectra = {}

    def pending(self) -> int:
        """Return sum(a[j]*b[i-j] for 1 <= j < i) modulo 998244353 before adding index i.
        Here b = a for RelaxedSquare and the sum is zero for i = 0 or 1.

        Constraints: i is the number of additions so far, i < n.
        Time: O(1).
        Space: O(1).
        """
        return self._c[len(self._a)]

    def get(self, i: int) -> int:
        """Return the finalized product coefficient of degree i modulo 998244353.

        Constraints: 0 <= i < number of additions so far.
        Time: O(1).
        Space: O(1).
        """
        return self._c[i]

    def _update_block(self, b):
        a = self._a
        c = self._c
        end = len(a)
        length = end & -end
        count = min(length, len(c) - end)
        if length == end:
            x = a.copy()
            _butterfly_blocks(x, 0)
            if a is b:
                y = x
            else:
                y = b.copy()
                _butterfly_blocks(y, 0)
            if end > _RELAXED_BLOCK and end + end // 2 < len(c):
                self._spectra[end] = x, y
                x = x.copy()
            _multiply_blocks(x, y)
            _butterfly_blocks_inv(x)
            scale = MOD - (MOD - 1) // (end >> 2)
            for j in range(count):
                c[end + j] = (x[j] * scale - c[j]) % MOD
            return

        size = length << 1
        u, v = self._spectra[size]
        x = a[end - length:] + [0] * length
        _butterfly_blocks(x, 1)
        _multiply_blocks(x, v)
        scale = MOD - (MOD - 1) // (size >> 2)
        if a is b:
            scale = scale * 2 % MOD
        else:
            y = b[end - length:] + [0] * length
            _butterfly_blocks(y, 1)
            _multiply_blocks(y, u)
            for j in range(size):
                x[j] = (x[j] + y[j]) % MOD
        _butterfly_blocks_inv(x)
        for j in range(count):
            c[end + j] = (c[end + j] + x[length + j] * scale) % MOD


class RelaxedConvolution(_RelaxedProduct):
    """Multiply two streams of coefficients modulo 998244353 in increasing degree order.

    Constraints: 0 <= n <= 2^23.
    Time: O(n log^2 n) for n additions.
    Space: O(n).
    """

    __slots__ = ("_b",)

    def __init__(self, n: int) -> None:
        """Reserve space for the first n product coefficients.

        Constraints: 0 <= n <= 2^23.
        Time: O(n).
        Space: O(n).
        """
        super().__init__(n)
        self._b = []

    def add(self, a: int, b: int) -> int:
        """Append a and b at index i and return sum(a[j]*b[i-j] for 0 <= j <= i) modulo 998244353.

        Constraints: 0 <= a, b < 998244353, at most n additions.
        Time: O(log^2 n) amortized, O(n log n) worst case.
        Space: O(n) worst case.
        """
        left = self._a
        right = self._b
        c = self._c
        i = len(left)
        value = (c[i] + a * right[0] + b * left[0]) % MOD if i else a * b % MOD
        c[i] = value
        left.append(a)
        right.append(b)
        end = i + 1
        if end < len(c):
            r = end & (_RELAXED_BLOCK - 1)
            if not r:
                self._update_block(right)
            else:
                if end < _RELAXED_BLOCK:
                    r = (end - 1) >> 1
                    if not end & 1:
                        c[end] = left[end >> 1] * right[end >> 1] % MOD
                total = c[end]
                j = 1
                while j + 3 <= r:
                    total = (
                        total
                        + left[j] * right[end - j] + right[j] * left[end - j]
                        + left[j + 1] * right[end - j - 1] + right[j + 1] * left[end - j - 1]
                        + left[j + 2] * right[end - j - 2] + right[j + 2] * left[end - j - 2]
                        + left[j + 3] * right[end - j - 3] + right[j + 3] * left[end - j - 3]
                    ) % MOD
                    j += 4
                while j <= r:
                    total += left[j] * right[end - j] + right[j] * left[end - j]
                    j += 1
                c[end] = total % MOD
        return value


class RelaxedSquare(_RelaxedProduct):
    """Square a stream of coefficients modulo 998244353 in increasing degree order.

    Constraints: 0 <= n <= 2^23.
    Time: O(n log^2 n) for n additions.
    Space: O(n).
    """

    __slots__ = ()

    def add(self, a: int) -> int:
        """Append a at index i and return sum(a[j]*a[i-j] for 0 <= j <= i) modulo 998244353.

        Constraints: 0 <= a < 998244353, at most n additions.
        Time: O(log^2 n) amortized, O(n log n) worst case.
        Space: O(n) worst case.
        """
        left = self._a
        c = self._c
        i = len(left)
        value = (c[i] + 2 * a * left[0]) % MOD if i else a * a % MOD
        c[i] = value
        left.append(a)
        end = i + 1
        if end < len(c):
            r = end & (_RELAXED_BLOCK - 1)
            if not r:
                self._update_block(left)
            else:
                if end < _RELAXED_BLOCK:
                    r = (end - 1) >> 1
                    if not end & 1:
                        c[end] = left[end >> 1] * left[end >> 1] % MOD
                total = 0
                j = 1
                while j + 7 <= r:
                    total = (
                        total
                        + left[j] * left[end - j]
                        + left[j + 1] * left[end - j - 1]
                        + left[j + 2] * left[end - j - 2]
                        + left[j + 3] * left[end - j - 3]
                        + left[j + 4] * left[end - j - 4]
                        + left[j + 5] * left[end - j - 5]
                        + left[j + 6] * left[end - j - 6]
                        + left[j + 7] * left[end - j - 7]
                    ) % MOD
                    j += 8
                while j <= r:
                    total += left[j] * left[end - j]
                    j += 1
                c[end] = (c[end] + 2 * (total % MOD)) % MOD
        return value


def _trim(a: list[int]) -> list[int]:
    while a and not a[-1]:
        a.pop()
    return a


def polynomial_add(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the normalized polynomial a + b.

    Time:
        O(N + M).

    Space:
        O(max(N, M)).
    """
    return _trim(fps_add(a, b))


def polynomial_sub(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the normalized polynomial a - b.

    Time:
        O(N + M).

    Space:
        O(max(N, M)).
    """
    return _trim(fps_sub(a, b))


def polynomial_mul(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the normalized polynomial a * b.

    Constraints:
        len(a) + len(b) - 1 <= 2^23 for nonempty inputs.

    Time:
        O(N M) if min(N, M) <= 60.
        O((N + M) log(N + M)) otherwise.

    Space:
        O(N + M).
    """
    return _trim(_convolution(a, b))


def polynomial_product(
    polynomials: list[list[int]],
) -> list[int]:
    """Return the product of a polynomial sequence.

    The empty product is [1]. Input polynomials are not modified.

    Constraints:
        The required transform lengths are at most 2^23.

    Time:
        O(N + D log^2(D + 2)), where N is the total number of input
        coefficients and D is the sum of the degrees.

    Space:
        O(N + D).
    """
    queue = []
    scale = 1
    block = []
    for p in polynomials:
        degree = len(p) - 1
        while degree >= 0 and not p[degree]:
            degree -= 1
        if degree < 0:
            return []
        if not degree:
            scale = scale * p[0] % MOD
            continue
        if degree >= 32:
            queue.append(p if degree + 1 == len(p) else p[:degree + 1])
            continue
        if len(block) + degree > 65:
            queue.append(block)
            block = []
        if not block:
            block = p[:degree + 1]
        elif degree == 1:
            a, b = p[0], p[1]
            block.append(block[-1] * b % MOD)
            for j in range(len(block) - 2, 0, -1):
                block[j] = (block[j] * a + block[j - 1] * b) % MOD
            block[0] = block[0] * a % MOD
        elif degree == 2:
            a, b, c = p[0], p[1], p[2]
            n = len(block)
            block.append((block[-1] * b + block[-2] * c) % MOD)
            block.append(block[n - 1] * c % MOD)
            for j in range(n - 1, 1, -1):
                block[j] = (block[j] * a + block[j - 1] * b + block[j - 2] * c) % MOD
            block[1] = (block[1] * a + block[0] * b) % MOD
            block[0] = block[0] * a % MOD
        else:
            block = _convolution(block, p if degree + 1 == len(p) else p[:degree + 1])
    if block:
        queue.append(block)
    if not queue:
        return [scale]
    if len(queue) == 1:
        if scale == 1:
            return queue[0].copy()
        return [v * scale % MOD for v in queue[0]]
    queue.sort(key=len)
    if scale != 1:
        queue[0] = [v * scale % MOD for v in queue[0]]

    pending = []
    while len(queue) >= 4:
        merged = []
        stop = len(queue) - len(queue) % 4
        for i in range(0, stop, 4):
            degree = len(queue[i]) + len(queue[i + 1]) + len(queue[i + 2]) + len(queue[i + 3]) - 4
            size = 1 << (degree - 1).bit_length()
            if size * 3 > degree * 4 or len(queue[i + 3]) > size >> 1:
                pending.extend(queue[i:i + 4])
                continue
            x = queue[i] + [0] * (size - len(queue[i]))
            _butterfly_blocks(x, 1)
            for j in range(i + 1, i + 4):
                y = queue[j] + [0] * (size - len(queue[j]))
                _butterfly_blocks(y, 1)
                _multiply_blocks(x, y)
            _butterfly_blocks_inv(x)
            inverse = MOD - (MOD - 1) // (size >> 2)
            out = [x[j] * inverse % MOD for j in range(min(size, degree + 1))]
            if degree == size:
                top = queue[i][-1]
                for j in range(i + 1, i + 4):
                    top = top * queue[j][-1] % MOD
                out[0] = (out[0] - top) % MOD
                out.append(top)
            merged.append(out)
        pending.extend(queue[stop:])
        queue = merged
    if pending:
        queue.extend(pending)
        queue.sort(key=len)
    count = len(queue)

    generated = []
    source_index = 0
    generated_index = 0
    generated_count = 0
    while (
        count - source_index
        + generated_count - generated_index
        > 1
    ):
        if (
            source_index < count
            and (
                generated_index == generated_count
                or len(queue[source_index])
                <= len(generated[generated_index])
            )
        ):
            left = queue[source_index]
            queue[source_index] = None
            source_index += 1
        else:
            left = generated[generated_index]
            generated[generated_index] = None
            generated_index += 1
        if (
            source_index < count
            and (
                generated_index == generated_count
                or len(queue[source_index])
                <= len(generated[generated_index])
            )
        ):
            right = queue[source_index]
            queue[source_index] = None
            source_index += 1
        else:
            right = generated[generated_index]
            generated[generated_index] = None
            generated_index += 1
        generated.append(_convolution(left, right))
        generated_count += 1
    if source_index < count:
        return queue[source_index]
    return generated[generated_index]


def rational_function_sum(
    fractions: list[tuple[list[int], list[int]]],
) -> tuple[list[int], list[int]]:
    """Return the sum of a rational-function sequence.

    Each input pair is a numerator and a nonzero denominator. The
    returned pair represents their sum. The empty sum is ([], [1]).
    Inputs are not modified, and common polynomial factors are not
    cancelled.

    Constraints:
        Every denominator is nonzero.
        The required transform lengths are at most 2^23.

    Time:
        O(N log N + D log^2 D), where D is the sum of the maximum
        degrees of the numerator and denominator pairs.

    Space:
        O(N + D).
    """
    queue = []
    for numerator, denominator in fractions:
        numerator = _trim(numerator.copy())
        if not numerator:
            continue
        denominator = _trim(denominator.copy())
        queue.append([numerator, denominator])
    count = len(queue)
    if not count:
        return [], [1]
    if count == 1:
        return queue[0][0], queue[0][1]
    queue.sort(
        key=lambda fraction: max(
            len(fraction[0]), len(fraction[1])
        )
    )

    generated = []
    source_index = 0
    generated_index = 0
    generated_count = 0
    while (
        count - source_index
        + generated_count - generated_index
        > 1
    ):
        if (
            source_index < count
            and (
                generated_index == generated_count
                or max(
                    len(queue[source_index][0]),
                    len(queue[source_index][1]),
                )
                <= max(
                    len(generated[generated_index][0]),
                    len(generated[generated_index][1]),
                )
            )
        ):
            left = queue[source_index]
            queue[source_index] = None
            source_index += 1
        else:
            left = generated[generated_index]
            generated[generated_index] = None
            generated_index += 1
        if (
            source_index < count
            and (
                generated_index == generated_count
                or max(
                    len(queue[source_index][0]),
                    len(queue[source_index][1]),
                )
                <= max(
                    len(generated[generated_index][0]),
                    len(generated[generated_index][1]),
                )
            )
        ):
            right = queue[source_index]
            queue[source_index] = None
            source_index += 1
        else:
            right = generated[generated_index]
            generated[generated_index] = None
            generated_index += 1

        numerator = _convolution(left[0], right[1])
        other = _convolution(right[0], left[1])
        if len(numerator) < len(other):
            numerator += [0] * (len(other) - len(numerator))
        for i, value in enumerate(other):
            value += numerator[i]
            if value >= MOD:
                value -= MOD
            numerator[i] = value
        generated.append([
            _trim(numerator),
            _convolution(left[1], right[1]),
        ])
        generated_count += 1
    if source_index < count:
        result = queue[source_index]
    else:
        result = generated[generated_index]
    return result[0], result[1]


def power_sums(a: list[int], k: int) -> list[int]:
    """Return the power sums of the elements of a through exponent k.

    The i-th result is ``sum(value**i for value in a)`` modulo
    998244353. The input list is not modified.

    Constraints:
        k >= 0.
        The required transform lengths are at most 2^23.

    Time:
        O(N K) when min(N, K) <= 60.
        O(N log^2(min(N, K) + 1) + K log K) otherwise.

    Space:
        O(N + K).
    """
    n = len(a)
    result = [0] * (k + 1)
    result[0] = n % MOD
    if not n or not k:
        return result
    if min(n, k) <= 60:
        for value in a:
            power = 1
            for exponent in range(1, k + 1):
                power = power * value % MOD
                total = result[exponent] + power
                if total >= MOD:
                    total -= MOD
                result[exponent] = total
        return result

    blocks = []
    for start in range(0, n, 64):
        product = [1]
        for i in range(start, min(start + 64, n)):
            value = (-a[i]) % MOD
            product.append(product[-1] * value % MOD)
            for j in range(len(product) - 2, 0, -1):
                product[j] = (
                    product[j] + product[j - 1] * value
                ) % MOD
        blocks.append(_trim(product[:k + 1]))
    while len(blocks) > 1:
        next_blocks = []
        for i in range(0, len(blocks) - 1, 2):
            next_blocks.append(_trim(
                _convolution(blocks[i], blocks[i + 1])[:k + 1]
            ))
        if len(blocks) & 1:
            next_blocks.append(blocks[-1])
        blocks = next_blocks
    product = blocks[0]
    derivative = fps_diff(product)
    for i, value in enumerate(derivative):
        derivative[i] = MOD - value if value else 0
    result[1:] = fps_div(derivative, product, k)
    return result


def polynomial_divmod(
    a: list[int],
    b: list[int],
) -> tuple[list[int], list[int]]:
    """Return the normalized quotient and remainder of a divided by b.

    Constraints:
        b is not the zero polynomial.

    Time:
        O(N M) when min(M, N - M + 1) <= 60.
        O(N log N) otherwise.

    Space:
        O(N).
    """
    return _polynomial_divmod(a, b, True)


def _polynomial_divmod(
    a: list[int],
    b: list[int],
    need_remainder: bool,
) -> tuple[list[int], list[int]]:
    dividend = _trim(a.copy())
    divisor = _trim(b.copy())
    n = len(dividend)
    m = len(divisor)
    if n < m:
        return [], dividend
    if m == 1:
        inverse = _inv998(divisor[0])
        return [value * inverse % MOD for value in dividend], []
    quotient_size = n - m + 1
    if min(m, quotient_size) <= 60:
        quotient = [0] * quotient_size
        inverse_leading = _inv998(divisor[-1])
        if not need_remainder and quotient_size < m:
            for i in range(quotient_size - 1, -1, -1):
                value = dividend[i + m - 1] * inverse_leading % MOD
                quotient[i] = value
                for j in range(m - 1 - i, m - 1):
                    dividend[i + j] = (
                        dividend[i + j] - value * divisor[j]
                    ) % MOD
            return _trim(quotient), []
        for i in range(quotient_size - 1, -1, -1):
            value = (
                dividend[i + m - 1]
                * inverse_leading % MOD
            )
            quotient[i] = value
            if not value:
                continue
            for j in range(m - 1):
                dividend[i + j] = (
                    dividend[i + j]
                    - value * divisor[j]
                ) % MOD
        del dividend[m - 1:]
        return _trim(quotient), _trim(dividend)

    quotient = fps_div(dividend[:m - 2:-1], divisor[::-1], quotient_size)
    quotient.reverse()
    if not need_remainder:
        return _trim(quotient), []
    product = _convolution(quotient, divisor)
    remainder = [
        (dividend[i] - product[i]) % MOD
        for i in range(m - 1)
    ]
    return _trim(quotient), _trim(remainder)


def polynomial_div(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the normalized quotient of a divided by b.

    Time:
        O(N M) when min(M, N - M + 1) <= 60.
        O(N log N) otherwise.

    Space:
        O(N).
    """
    return _polynomial_divmod(a, b, False)[0]


def polynomial_mod(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the normalized remainder of a divided by b.

    Time:
        O(N M) when min(M, N - M + 1) <= 60.
        O(N log N) otherwise.

    Space:
        O(N).
    """
    length = len(b)
    while length > 1 and not b[length - 1]:
        length -= 1
    if length == 1:
        return []
    if length == 2:
        point = -b[0] * _inv998(b[1]) % MOD
        value = polynomial_eval(a, point)
        return [value] if value else []
    return _polynomial_divmod(a, b, True)[1]


def _polynomial_add_raw(
    a: list[int],
    b: list[int],
) -> list[int]:
    if len(a) < len(b):
        a, b = b, a
    result = a.copy()
    for i, value in enumerate(b):
        result[i] = (result[i] + value) % MOD
    return _trim(result)


def _polynomial_sub_raw(
    a: list[int],
    b: list[int],
) -> list[int]:
    size = len(a)
    if len(b) > size:
        size = len(b)
    result = [0] * size
    for i in range(size):
        result[i] = (
            (a[i] if i < len(a) else 0)
            - (b[i] if i < len(b) else 0)
        ) % MOD
    return _trim(result)


def _matrix_apply(
    matrix: tuple[
        list[int], list[int], list[int], list[int]
    ],
    a: list[int],
    b: list[int],
) -> tuple[list[int], list[int]]:
    if min(map(len, matrix + (a, b))) > 60:
        result_size = max(
            len(matrix[0]) + len(a), len(matrix[1]) + len(b),
            len(matrix[2]) + len(a), len(matrix[3]) + len(b),
        ) - 1
        size = 1 << (result_size - 1).bit_length()
        if result_size - (size >> 1) > 60:
            transformed = []
            for polynomial in matrix + (a, b):
                values = polynomial + [0] * (size - len(polynomial))
                _butterfly(values)
                transformed.append(values)
            m00, m01, m10, m11, x, y = transformed
            inverse = MOD - (MOD - 1) // size
            result = []
            for u, v in ((m00, m01), (m10, m11)):
                values = [
                    (u[i] * x[i] + v[i] * y[i]) % MOD
                    for i in range(size)
                ]
                _butterfly_inv(values)
                result.append(_trim([
                    values[i] * inverse % MOD
                    for i in range(result_size)
                ]))
            return result[0], result[1]
    m00, m01, m10, m11 = matrix
    return (
        _polynomial_add_raw(
            _convolution(m00, a),
            _convolution(m01, b),
        ),
        _polynomial_add_raw(
            _convolution(m10, a),
            _convolution(m11, b),
        ),
    )


def _matrix_mul(
    left: tuple[
        list[int], list[int], list[int], list[int]
    ],
    right: tuple[
        list[int], list[int], list[int], list[int]
    ],
) -> tuple[list[int], list[int], list[int], list[int]]:
    if min(map(len, left + right)) > 60:
        result_size = max(
            len(left[i]) + len(right[j])
            for i, j in ((0, 0), (1, 2), (0, 1), (1, 3),
                         (2, 0), (3, 2), (2, 1), (3, 3))
        ) - 1
        size = 1 << (result_size - 1).bit_length()
        transformed = []
        for polynomial in left + right:
            values = polynomial + [0] * (size - len(polynomial))
            _butterfly(values)
            transformed.append(values)
        a, b, c, d, e, f, g, h = transformed
        inverse = MOD - (MOD - 1) // size
        result = []
        for u, v, w, z in (
            (a, e, b, g), (a, f, b, h),
            (c, e, d, g), (c, f, d, h),
        ):
            values = [
                (u[i] * v[i] + w[i] * z[i]) % MOD
                for i in range(size)
            ]
            _butterfly_inv(values)
            result.append(_trim([
                values[i] * inverse % MOD
                for i in range(result_size)
            ]))
        return tuple(result)
    a, b, c, d = left
    e, f, g, h = right
    return (
        _polynomial_add_raw(
            _convolution(a, e), _convolution(b, g)
        ),
        _polynomial_add_raw(
            _convolution(a, f), _convolution(b, h)
        ),
        _polynomial_add_raw(
            _convolution(c, e), _convolution(d, g)
        ),
        _polynomial_add_raw(
            _convolution(c, f), _convolution(d, h)
        ),
    )


def _euclid_until(
    a: list[int],
    b: list[int],
    degree_limit: int,
) -> tuple[list[int], list[int], list[int], list[int]]:
    matrix = ([1], [], [], [1])
    while b and len(b) - 1 >= degree_limit:
        quotient, remainder = _polynomial_divmod(a, b, True)
        m00, m01, m10, m11 = matrix
        matrix = (
            m10,
            m11,
            _polynomial_sub_raw(
                m00, _convolution(quotient, m10)
            ),
            _polynomial_sub_raw(
                m01, _convolution(quotient, m11)
            ),
        )
        a, b = b, remainder
    return matrix


def _half_gcd(
    a: list[int],
    b: list[int],
) -> tuple[list[int], list[int], list[int], list[int]]:
    degree = len(a) - 1
    middle = (degree + 1) >> 1
    if not b or len(b) - 1 < middle:
        return [1], [], [], [1]
    if degree <= 128:
        return _euclid_until(a, b, middle)

    first = _half_gcd(a[middle:], b[middle:])
    c, d = _matrix_apply(first, a, b)
    if not d or len(d) - 1 < middle:
        return first

    quotient, remainder = _polynomial_divmod(c, d, True)
    step = ([], [1], [1], [
        (-value) % MOD for value in quotient
    ])
    c, d = d, remainder
    shift = (middle << 1) - (len(d) - 1)
    second = _half_gcd(c[shift:], d[shift:])
    return _matrix_mul(second, _matrix_mul(step, first))


def _full_gcd_transform(
    a: list[int],
    b: list[int],
) -> tuple[
    list[int],
    tuple[list[int], list[int], list[int], list[int]],
]:
    transform = ([1], [], [], [1])
    while b:
        if (len(b) - 1) * 2 > len(a) - 1:
            matrix = _half_gcd(a, b)
        else:
            quotient, remainder = _polynomial_divmod(a, b, True)
            matrix = (
                [], [1], [1],
                [(-value) % MOD for value in quotient],
            )
            a, b = b, remainder
            transform = _matrix_mul(matrix, transform)
            continue
        a, b = _matrix_apply(matrix, a, b)
        transform = _matrix_mul(matrix, transform)
    return a, transform


def polynomial_gcd(
    a: list[int],
    b: list[int],
) -> list[int]:
    """Return the monic greatest common divisor of a and b.

    The zero polynomial is represented by an empty list. In
    particular, gcd(0, 0) is the zero polynomial. Inputs are not
    modified.

    Constraints:
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where M(N) is polynomial multiplication.

    Space:
        O(N log N).
    """
    a = _trim(a.copy())
    b = _trim(b.copy())
    if not a:
        if not b:
            return []
        inverse = _inv998(b[-1])
        return [value * inverse % MOD for value in b]
    if not b:
        inverse = _inv998(a[-1])
        return [value * inverse % MOD for value in a]
    if len(a) < len(b):
        a, b = b, a
    while b:
        if (len(b) - 1) * 2 > len(a) - 1:
            matrix = _half_gcd(a, b)
            a, b = _matrix_apply(matrix, a, b)
        else:
            a, b = b, polynomial_mod(a, b)
    inverse = _inv998(a[-1])
    return [value * inverse % MOD for value in a]


def polynomial_inv_mod(
    a: list[int],
    modulus: list[int],
) -> list[int]:
    """Return the inverse of a modulo modulus, or None.

    The result is normalized and has degree smaller than modulus.
    None is returned exactly when a and modulus are not coprime.
    Inputs are not modified.

    Constraints:
        modulus is not the zero polynomial.
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where M(N) is polynomial multiplication.

    Space:
        O(N log N).
    """
    modulus = _trim(modulus.copy())
    if len(modulus) == 1:
        return []
    a = polynomial_mod(a, modulus)
    if not a:
        return None
    gcd, transform = _full_gcd_transform(modulus, a)
    if len(gcd) != 1:
        return None
    inverse = _inv998(gcd[0])
    result = [
        value * inverse % MOD
        for value in transform[1]
    ]
    return polynomial_mod(result, modulus)


def polynomial_eval(a: list[int], x: int) -> int:
    """Return a(x) modulo 998244353.

    Time:
        O(N).

    Space:
        O(1).
    """
    return fps_eval(a, x)


def polynomial_taylor_shift(
    a: list[int],
    shift: int,
) -> list[int]:
    """Return the coefficients of a(x + shift).

    The result has exactly len(a) coefficients. The input list is not
    modified.

    Constraints:
        len(a) < MOD.
        Transform lengths are at most 2^23.

    Time:
        O(N log N).

    Space:
        O(N).
    """
    n = len(a)
    if not n:
        return []
    factorial = [1] * n
    for i in range(2, n):
        factorial[i] = factorial[i - 1] * i % MOD
    inverse_factorial = [1] * n
    inverse_factorial[-1] = _inv998(factorial[-1])
    for i in range(n - 1, 1, -1):
        inverse_factorial[i - 1] = (
            inverse_factorial[i] * i % MOD
        )

    left = [0] * n
    for i in range(n):
        left[n - 1 - i] = a[i] * factorial[i] % MOD
    right = [0] * n
    power = 1
    shift %= MOD
    for i in range(n):
        right[i] = power * inverse_factorial[i] % MOD
        power = power * shift % MOD
    product = _convolution(left, right)
    return [
        product[n - 1 - i]
        * inverse_factorial[i] % MOD
        for i in range(n)
    ]


def _shift_sampling_segment(
    values: list[int],
    shift: int,
    count: int,
) -> list[int]:
    n = len(values)
    factorial = [1] * n
    for i in range(2, n):
        factorial[i] = factorial[i - 1] * i % MOD
    inverse_factorial = [1] * n
    inverse_factorial[-1] = _inv998(factorial[-1])
    for i in range(n - 1, 1, -1):
        inverse_factorial[i - 1] = (
            inverse_factorial[i] * i % MOD
        )

    weighted = [0] * n
    sign = -1 if n & 1 == 0 else 1
    for i in range(n):
        weighted[i] = (
            values[i]
            * inverse_factorial[i] % MOD
            * inverse_factorial[n - 1 - i] % MOD
            * sign % MOD
        )
        sign = -sign

    length = n + count - 1
    base = shift - n + 1
    prefix = [1] * (length + 1)
    for i in range(length):
        prefix[i + 1] = (
            prefix[i] * (base + i) % MOD
        )
    inverse = _inv998(prefix[length])
    reciprocals = [0] * length
    for i in range(length - 1, -1, -1):
        reciprocals[i] = inverse * prefix[i] % MOD
        inverse = inverse * (base + i) % MOD

    if n <= 60:
        product = _convolution(weighted, reciprocals)
        scale = 1
    else:
        size = 1 << (length - 1).bit_length()
        weighted += [0] * (size - n)
        reciprocals_transform = reciprocals + [0] * (size - length)
        _butterfly(weighted)
        _butterfly(reciprocals_transform)
        for i in range(size):
            weighted[i] = weighted[i] * reciprocals_transform[i] % MOD
        _butterfly_inv(weighted)
        product = weighted
        scale = MOD - (MOD - 1) // size
    falling = 1
    for i in range(n):
        falling = falling * (shift - i) % MOD
    falling = falling * scale % MOD
    result = [0] * count
    for i in range(count):
        result[i] = product[n - 1 + i] * falling % MOD
        if i + 1 < count:
            falling = (
                falling * (shift + i + 1) % MOD
                * reciprocals[i] % MOD
            )
    return result


def shift_of_sampling_points(
    values: list[int],
    shift: int,
    count: int = -1,
) -> list[int]:
    """Shift consecutive sampling points of a polynomial.

    ``values[i]`` is f(i). The result is
    ``[f(shift + i) for i in range(count)]`` over 998244353.
    If count is -1, len(values) values are returned.

    Constraints:
        0 < len(values) < MOD.
        0 <= count < MOD.
        Transform lengths are at most 2^23.

    Time:
        O((N + count) log(N + count)).

    Space:
        O(N + count).
    """
    if count < 0:
        count = len(values)
    if not count:
        return []
    n = len(values)
    shift %= MOD
    result = []
    remaining = count
    start = shift
    while remaining:
        end = start + remaining
        if end > MOD:
            end = MOD
        if start < n:
            known_end = end if end < n else n
            result += values[start:known_end]
            used = known_end - start
            remaining -= used
            start = known_end
            if not remaining:
                break
            if start == MOD:
                start = 0
                continue
            if start < n:
                continue
        segment_size = end - start
        if segment_size:
            result += _shift_sampling_segment(
                values, start, segment_size
            )
            remaining -= segment_size
            start = end
        if start == MOD:
            start = 0
    return result
def _build_product_tree(points: list[int]):
    n = len(points)
    size = 1 << (n - 1).bit_length()
    tree = [None] * (size << 1)
    for i in range(n):
        tree[size + i] = [(-points[i]) % MOD, 1]
    for i in range(n, size):
        tree[size + i] = [1]
    for i in range(size - 1, 0, -1):
        tree[i] = _convolution(
            tree[i << 1], tree[i << 1 | 1]
        )
    return size, tree


def multipoint_evaluation(
    polynomial: list[int],
    points: list[int],
) -> list[int]:
    """Evaluate a polynomial at every point.

    The result has length len(points), in the same order as ``points``.
    Neither input list is modified.

    Constraints:
        Transform lengths are at most 2^23.

    Time:
        O((N + M) log^2(N + M)).

    Space:
        O((N + M) log M).
    """
    n = len(points)
    if not polynomial or not n:
        return [0] * n
    if n == 1:
        x = points[0]
        result = 0
        for value in reversed(polynomial):
            result = (result * x + value) % MOD
        return [result]
    if n <= 16 or len(polynomial) <= 16:
        values = [0] * n
        for i in range(n):
            x = points[i]
            value = 0
            for coefficient in reversed(polynomial):
                value = (value * x + coefficient) % MOD
            values[i] = value
        return values

    buffers, root = _multipoint_tree(points)
    inverse = fps_inv(root, len(polynomial))
    inverse.reverse()
    return _multipoint_apply(n, buffers, inverse, polynomial)


def _multipoint_tree(points):
    n = len(points)
    height = (n - 1).bit_length()
    size = 1 << height
    work = array("i", bytes(size << 3))
    for i in range(size):
        value = -points[i] if i < n else 0
        work[size + i] = value - 1
        work[i] = value + 1
    buffers = [work[:]]

    inverse_power = 1
    root = 15311432
    for _ in range(23 - height):
        root = root * root % MOD
    roots = [root]
    for _ in range(height - 2):
        root = root * root % MOD
        roots.append(root)

    for level in range(height - 1):
        width = size >> level
        half = width >> 1
        index = -1
        for block in range(1 << (level + 1)):
            offset = block << (height - level)
            for i in range(half):
                index += 1
                work[index] = (
                    work[offset + i]
                    * work[offset + half + i] % MOD
                )
        for i in range(size):
            work[size + i] = work[i] - 1

        transform_height = level + 1
        while transform_height:
            if transform_height == 1:
                half = 1 << (height - transform_height)
                transform_height -= 1
                irot = 1
                for block in range(1 << transform_height):
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        left = work[offset + i]
                        right = work[offset + half + i]
                        work[offset + i] = (
                            left + right
                        ) % MOD
                        work[offset + half + i] = (
                            (left - right) * irot % MOD
                        )
                    irot = (
                        irot
                        * _IRATE2[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
            else:
                half = 1 << (height - transform_height)
                transform_height -= 2
                irot = 1
                for block in range(1 << transform_height):
                    irot2 = irot * irot % MOD
                    irot3 = irot2 * irot % MOD
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        a0 = work[offset + i]
                        a1 = work[offset + half + i]
                        a2 = work[offset + half * 2 + i]
                        a3 = work[offset + half * 3 + i]
                        imag = (a2 - a3) * _IIMAG % MOD
                        work[offset + i] = (
                            a0 + a1 + a2 + a3
                        ) % MOD
                        work[offset + half + i] = (
                            (a0 - a1 + imag) * irot % MOD
                        )
                        work[offset + half * 2 + i] = (
                            (a0 + a1 - a2 - a3)
                            * irot2 % MOD
                        )
                        work[offset + half * 3 + i] = (
                            (a0 - a1 - imag) * irot3 % MOD
                        )
                    irot = (
                        irot
                        * _IRATE3[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )

        inverse_power = inverse_power * _INV2 % MOD
        root = roots.pop()
        block_count = 1 << (level + 1)
        block_width = size >> (level + 1)
        scale = inverse_power
        for block in range(block_count):
            offset = block << (
                height - level - 1
            ) | size
            for i in range(block_width):
                work[offset + i] = (
                    work[offset + i] * scale % MOD
                )
            scale = scale * root % MOD

        transform_height = 0
        while transform_height <= level:
            if transform_height == level:
                half = 1 << (
                    height - transform_height - 1
                )
                rot = 1
                for block in range(1 << transform_height):
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        left = work[offset + i]
                        right = (
                            work[offset + half + i] * rot
                        )
                        work[offset + i] = (
                            left + right
                        ) % MOD
                        work[offset + half + i] = (
                            left - right
                        ) % MOD
                    rot = (
                        rot
                        * _RATE2[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
                transform_height += 1
            else:
                half = 1 << (
                    height - transform_height - 2
                )
                rot = 1
                for block in range(1 << transform_height):
                    rot2 = rot * rot % MOD
                    rot3 = rot2 * rot % MOD
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        a0 = work[offset + i]
                        a1 = work[offset + half + i] * rot
                        a2 = (
                            work[offset + half * 2 + i]
                            * rot2
                        )
                        a3 = (
                            work[offset + half * 3 + i]
                            * rot3
                        )
                        imag = (a1 - a3) % MOD * _IMAG
                        work[offset + i] = (
                            a0 + a2 + a1 + a3
                        ) % MOD
                        work[offset + half + i] = (
                            a0 + a2 - a1 - a3
                        ) % MOD
                        work[offset + half * 2 + i] = (
                            a0 - a2 + imag
                        ) % MOD
                        work[offset + half * 3 + i] = (
                            a0 - a2 - imag
                        ) % MOD
                    rot = (
                        rot
                        * _RATE3[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
                transform_height += 2
        for i in range(size):
            work[size + i] -= 1
        buffers.append(work[:])

    scale = pow(
        2, (height * height - height) >> 1, MOD
    )
    root_polynomial = [
        (
            work[i << 1] * work[i << 1 | 1] % MOD
            - 1
        ) * scale % MOD
        for i in range(size)
    ]
    _butterfly_inv(root_polynomial)
    root_polynomial.append(
        scale * size % MOD
    )
    root_polynomial.reverse()
    return buffers, root_polynomial


def _multipoint_apply(n, buffers, inverse, polynomial):
    height = len(buffers)
    size = 1 << height
    degree = len(polynomial)
    values = _convolution(inverse, polynomial)
    values = values[degree - 1:degree - 1 + size]
    if len(values) < size:
        values += [0] * (size - len(values))
    _butterfly(values)
    result = array("i", [0] * size + values)

    root = 469870224
    for _ in range(22 - height):
        root = root * root % MOD
    for level in range(height - 1):
        work = buffers.pop()
        half = 1 << level
        block_count = size >> level
        for block in range(block_count):
            source = block << level | size
            target = block << (level + 1)
            for i in range(half):
                value = result[source + i]
                result[target + i] = (
                    value * work[target + half + i]
                    % MOD
                )
                result[target + half + i] = (
                    value * work[target + i] % MOD
                )

        transform_height = height - level - 1
        while transform_height:
            if transform_height == 1:
                half = 1 << (
                    height - transform_height
                )
                transform_height -= 1
                irot = 1
                for block in range(1 << transform_height):
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        left = result[offset + i]
                        right = result[offset + half + i]
                        result[offset + i] = (
                            left + right
                        ) % MOD
                        result[offset + half + i] = (
                            (left - right) * irot % MOD
                        )
                    irot = (
                        irot
                        * _IRATE2[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
            else:
                half = 1 << (
                    height - transform_height
                )
                transform_height -= 2
                irot = 1
                for block in range(1 << transform_height):
                    irot2 = irot * irot % MOD
                    irot3 = irot2 * irot % MOD
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        a0 = result[offset + i]
                        a1 = result[offset + half + i]
                        a2 = result[
                            offset + half * 2 + i
                        ]
                        a3 = result[
                            offset + half * 3 + i
                        ]
                        imag = (a2 - a3) * _IIMAG % MOD
                        result[offset + i] = (
                            a0 + a1 + a2 + a3
                        ) % MOD
                        result[offset + half + i] = (
                            (a0 - a1 + imag) * irot % MOD
                        )
                        result[offset + half * 2 + i] = (
                            (a0 + a1 - a2 - a3)
                            * irot2 % MOD
                        )
                        result[offset + half * 3 + i] = (
                            (a0 - a1 - imag) * irot3
                            % MOD
                        )
                    irot = (
                        irot
                        * _IRATE3[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )

        scale = 1
        root = root * root % MOD
        block_count = size >> (level + 1)
        block_width = 2 << level
        for block in range(block_count):
            offset = block << (level + 1) | size
            for i in range(block_width):
                result[offset + i] = (
                    result[offset + i] * scale % MOD
                )
            scale = scale * root % MOD

        transform_height = 0
        limit = height - level - 1
        while transform_height < limit:
            if transform_height == limit - 1:
                half = 1 << (
                    height - transform_height - 1
                )
                rot = 1
                for block in range(1 << transform_height):
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        left = result[offset + i]
                        right = (
                            result[offset + half + i] * rot
                        )
                        result[offset + i] = (
                            left + right
                        ) % MOD
                        result[offset + half + i] = (
                            left - right
                        ) % MOD
                    rot = (
                        rot
                        * _RATE2[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
                transform_height += 1
            else:
                half = 1 << (
                    height - transform_height - 2
                )
                rot = 1
                for block in range(1 << transform_height):
                    rot2 = rot * rot % MOD
                    rot3 = rot2 * rot % MOD
                    offset = (
                        block
                        << (height - transform_height)
                        | size
                    )
                    for i in range(half):
                        a0 = result[offset + i]
                        a1 = (
                            result[offset + half + i] * rot
                        )
                        a2 = (
                            result[offset + half * 2 + i]
                            * rot2
                        )
                        a3 = (
                            result[offset + half * 3 + i]
                            * rot3
                        )
                        imag = (a1 - a3) % MOD * _IMAG
                        result[offset + i] = (
                            a0 + a2 + a1 + a3
                        ) % MOD
                        result[offset + half + i] = (
                            a0 + a2 - a1 - a3
                        ) % MOD
                        result[offset + half * 2 + i] = (
                            a0 - a2 + imag
                        ) % MOD
                        result[offset + half * 3 + i] = (
                            a0 - a2 - imag
                        ) % MOD
                    rot = (
                        rot
                        * _RATE3[
                            (~block & -~block).bit_length()
                        ]
                        % MOD
                    )
                transform_height += 2
        for i in range(size):
            result[size + i] = (
                (result[i] << (height - level - 1))
                - result[size + i]
            ) % MOD

    work = buffers.pop()
    half = 1 << (height - 1)
    for i in range(half):
        left = result[size + i]
        right = result[size + half + i]
        result[size + i] = (
            left * work[half + i]
            - right * work[size + half + i]
        ) % MOD
        result[size + half + i] = (
            left * work[i]
            - right * work[size + i]
        ) % MOD
    return list(result[size:size + n])


def lagrange_interpolation(
    k: int, values: list[int], l: int = 0
) -> int:
    """Return f(k) modulo 998244353 given values[i] = f(l + i) for a polynomial of degree below len(values).

    Constraints:
        1 <= len(values) <= MOD and 0 <= values[i] < MOD.

    Time:
        O(len(values)).

    Space:
        O(1).
    """
    x = (k - l) % MOD
    d = len(values) - 1
    if x <= d:
        return values[x]
    result = values[0]
    product = factorial = 1
    for i in range(1, d + 1):
        product = product * (x - i + 1) % MOD
        factorial = factorial * (d - i + 1) % MOD
        result = (
            result * (i - x) % MOD * i
            + values[i] * product % MOD * factorial
        ) % MOD
    return result * _inv998(factorial * factorial % MOD) % MOD


def polynomial_interpolation(
    points: list[int],
    values: list[int],
) -> list[int]:
    """Interpolate a polynomial through the given points.

    The result has exactly len(points) coefficients. The points must be
    pairwise distinct. Neither input list is modified.

    Constraints:
        len(points) == len(values).
        Transform lengths are at most 2^23.

    Time:
        O(N log^2 N).

    Space:
        O(N log N).
    """
    n = len(points)
    if not n:
        return []
    size, tree = _build_product_tree(points)
    root = tree[1]
    derivative = [
        i * root[i] % MOD
        for i in range(1, len(root))
    ]
    denominators = multipoint_evaluation(
        derivative, points
    )

    prefix = [1] * (n + 1)
    for i in range(n):
        prefix[i + 1] = (
            prefix[i] * denominators[i] % MOD
        )
    inverse = _inv998(prefix[n])
    weights = [0] * size
    for i in range(n - 1, -1, -1):
        weights[i] = (
            values[i] * inverse % MOD * prefix[i] % MOD
        )
        inverse = inverse * denominators[i] % MOD

    current = [
        [weights[i]] if i < n else []
        for i in range(size)
    ]
    count = size >> 1
    while count:
        next_polynomials = [None] * count
        for i in range(count):
            node = count + i
            left = _convolution(
                current[i << 1], tree[node << 1 | 1]
            )
            right = _convolution(
                current[i << 1 | 1], tree[node << 1]
            )
            if len(left) < len(right):
                left += [0] * (len(right) - len(left))
            for j in range(len(right)):
                value = left[j] + right[j]
                if value >= MOD:
                    value -= MOD
                left[j] = value
            next_polynomials[i] = left
        current = next_polynomials
        count >>= 1
    result = current[0]
    if len(result) < n:
        result += [0] * (n - len(result))
    return result[:n]


def _multipoint_evaluation_geometric_nonzero(
    polynomial: list[int],
    first: int,
    ratio: int,
    count: int,
) -> list[int]:
    n = len(polynomial)
    inverse_ratio = _inv998(ratio)
    left = [0] * n
    first_power = 1
    inverse_triangle = 1
    inverse_power = 1
    for i in range(n):
        left[n - 1 - i] = (
            polynomial[i]
            * first_power % MOD
            * inverse_triangle % MOD
        )
        first_power = first_power * first % MOD
        inverse_triangle = (
            inverse_triangle * inverse_power % MOD
        )
        inverse_power = inverse_power * inverse_ratio % MOD

    right = [0] * (n + count - 1)
    triangle = 1
    ratio_power = 1
    for i in range(len(right)):
        right[i] = triangle
        triangle = triangle * ratio_power % MOD
        ratio_power = ratio_power * ratio % MOD
    if n <= 60:
        product = _convolution(left, right)
        inverse_triangle = 1
    else:
        size = 1 << (len(right) - 1).bit_length()
        left += [0] * (size - n)
        right += [0] * (size - len(right))
        _butterfly(left)
        _butterfly(right)
        for i in range(size):
            left[i] = left[i] * right[i] % MOD
        _butterfly_inv(left)
        product = left
        inverse_triangle = MOD - (MOD - 1) // size

    result = [0] * count
    inverse_power = 1
    for i in range(count):
        result[i] = (
            product[n - 1 + i]
            * inverse_triangle % MOD
        )
        inverse_triangle = (
            inverse_triangle * inverse_power % MOD
        )
        inverse_power = inverse_power * inverse_ratio % MOD
    return result


def multipoint_evaluation_geometric(
    polynomial: list[int],
    first: int,
    ratio: int,
    count: int,
) -> list[int]:
    """Evaluate a polynomial at first * ratio^i.

    The result contains the values for 0 <= i < count. The input list
    is not modified.

    Constraints:
        count >= 0.
        Required transform lengths are at most 2^23.

    Time:
        O((N + count) log(N + count)).

    Space:
        O(N + count).
    """
    if not count:
        return []
    if not polynomial:
        return [0] * count
    first %= MOD
    ratio %= MOD
    if not first:
        return [polynomial[0] % MOD] * count
    if count == 1 or ratio == 1:
        return [polynomial_eval(polynomial, first)] * count
    if not ratio:
        value = 0
        for coefficient in reversed(polynomial):
            value = (
                value * first + coefficient
            ) % MOD
        return [value] + [polynomial[0] % MOD] * (count - 1)
    return _multipoint_evaluation_geometric_nonzero(
        polynomial, first, ratio, count
    )


def polynomial_interpolation_geometric(
    values: list[int],
    first: int,
    ratio: int,
) -> list[int]:
    """Interpolate from values at first * ratio^i.

    The result has exactly len(values) coefficients. The interpolation
    points must be pairwise distinct. The input list is not modified.

    Constraints:
        first != 0 when len(values) >= 2.
        ratio != 0 when len(values) >= 2.
        first * ratio^i are pairwise distinct.
        Required transform lengths are at most 2^23.

    Time:
        O(N log N).

    Space:
        O(N).
    """
    n = len(values)
    if not n:
        return []
    if n == 1:
        return [values[0] % MOD]
    first %= MOD
    ratio %= MOD
    inverse_ratio = _inv998(ratio)

    ratio_powers = [1] * (n + 1)
    for i in range(1, n + 1):
        ratio_powers[i] = (
            ratio_powers[i - 1] * ratio % MOD
        )
    products = [1] * n
    for i in range(1, n):
        products[i] = (
            products[i - 1]
            * (1 - ratio_powers[i]) % MOD
        )

    first_constant = pow(first, n - 1, MOD)
    denominators = [0] * n
    ratio_exponent = 1
    ratio_step = pow(ratio, n - 2, MOD)
    sign = 1
    for i in range(n):
        denominators[i] = (
            first_constant
            * ratio_exponent % MOD
            * products[i] % MOD
            * products[n - 1 - i] % MOD
            * sign % MOD
        )
        ratio_exponent = (
            ratio_exponent * ratio_step % MOD
        )
        ratio_step = ratio_step * inverse_ratio % MOD
        sign = -sign

    prefix = [1] * (n + 1)
    for i in range(n):
        prefix[i + 1] = (
            prefix[i] * denominators[i] % MOD
        )
    inverse = _inv998(prefix[n])
    weights = [0] * n
    for i in range(n - 1, -1, -1):
        weights[i] = (
            values[i] * inverse % MOD * prefix[i] % MOD
        )
        inverse = inverse * denominators[i] % MOD

    power_sums = _multipoint_evaluation_geometric_nonzero(
        weights, 1, ratio, n
    )
    first_power = 1
    for i in range(n):
        power_sums[i] = (
            power_sums[i] * first_power % MOD
        )
        first_power = first_power * first % MOD

    inverse_products = [1] * n
    inverse_products[n - 1] = _inv998(products[n - 1])
    for i in range(n - 1, 0, -1):
        inverse_products[i - 1] = (
            inverse_products[i]
            * (1 - ratio_powers[i]) % MOD
        )

    product_polynomial = [0] * (n + 1)
    numerator_product = 1
    first_power = 1
    triangle = 1
    ratio_power = 1
    sign = 1
    for i in range(n + 1):
        if i and i < n:
            numerator_product = (
                numerator_product
                * (1 - ratio_powers[n - i + 1])
                % MOD
            )
            gaussian = (
                numerator_product
                * inverse_products[i] % MOD
            )
        else:
            gaussian = 1
        product_polynomial[n - i] = (
            first_power
            * triangle % MOD
            * gaussian % MOD
            * sign % MOD
        )
        first_power = first_power * first % MOD
        triangle = triangle * ratio_power % MOD
        ratio_power = ratio_power * ratio % MOD
        sign = -sign

    convolution = _convolution(
        product_polynomial[:0:-1], power_sums
    )
    return [
        convolution[n - 1 - i] % MOD
        for i in range(n)
    ]
def _ntt_doubling(a: list[int]) -> None:
    size = len(a)
    upper = a.copy()
    _butterfly_inv(upper)
    inverse = MOD - (MOD - 1) // size
    root = pow(3, (MOD - 1) // (size << 1), MOD)
    power = inverse
    for i in range(size):
        upper[i] = upper[i] * power % MOD
        power = power * root % MOD
    _butterfly(upper)
    a += upper


def _bostan_mori_convolution(
    numerator: list[int],
    denominator: list[int],
    k: int,
) -> int:
    p = [value % MOD for value in numerator]
    q = [value % MOD for value in denominator]
    while k:
        negative = q.copy()
        for i in range(1, len(negative), 2):
            negative[i] = MOD - negative[i]
        product_p = _convolution(p, negative)
        product_q = _convolution(q, negative)
        p = product_p[k & 1::2]
        q = product_q[::2]
        k >>= 1
    return p[0] * _inv998(q[0]) % MOD


def _bostan_mori_ntt(
    numerator: list[int],
    denominator: list[int],
    k: int,
) -> int:
    half = 1 << (len(denominator) - 1).bit_length()
    size = half << 1
    p = numerator.copy()
    p += [0] * (size - len(p))
    q = denominator.copy()
    q += [0] * (size - len(q))
    _butterfly(p, 1)
    _butterfly(q, 1)

    factors = [_INV2] * half
    root = pow(3, MOD - 1 - (MOD - 1) // size, MOD)
    step = half >> 1
    while step:
        for i in range(0, half, step << 1):
            factors[i + step] = factors[i] * root % MOD
        root = root * root % MOD
        step >>= 1
    next_p = [0] * half
    next_q = [0] * half
    while k:
        del next_p[half:]
        del next_q[half:]
        for i in range(half):
            next_q[i] = (
                q[i << 1] * q[i << 1 | 1] % MOD
            )
        if k & 1:
            for i, factor in enumerate(factors):
                next_p[i] = (
                    (
                        p[i << 1] * q[i << 1 | 1]
                        - p[i << 1 | 1] * q[i << 1]
                    ) % MOD
                    * factor % MOD
                )
        else:
            for i in range(half):
                next_p[i] = (
                    (
                        p[i << 1] * q[i << 1 | 1]
                        + p[i << 1 | 1] * q[i << 1]
                    ) % MOD
                    * _INV2 % MOD
                )
        p, next_p = next_p, p
        q, next_q = next_q, q
        k >>= 1
        if k < half:
            break
        _ntt_doubling(p)
        _ntt_doubling(q)

    _butterfly_inv(p)
    _butterfly_inv(q)
    inverse = MOD - (MOD - 1) // len(p)
    for i in range(len(p)):
        p[i] = p[i] * inverse % MOD
        q[i] = q[i] * inverse % MOD
    inverse_q = fps_inv(q, k + 1)
    result = 0
    for i in range(k + 1):
        result += p[i] * inverse_q[k - i]
        if i & 7 == 7:
            result %= MOD
    return result % MOD


def bostan_mori(
    numerator: list[int],
    denominator: list[int],
    k: int,
) -> int:
    """Return [x^k] numerator(x) / denominator(x).

    Inputs are not modified.

    Constraints:
        denominator[0] != 0.
        len(numerator) < len(denominator).
        k >= 0.
        Required transform lengths are at most 2^23.

    Time:
        O(N log N log k).

    Space:
        O(N).
    """
    if not numerator:
        return 0
    if not k:
        return numerator[0] * _inv998(denominator[0]) % MOD
    if k < len(denominator):
        inverse = fps_inv(denominator, k + 1)
        result = 0
        for i in range(min(len(numerator), k + 1)):
            result += numerator[i] * inverse[k - i]
            if i & 7 == 7:
                result %= MOD
        return result % MOD
    if len(denominator) <= 60:
        return _bostan_mori_convolution(
            numerator, denominator, k
        )
    return _bostan_mori_ntt(
        numerator, denominator, k
    )


def linear_recurrence_kth(
    initial: list[int],
    recurrence: list[int],
    k: int,
) -> int:
    """Return the k-th term of a linear recurrence.

    For d = len(recurrence), terms satisfy
    a[n] = sum(recurrence[i] * a[n - 1 - i]
    for i in range(d)). The first d terms are given by initial.

    Constraints:
        len(initial) >= len(recurrence) >= 1.
        k >= 0.
        Required transform lengths are at most 2^23.

    Time:
        O(D log D log k).

    Space:
        O(D).
    """
    degree = len(recurrence)
    if k < degree:
        return initial[k] % MOD
    denominator = [1] + [
        (-value) % MOD for value in recurrence
    ]
    numerator = _convolution(
        initial[:degree], denominator
    )[:degree]
    return bostan_mori(numerator, denominator, k)


def berlekamp_massey(sequence: list[int]) -> list[int]:
    """Return the minimum linear recurrence of a sequence prefix.

    The returned coefficients use the same order as
    linear_recurrence_kth. The empty or all-zero sequence returns [].

    Time:
        O(N^2).

    Space:
        O(N).
    """
    current = [1]
    previous = [1]
    degree = 0
    shift = 1
    inverse_discrepancy = 1
    for index, term in enumerate(sequence):
        discrepancy = term % MOD
        i = 1
        while i <= degree:
            discrepancy += (
                current[i] * sequence[index - i]
            )
            if i & 7 == 0:
                discrepancy %= MOD
            i += 1
        discrepancy %= MOD
        if not discrepancy:
            shift += 1
            continue

        if degree * 2 <= index:
            old = current.copy()
        factor = discrepancy * inverse_discrepancy % MOD
        required = len(previous) + shift
        if len(current) < required:
            current += [0] * (required - len(current))
        for i, value in enumerate(previous):
            current[i + shift] = (
                current[i + shift] - factor * value
            ) % MOD
        if degree * 2 <= index:
            degree = index + 1 - degree
            previous = old
            inverse_discrepancy = _inv998(discrepancy)
            shift = 1
        else:
            shift += 1
    return [
        (-current[i]) % MOD
        for i in range(1, degree + 1)
    ]


def linear_recurrence_kth_from_prefix(
    sequence: list[int],
    k: int,
) -> int:
    """Infer a recurrence and return its k-th term.

    A minimum recurrence consistent with sequence is obtained by
    Berlekamp--Massey. If k is inside the given prefix, sequence[k] is
    returned without constructing the recurrence.

    Constraints:
        k >= 0.
        Required transform lengths are at most 2^23.

    Time:
        O(N^2 + D log D log k), where D is the inferred order.

    Space:
        O(N + D).
    """
    if k < len(sequence):
        return sequence[k] % MOD
    recurrence = berlekamp_massey(sequence)
    if not recurrence:
        return 0
    return linear_recurrence_kth(
        sequence[:len(recurrence)],
        recurrence,
        k,
    )


def _monic(polynomial: list[int]) -> list[int]:
    polynomial = _trim([value % MOD for value in polynomial])
    if not polynomial:
        return []
    inverse = _inv998(polynomial[-1])
    return [value * inverse % MOD for value in polynomial]

def _pow_mod(base: list[int], exponent: int, modulus: list[int]) -> list[int]:
    result = [1]
    base = polynomial_mod(base, modulus)
    while exponent:
        if exponent & 1:
            result = polynomial_mod(polynomial_mul(result, base), modulus)
        exponent >>= 1
        if exponent:
            base = polynomial_mod(polynomial_mul(base, base), modulus)
    return result


def _equal_degree_factorization(
    polynomial: list[int],
    degree: int,
    rng,
) -> list[list[int]]:
    answer = []
    stack = [polynomial]
    exponent = (pow(MOD, degree) - 1) >> 1
    while stack:
        current = stack.pop()
        current_degree = len(current) - 1
        if current_degree == degree:
            answer.append(current)
            continue
        while True:
            random_polynomial = [
                rng.randrange(MOD) for _ in range(current_degree)
            ]
            split = polynomial_gcd(random_polynomial, current)
            if 1 < len(split) < len(current):
                break
            powered = polynomial_pow_mod(random_polynomial, exponent, current)
            split = polynomial_gcd(
                polynomial_sub(powered, [1]), current
            )
            if 1 < len(split) < len(current):
                break
        split = _monic(split)
        quotient = _monic(polynomial_div(current, split))
        stack.append(split)
        stack.append(quotient)
    return answer


def _factor_square_free(
    polynomial: list[int],
    rng,
) -> list[list[int]]:
    answer = []
    remaining = polynomial
    x_power = [0, 1]
    degree = 1
    while degree * 2 <= len(remaining) - 1:
        x_power = polynomial_pow_mod(x_power, MOD, remaining)
        difference = polynomial_sub(x_power, [0, 1])
        part = polynomial_gcd(difference, remaining)
        if len(part) > 1:
            part = _monic(part)
            answer.extend(_equal_degree_factorization(part, degree, rng))
            remaining = _monic(polynomial_div(remaining, part))
            if len(remaining) <= 1:
                break
            x_power = polynomial_mod(x_power, remaining)
        degree += 1
    if len(remaining) > 1:
        answer.append(_monic(remaining))
    return answer


def polynomial_factorization(
    polynomial: list[int],
) -> list[list[int]]:
    """Factor a polynomial over F_998244353 into monic irreducibles.

    Factors are returned with multiplicity and sorted by degree and
    coefficients. The leading scalar is discarded. The zero polynomial
    and nonzero constants have no polynomial factors and return ``[]``.

    Constraints:
        degree < 998244353.
        Required transform lengths are at most 2^23.

    Time:
        Randomized polynomial time; dominated by polynomial modular
        exponentiation and GCD.

    Space:
        O(N log(N + 1)), where N is the polynomial degree.
    """
    polynomial = _monic(polynomial)
    if len(polynomial) <= 1:
        return []
    derivative = fps_diff(polynomial)
    repeated = polynomial_gcd(polynomial, derivative)
    square_free = _monic(polynomial_div(polynomial, repeated))
    multiplicity = 1
    rng = random.Random(0xC0FFEE)
    answer = []
    while len(square_free) > 1:
        common = polynomial_gcd(square_free, repeated)
        exact = _monic(polynomial_div(square_free, common))
        if len(exact) > 1:
            factors = _factor_square_free(exact, rng)
            for factor in factors:
                answer.extend([factor] * multiplicity)
        square_free = _monic(common)
        repeated = _monic(polynomial_div(repeated, common))
        multiplicity += 1
    if len(repeated) > 1:
        raise ValueError("polynomial degree must be smaller than MOD")
    answer.sort(key=lambda factor: (len(factor), factor))
    return answer


def polynomial_roots(polynomial: list[int]) -> list[int]:
    """Return all distinct roots in F_998244353 in increasing order.

    The zero polynomial has every field element as a root and is outside
    the function's constraints. A nonzero constant returns an empty list.

    Constraints:
        polynomial is nonzero and its degree is smaller than MOD.
        Required transform lengths are at most 2^23.

    Time:
        Randomized polynomial time.

    Space:
        O(N log(N + 1)), where N is the polynomial degree.
    """
    polynomial = _monic(polynomial)
    if not polynomial:
        raise ValueError("the zero polynomial has all field elements as roots")
    if len(polynomial) == 1:
        return []
    linear_part = polynomial_gcd(
        polynomial_sub(polynomial_pow_mod([0, 1], MOD, polynomial), [0, 1]),
        polynomial,
    )
    stack = [_monic(linear_part)] if len(linear_part) > 1 else []
    roots = []
    rng = random.Random(0xBADC0DE)
    exponent = (MOD - 1) >> 1
    while stack:
        current = stack.pop()
        if len(current) == 2:
            roots.append(-current[0] % MOD)
            continue
        while True:
            shifted_x = [rng.randrange(MOD), 1]
            powered = polynomial_pow_mod(shifted_x, exponent, current)
            split = polynomial_gcd(
                polynomial_sub(powered, [1]), current
            )
            if 1 < len(split) < len(current):
                break
        split = _monic(split)
        stack.append(split)
        stack.append(_monic(polynomial_div(current, split)))
    roots.sort()
    return roots


def power_projection(
    f: list[int],
    g: list[int],
    n: int,
    count: int,
) -> list[int]:
    """Return [x**n] g(x) f(x)**k for 0 <= k < count.

    Constraints:
        n >= 0 and count >= 0; coefficients are in [0, MOD).
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N + M(count)), where N = n + 1.

    Space:
        O(N + count).
    """
    if not count:
        return []
    if not g:
        return [0] * count
    if count == 1:
        return [g[n] if n < len(g) else 0]
    if len(f) <= 1 or not n:
        value = g[n] if n < len(g) else 0
        ratio = f[0] if f else 0
        result = [0] * count
        for i in range(count):
            result[i] = value
            value = value * ratio % MOD
        return result
    width = 1 << n.bit_length()
    numerator = [0] * (width - 1 - n) + g[:n + 1]
    denominator = [1] + [0] * (width - 1)
    denominator += [(-value) % MOD for value in f[:n + 1]]
    while width > 1:
        stride = width << 1
        encoded_numerator = [0] * (
            ((len(numerator) + width - 1) // width) * stride
        )
        encoded_denominator = [0] * (
            ((len(denominator) + width - 1) // width) * stride
        )
        for i, value in enumerate(numerator):
            encoded_numerator[(i // width) * stride + i % width] = value
        for i, value in enumerate(denominator):
            encoded_denominator[(i // width) * stride + i % width] = value
        _trim(encoded_numerator)
        _trim(encoded_denominator)
        next_width = width >> 1
        numerator_size = len(encoded_numerator) + len(encoded_denominator) - 1
        denominator_size = len(encoded_denominator) * 2 - 1
        if min(len(encoded_numerator), len(encoded_denominator)) <= 60:
            reflected = encoded_denominator.copy()
            for i in range(1, len(reflected), 2):
                reflected[i] = (-reflected[i]) % MOD
            product_p = _convolution(encoded_numerator, reflected)
            product_q = _convolution(encoded_denominator, reflected)[::2]
            scale_p = scale_q = 1
        else:
            size = 1 << (max(numerator_size, denominator_size) - 1).bit_length()
            numerator_transform_size = 1 << (numerator_size - 1).bit_length()
            encoded_numerator += [0] * (numerator_transform_size - len(encoded_numerator))
            encoded_denominator += [0] * (size - len(encoded_denominator))
            _butterfly(encoded_numerator)
            _butterfly(encoded_denominator, 1)
            product_q = [
                encoded_denominator[i] * encoded_denominator[i + 1] % MOD
                for i in range(0, size, 2)
            ]
            for i in range(numerator_transform_size):
                encoded_numerator[i] = (
                    encoded_numerator[i] * encoded_denominator[i ^ 1] % MOD
                )
            product_p = encoded_numerator
            _butterfly_inv(product_p)
            _butterfly_inv(product_q)
            scale_p = MOD - (MOD - 1) // numerator_transform_size
            scale_q = MOD - (MOD - 1) // (size >> 1)
        rows = min(count, (max(0, numerator_size) + stride - 1) // stride)
        numerator = [0] * (rows * next_width)
        for row in range(rows):
            source = row * stride + 1
            target = row * next_width
            for i in range(next_width):
                index = source + (i << 1)
                if index < len(product_p):
                    numerator[target + i] = product_p[index] * scale_p % MOD
        rows = min(count, (denominator_size + stride - 1) // stride)
        denominator = [0] * (rows * next_width)
        for row in range(rows):
            source = row * width
            target = row * next_width
            for i in range(next_width):
                index = source + i
                if index < len(product_q):
                    denominator[target + i] = product_q[index] * scale_q % MOD
        _trim(numerator)
        _trim(denominator)
        width = next_width
    return fps_div(numerator, denominator, count)


def _newton_product_tree(points):
    size = 1 << len(points).bit_length()
    tree = [None] * size + [[1] for _ in range(size)]
    for i, point in enumerate(points):
        tree[size + i] = [(-point) % MOD, 1]
    tree[size + len(points)] = [0, 1]
    for node in range(size - 1, 1, -1):
        tree[node] = _convolution(tree[node << 1], tree[node << 1 | 1])
    return size, tree


def monomial_to_newton(
    a: list[int],
    points: list[int],
) -> list[int]:
    """Return coefficients c with a(x) = sum(c[k] prod(x-points[j], j<k)).

    The returned list has len(a) entries, including trailing zeros.

    Constraints:
        len(points) == max(len(a) - 1, 0); coefficients and points
        are in [0, MOD), and points may repeat.
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where N = len(a).

    Space:
        O(N log N).
    """
    n = len(a)
    if n <= 1:
        return a.copy()
    size, tree = _newton_product_tree(points)
    result = [0] * n
    stack = [(1, _trim(a.copy()))]
    while stack:
        node, polynomial = stack.pop()
        if not polynomial:
            continue
        if node >= size:
            result[node - size] = polynomial[0]
            continue
        quotient, remainder = polynomial_divmod(polynomial, tree[node << 1])
        stack.append((node << 1 | 1, quotient))
        stack.append((node << 1, remainder))
    return result


def newton_to_monomial(
    coefficients: list[int],
    points: list[int],
) -> list[int]:
    """Return sum(coefficients[k] prod(x-points[j], j<k)) in monomial basis.

    The returned list has len(coefficients) entries, including trailing zeros.

    Constraints:
        len(points) == max(len(coefficients) - 1, 0); coefficients
        and points are in [0, MOD), and points may repeat.
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where N = len(coefficients).

    Space:
        O(N log N).
    """
    n = len(coefficients)
    if n <= 1:
        return coefficients.copy()
    size, tree = _newton_product_tree(points)
    values = [[] for _ in range(size << 1)]
    for i, value in enumerate(coefficients):
        if value:
            values[size + i] = [value]
    for node in range(size - 1, 0, -1):
        values[node] = _polynomial_add_raw(
            values[node << 1],
            _convolution(tree[node << 1], values[node << 1 | 1]),
        )
        values[node << 1] = values[node << 1 | 1] = None
    result = values[1]
    return result + [0] * (n - len(result))


def polynomial_extgcd(
    a: list[int],
    b: list[int],
) -> tuple[list[int], list[int], list[int]]:
    """Return (d, s, t) with a*s + b*t = d, the monic gcd of a and b.

    All outputs are normalized; two zero inputs return ([], [], []).

    Constraints:
        Coefficients are in [0, MOD).
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where N = max(len(a), len(b)).

    Space:
        O(N log N).
    """
    a = _trim(a.copy())
    b = _trim(b.copy())
    if not a and not b:
        return [], [], []
    swapped = len(a) < len(b)
    if swapped:
        a, b = b, a
    gcd, matrix = _full_gcd_transform(a, b)
    inverse = _inv998(gcd[-1])
    gcd = [value * inverse % MOD for value in gcd]
    s = [value * inverse % MOD for value in matrix[0]]
    t = [value * inverse % MOD for value in matrix[1]]
    if swapped:
        s, t = t, s
    return gcd, s, t


def polynomial_pow_mod(
    a: list[int],
    exponent: int,
    modulus: list[int],
) -> list[int]:
    """Return the normalized remainder of a(x)**exponent modulo modulus(x).

    Constraints:
        exponent >= 0; modulus has positive degree.
        Coefficients are in [0, MOD).
        Required transform lengths are at most 2^23.

    Time:
        O(M(A) + M(D) log(exponent + 1)), where A = len(a)
        and D is the degree of modulus.

    Space:
        O(A + D).
    """
    if not exponent:
        return [1]
    modulus = _trim(modulus.copy())
    degree = len(modulus) - 1
    if degree <= 60:
        return _pow_mod(a, exponent, modulus)
    base = polynomial_mod(a, modulus)
    if exponent == 1 or not base:
        return base
    if len(base) == 1:
        return [pow(base[0], exponent, MOD)]
    inverse = fps_inv(modulus[::-1], degree - 1)
    low_modulus = _trim(modulus[:degree])

    def reduce(polynomial):
        quotient_size = len(polynomial) - degree
        if quotient_size <= 0:
            return _trim(polynomial)
        quotient = _convolution(
            polynomial[-quotient_size:][::-1], inverse[:quotient_size]
        )[:quotient_size][::-1]
        correction = _convolution(quotient, low_modulus)
        remainder = polynomial[:degree]
        for i in range(min(degree, len(correction))):
            remainder[i] = (remainder[i] - correction[i]) % MOD
        return _trim(remainder)

    result = base
    for bit in range(exponent.bit_length() - 2, -1, -1):
        result = reduce(_convolution(result, result))
        if exponent >> bit & 1:
            result = reduce(_convolution(result, base))
    return result


def _half_gcd_with_steps(a, b):
    degree = len(a) - 1
    middle = (degree + 1) >> 1
    if not b or len(b) - 1 < middle:
        return ([1], [], [], [1]), []
    if degree <= 128:
        matrix = ([1], [], [], [1])
        steps = []
        while b and len(b) - 1 >= middle:
            quotient, remainder = polynomial_divmod(a, b)
            steps.append((len(a) - 1, len(b) - 1, b[-1], len(remainder) - 1))
            m00, m01, m10, m11 = matrix
            matrix = (
                m10, m11,
                _polynomial_sub_raw(m00, _convolution(quotient, m10)),
                _polynomial_sub_raw(m01, _convolution(quotient, m11)),
            )
            a, b = b, remainder
        return matrix, steps
    first, steps = _half_gcd_with_steps(a[middle:], b[middle:])
    c, d = _matrix_apply(first, a, b)
    steps = [(da + middle, db + middle, lead, dr + middle)
             for da, db, lead, dr in steps]
    if steps:
        da, db, lead, _ = steps[-1]
        steps[-1] = da, db, lead, len(d) - 1
    if not d or len(d) - 1 < middle:
        return first, steps
    quotient, remainder = polynomial_divmod(c, d)
    steps.append((len(c) - 1, len(d) - 1, d[-1], len(remainder) - 1))
    step = ([], [1], [1], [(-value) % MOD for value in quotient])
    c, d = d, remainder
    shift = (middle << 1) - (len(d) - 1)
    second, tail = _half_gcd_with_steps(c[shift:], d[shift:])
    steps.extend((da + shift, db + shift, lead, dr + shift)
                 for da, db, lead, dr in tail)
    return _matrix_mul(second, _matrix_mul(step, first)), steps


def polynomial_resultant(
    a: list[int],
    b: list[int],
) -> int:
    """Return Res(a, b) = leading(a)**degree(b) * prod(b(r), a(r)=0).

    Roots are counted with multiplicity; a zero input returns zero.

    Constraints:
        Coefficients are in [0, MOD).
        Required transform lengths are at most 2^23.

    Time:
        O(M(N) log N), where N = max(len(a), len(b)).

    Space:
        O(N log N).
    """
    a = _trim(a.copy())
    b = _trim(b.copy())
    if not a or not b:
        return 0
    result = 1
    if len(a) < len(b):
        if (len(a) - 1) & (len(b) - 1) & 1:
            result = MOD - 1
        a, b = b, a
    while len(b) > 1:
        if len(a) > 129 and (len(b) - 1) * 2 > len(a) - 1:
            matrix, steps = _half_gcd_with_steps(a, b)
            a, b = _matrix_apply(matrix, a, b)
            if not b:
                return 0
            da, db, lead, _ = steps[-1]
            steps[-1] = da, db, lead, len(b) - 1
            for da, db, lead, dr in steps:
                result = result * pow(lead, da - dr, MOD) % MOD
                if da & db & 1:
                    result = (-result) % MOD
        else:
            remainder = polynomial_mod(a, b)
            if not remainder:
                return 0
            result = result * pow(b[-1], len(a) - len(remainder), MOD) % MOD
            if (len(a) - 1) & (len(b) - 1) & 1:
                result = (-result) % MOD
            a, b = b, remainder
    return result * pow(b[0], len(a) - 1, MOD) % MOD


def _check_fps_window(lo, hi, precision):
    if not 0 <= lo <= hi <= precision:
        raise ValueError("FPS window requires 0 <= lo <= hi <= precision")


def _window_ntt_size(left_length, right_length, lo, hi):
    length = max(left_length, right_length, hi, left_length + right_length - 1 - lo)
    return 1 << (length - 1).bit_length()


def _fps_product_window(left, right, lo, hi):
    a, start_a = left
    b, start_b = right
    origin = start_a + start_b
    start = max(lo, origin)
    stop = min(hi, origin + len(a) + len(b) - 1)
    if not a or not b or start >= stop:
        return [], min(start, hi)
    end = stop - origin
    square = a is b
    a = a[:end] if len(a) > end else a
    b = a if square else b[:end] if len(b) > end else b
    begin = start - origin
    if min(len(a), len(b)) <= 60:
        if not begin or 2 * (end - begin) >= len(a) + len(b) - 1:
            return _convolution(a, b)[begin:end], start
        size = 0
    else:
        size = _window_ntt_size(len(a), len(b), begin, end)
    if (end - begin) * min(len(a), len(b)) <= max(3600, size * size.bit_length()):
        result = []
        for degree in range(begin, end):
            value = 0
            first = max(0, degree - len(b) + 1)
            last = min(len(a), degree + 1)
            for i in range(first, last):
                value += a[i] * b[degree - i]
                if i & 7 == 7:
                    value %= MOD
            result.append(value % MOD)
        return result, start
    if not size or size >= len(a) + len(b) - 1:
        return _convolution(a, b)[begin:end], start
    x = a + [0] * (size - len(a))
    _butterfly(x)
    if a is b:
        for i in range(size):
            x[i] = x[i] * x[i] % MOD
    else:
        y = b + [0] * (size - len(b))
        _butterfly(y)
        for i in range(size):
            x[i] = x[i] * y[i] % MOD
    _butterfly_inv(x)
    inverse = MOD - (MOD - 1) // size
    return [x[i] * inverse % MOD for i in range(begin, end)], start


class FPS:
    """Represent coefficients modulo 998244353 known through degree deg - 1.
    Coefficients omitted within that range are zero, and operations that
    return a series produce an independent result.
    Arithmetic converts coefficient lists at the precision of the FPS operand.

    Constraints:
        Required NTT lengths are at most 2^23.
        List operands contain coefficients in [0, 998244353).

    Time:
        See each operation.

    Space:
        O(min(len(coeffs), deg)) for construction.
    """

    __slots__ = ("_coeffs", "_deg", "_lo")

    def __init__(self, coeffs: list[int], deg: int = -1) -> None:
        """Copy the coefficients below degree deg, in increasing degree order.
        Use len(coeffs) as the precision when deg is -1.

        Constraints:
            deg >= 0 or deg == -1; 0 <= coeffs[i] < 998244353.

        Time:
            O(min(len(coeffs), deg)).

        Space:
            O(min(len(coeffs), deg)).
        """
        if deg == -1:
            deg = len(coeffs)
        self._coeffs = coeffs[:deg]
        self._deg = deg
        self._lo = 0

    @staticmethod
    def _from_coeffs(coeffs, deg) -> "FPS":
        result = object.__new__(FPS)
        result._coeffs = coeffs
        result._deg = deg
        result._lo = 0
        return result

    def _with_coeffs(self, coeffs, deg, lo):
        if isinstance(self, FPSWindow):
            return FPSWindow._from_window(coeffs, deg, lo)
        if lo and coeffs:
            coeffs = [0] * lo + coeffs
        return FPS._from_coeffs(coeffs, deg)

    def _segment(self, lo, hi):
        start = max(lo, self._lo)
        left = start - self._lo
        right = hi - self._lo
        if right <= left or len(self._coeffs) <= left:
            return [], min(start, hi)
        if not left and right >= len(self._coeffs):
            return self._coeffs, start
        return self._coeffs[left:right], start

    def coef(self, n: int) -> int:
        """Return the coefficient of x**n.

        Constraints:
            0 <= n < deg; raises IndexError otherwise.

        Time:
            O(1).

        Space:
            O(1).
        """
        if not 0 <= n < self._deg:
            raise IndexError("FPS coefficient index is outside the known precision")
        i = n - self._lo
        return self._coeffs[i] if 0 <= i < len(self._coeffs) else 0

    def window(self, lo: int, hi: int) -> "FPSWindow":
        """Keep degrees in [lo, hi), setting lower coefficients to zero.
        Return an independent FPSWindow with precision hi.

        Constraints:
            0 <= lo <= hi <= deg.

        Time:
            O(1 + K), where K is the number of copied coefficients.

        Space:
            O(K).
        """
        _check_fps_window(lo, hi, self._deg)
        coeffs, start = self._segment(lo, hi)
        if coeffs is self._coeffs:
            coeffs = coeffs.copy()
        return FPSWindow._from_window(coeffs, hi, start)

    def mul_window(self, other, lo: int, hi: int) -> "FPSWindow":
        """Return the product with other projected to degrees [lo, hi) as an FPSWindow.

        Constraints:
            other is an FPS, coefficient list, or integer.
            0 <= lo <= hi <= the common precision.

        Time:
            O(L log(L + 1) + 1), where L is the sum of the stored input lengths.

        Space:
            O(L + 1).
        """
        left, right = self._window_parts(other, lo, hi)
        coeffs, start = _fps_product_window(left, right, lo, hi)
        return FPSWindow._from_window(coeffs, hi, start)

    def _window_parts(self, other, lo, hi):
        limit = min(self._deg, other._deg) if isinstance(other, FPS) else self._deg
        _check_fps_window(lo, hi, limit)
        left = self._segment(0, hi)
        if other is self:
            right = left
        elif isinstance(other, FPS):
            right = other._segment(0, hi)
        elif isinstance(other, list):
            right = other[:hi], 0
        elif isinstance(other, int):
            right = ([other % MOD] if hi and other % MOD else []), 0
        else:
            raise TypeError("FPS operand must be a series, coefficient list, or integer")
        return left, right

    @property
    def deg(self) -> int:
        """Return the number of known coefficients.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self._deg

    def __len__(self) -> int:
        """Return the number of known coefficients.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self._deg

    @overload
    def __getitem__(self, i: int) -> int: ...

    @overload
    def __getitem__(self, i: slice) -> "FPS": ...

    def __getitem__(self, i: int | slice) -> "int | FPS":
        """Return the coefficient of x**i, or an independent copy for [:].

        Constraints:
            An integer index satisfies 0 <= i < deg; the only slice is [:].

        Time:
            O(1) for an index; O(N) for [:], where N is the stored length.

        Space:
            O(1) for an index; O(N) for [:].
        """
        if isinstance(i, slice):
            if i == slice(None):
                return self.copy()
            raise TypeError("FPS supports only the full slice [:]")
        return self.coef(i)

    def __setitem__(self, i: int, value: int) -> None:
        """Set the coefficient of x**i to value modulo 998244353 at the same precision.

        Constraints:
            0 <= i < deg; value is an integer.

        Time:
            O(1) for a stored coefficient or zero; amortized O(i + 1 - N)
            when extending past the N stored coefficients.

        Space:
            O(1) if the stored length stays the same; otherwise i + 1 - N
            coefficients are added.
        """
        if not 0 <= i < self._deg:
            raise IndexError("FPS coefficient index is outside the known precision")
        value %= MOD
        coeffs = self._coeffs
        size = len(coeffs)
        if not coeffs and isinstance(self, FPSWindow):
            if value:
                self._lo = i
                coeffs.append(value)
            return
        i -= self._lo
        if i < 0:
            if value:
                self._coeffs = [value] + [0] * (-i - 1) + coeffs
                self._lo += i
        elif i < size:
            coeffs[i] = value
        elif value:
            coeffs.extend([0] * (i - size))
            coeffs.append(value)

    def copy(self):
        """Return an independent copy of the series at the same precision.

        Constraints:
            No additional constraints.

        Time:
            O(N), where N is the number of stored coefficients.

        Space:
            O(N).
        """
        return self._with_coeffs(self._coeffs.copy(), self._deg, self._lo)

    def to_list(self) -> list[int]:
        """Return a new list of all deg known coefficients, including trailing zeros.

        Constraints:
            No additional constraints.

        Time:
            O(deg).

        Space:
            O(deg).
        """
        coeffs = [0] * self._lo + self._coeffs if self._lo else self._coeffs.copy()
        coeffs += [0] * (self._deg - len(coeffs))
        return coeffs

    def __str__(self) -> str:
        """Return the string form of to_list(), including trailing zeros.

        Constraints:
            No additional constraints.

        Time:
            O(deg + 1).

        Space:
            O(deg + 1).
        """
        return str(self.to_list())

    def __repr__(self) -> str:
        """Return a constructor expression containing the coefficients and precision.
        Omit trailing zero coefficients from the expression.

        Constraints:
            No additional constraints.

        Time:
            O(N + 1), where N is the number of stored coefficients.

        Space:
            O(N + 1).
        """
        size = len(self._coeffs)
        while size and not self._coeffs[size - 1]:
            size -= 1
        return f"FPS({self._coeffs[:size]!r}, deg={self._deg})"

    def __eq__(self, other):
        """Compare precision and all known coefficients with another FPS.

        Constraints:
            Missing coefficients within the precision are treated as zero.

        Time:
            O(N + M + 1) for the stored lengths N and M.

        Space:
            O(1).
        """
        if not isinstance(other, FPS):
            return NotImplemented
        if self._deg != other._deg:
            return False
        left, right = self._coeffs, other._coeffs
        if self._lo != other._lo:
            if self._lo > other._lo:
                left, right = right, left
            skipped = abs(self._lo - other._lo)
            for i in range(min(skipped, len(left))):
                if left[i]:
                    return False
            for i, value in enumerate(right):
                index = i + skipped
                if value != (left[index] if index < len(left) else 0):
                    return False
            return all(not left[i] for i in range(skipped + len(right), len(left)))
        if len(left) == len(right):
            return left == right
        if len(left) < len(right):
            left, right = right, left
        for i, value in enumerate(right):
            if left[i] != value:
                return False
        for i in range(len(right), len(left)):
            if left[i]:
                return False
        return True

    def _prefix(self, deg):
        if self._lo:
            coeffs, start = self._segment(0, deg)
            return [0] * start + coeffs if coeffs else []
        return self._coeffs[:deg] if len(self._coeffs) > deg else self._coeffs

    def _window_sum(self, other, sign, reflected=False):
        precision = min(self._deg, other._deg) if isinstance(other, FPS) else self._deg
        left, right = self._window_parts(other, 0, precision)
        if reflected:
            left, right = right, left
        offsets = [start for coeffs, start in (left, right) if coeffs]
        start = min(offsets, default=precision)
        left_coeffs, left_start = left
        right_coeffs, right_start = right
        if left_coeffs and left_start > start:
            left_coeffs = [0] * (left_start - start) + left_coeffs
        if right_coeffs and right_start > start:
            right_coeffs = [0] * (right_start - start) + right_coeffs
        operation = fps_add if sign == 1 else fps_sub
        return FPSWindow._from_window(operation(left_coeffs, right_coeffs), precision, start)

    def truncate(self, deg: int):
        """Return an independent series with only the coefficients below degree deg known.

        Constraints:
            0 <= deg <= self.deg.

        Time:
            O(min(N, deg)), where N is the number of stored coefficients.

        Space:
            O(min(N, deg)).
        """
        if not 0 <= deg <= self._deg:
            raise ValueError("FPS truncate requires a precision between 0 and deg")
        return self._with_coeffs(self._coeffs[:max(0, deg - self._lo)], deg, min(self._lo, deg))

    def _parts(self, other, deg=None):
        is_fps = isinstance(other, FPS)
        limit = min(self._deg, other._deg) if is_fps else self._deg
        if deg is None:
            deg = limit
        elif not 0 <= deg <= limit:
            raise ValueError("FPS result precision is outside the common precision")
        if is_fps:
            left = self._prefix(deg)
            return left, left if other is self else other._prefix(deg), deg
        if isinstance(other, list):
            right = FPS(other, deg)._coeffs
        elif isinstance(other, int):
            right = [other % MOD] if deg else []
        else:
            return None
        return self._prefix(deg), right, deg

    def __add__(self, other):
        """Return self plus a series, coefficient list, or integer at their common precision.

        Constraints:
            An integer represents a constant at self.deg precision.

        Time:
            O(k) for result precision k.

        Space:
            O(k).
        """
        if isinstance(other, (FPS, list, int)) and (self._lo or getattr(other, "_lo", 0)):
            return self._window_sum(other, 1)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        left, right, deg = parts
        return self._from_coeffs(fps_add(left, right), deg)

    __radd__ = __add__

    def __sub__(self, other):
        """Return self minus a series, coefficient list, or integer at their common precision.

        Constraints:
            An integer represents a constant at self.deg precision.

        Time:
            O(k) for result precision k.

        Space:
            O(k).
        """
        if isinstance(other, (FPS, list, int)) and (self._lo or getattr(other, "_lo", 0)):
            return self._window_sum(other, -1)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        left, right, deg = parts
        return self._from_coeffs(fps_sub(left, right), deg)

    def __rsub__(self, other):
        """Return other minus self at their common precision.

        Constraints:
            other follows the class's arithmetic operand rules.

        Time:
            O(k) for result precision k.

        Space:
            O(k).
        """
        if isinstance(other, (FPS, list, int)) and (self._lo or getattr(other, "_lo", 0)):
            return self._window_sum(other, -1, reflected=True)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        right, left, deg = parts
        return self._from_coeffs(fps_sub(left, right), deg)

    def __neg__(self):
        """Return the negated series at the same precision.

        Constraints:
            No additional constraints.

        Time:
            O(deg).

        Space:
            O(deg).
        """
        return self._with_coeffs(fps_neg(self._coeffs), self._deg, self._lo)

    def _scale(self, scale):
        coeffs = [value * scale % MOD for value in self._coeffs] if scale else []
        return self._with_coeffs(coeffs, self._deg, self._lo)

    def __mul__(self, other):
        """Return self times a series, coefficient list, or integer at their common precision.

        Constraints:
            An integer represents a constant at self.deg precision.

        Time:
            O(k log(k + 1)) for result precision k; O(k) for an integer.

        Space:
            O(k).
        """
        if isinstance(other, int):
            return self._scale(other % MOD)
        if isinstance(other, (FPS, list)) and (self._lo or getattr(other, "_lo", 0)):
            precision = min(self._deg, other._deg) if isinstance(other, FPS) else self._deg
            return self.mul_window(other, 0, precision)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        return self._product(*parts)

    __rmul__ = __mul__

    def mul(self, other, deg: int):
        """Return the product with other modulo x**deg.
        Both operands are cut to the requested precision before multiplication.

        Constraints:
            other is an FPS, coefficient list, or integer.
            0 <= deg <= the common precision of the operands.

        Time:
            O(deg log(deg + 1) + 1).

        Space:
            O(deg + 1).
        """
        if self._lo or getattr(other, "_lo", 0):
            return self.mul_window(other, 0, deg)
        parts = self._parts(other, deg)
        if parts is None:
            raise TypeError("FPS multiplication requires a series, coefficient list, or integer")
        return self._product(*parts)

    @staticmethod
    def _product(left, right, deg):
        result = _convolution(left, right)
        if len(result) > deg:
            del result[deg:]
        return FPS._from_coeffs(result, deg)

    @staticmethod
    def _quotient(numerator, denominator, deg):
        if not deg:
            return FPS._from_coeffs([], 0)
        if not denominator or not denominator[0]:
            raise ValueError("FPS division requires a nonzero denominator constant term")
        if not numerator:
            return FPS._from_coeffs([], deg)
        if len(denominator) == 1:
            result = fps_div(numerator, denominator, len(numerator))
        else:
            result = fps_div(numerator, denominator, deg)
        return FPS._from_coeffs(result, deg)

    def _window_quotient(self, other, reflected):
        precision = min(self._deg, other._deg) if isinstance(other, FPS) else self._deg
        numerator, denominator = self._window_parts(other, 0, precision)
        if reflected:
            numerator, denominator = denominator, numerator
        coeffs, start = numerator
        divisor, divisor_start = denominator
        if precision and (divisor_start or not divisor or not divisor[0]):
            raise ValueError("FPS division requires a nonzero denominator constant term")
        if not coeffs:
            return FPSWindow._from_window([], precision, start)
        length = precision - start
        result = self._quotient(coeffs, divisor[:length], length)
        return FPSWindow._from_window(result._coeffs, precision, start)

    def __truediv__(self, other):
        """Return self divided by a series, coefficient list, or integer at their common precision.

        Constraints:
            For positive result precision k, the divisor has nonzero constant term.

        Time:
            O(k log(k + 1)); O(k + log(MOD)) for an integer.

        Space:
            O(k).
        """
        if isinstance(other, (FPS, list, int)) and (self._lo or getattr(other, "_lo", 0)):
            return self._window_quotient(other, reflected=False)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        numerator, denominator, deg = parts
        return self._quotient(numerator, denominator, deg)

    def __rtruediv__(self, other):
        """Return other divided by self at their common precision.

        Constraints:
            self has nonzero constant term at positive result precision k.

        Time:
            O(k log(k + 1)).

        Space:
            O(k).
        """
        if isinstance(other, (FPS, list, int)) and (self._lo or getattr(other, "_lo", 0)):
            return self._window_quotient(other, reflected=True)
        parts = self._parts(other)
        if parts is None:
            return NotImplemented
        denominator, numerator, deg = parts
        return self._quotient(numerator, denominator, deg)

    def __pow__(self, exponent: int):
        """Raise the series to exponent at the same precision.

        Constraints:
            exponent is a nonnegative integer.

        Time:
            O(deg log(deg + 1) + log(exponent + 1)).

        Space:
            O(deg).
        """
        if self._lo:
            shift = min(self._lo * exponent, self._deg)
            if shift == self._deg:
                return FPSWindow._from_window([], self._deg, shift)
            return FPSWindow._from_window(
                fps_pow(self._coeffs, exponent, self._deg - shift), self._deg, shift,
            )
        return self._from_coeffs(fps_pow(self._coeffs, exponent, self._deg), self._deg)

    def diff(self):
        """Return the derivative with precision max(deg - 1, 0).

        Constraints:
            No additional constraints.

        Time:
            O(deg).

        Space:
            O(deg).
        """
        deg = max(self._deg - 1, 0)
        if self._lo:
            coeffs = [i * value % MOD for i, value in enumerate(self._coeffs, self._lo)]
            return FPSWindow._from_window(coeffs, deg, self._lo - 1)
        return self._from_coeffs(fps_diff(self._coeffs), deg)

    def integral(self):
        """Return the antiderivative with constant term zero and precision deg + 1.

        Constraints:
            deg < 998244353.

        Time:
            O(N + 1), where N is the number of stored coefficients.

        Space:
            O(N + 1).
        """
        if self._lo:
            if self._coeffs:
                start = self._lo + 1
                products = [1]
                for denominator in range(start, start + len(self._coeffs)):
                    products.append(products[-1] * denominator % MOD)
                inverse = pow(products.pop(), -1, MOD)
                for i in range(len(products) - 1, -1, -1):
                    products[i] = self._coeffs[i] * products[i] * inverse % MOD
                    inverse = inverse * (start + i) % MOD
            else:
                products = []
            return FPSWindow._from_window(products, self._deg + 1, self._lo + 1)
        return self._from_coeffs(fps_integral(self._coeffs), self._deg + 1)

    def valuation(self) -> int:
        """Return the first nonzero coefficient's degree, or deg if all known terms vanish.

        Constraints:
            No additional constraints.

        Time:
            O(N + 1), where N is the number of stored coefficients.

        Space:
            O(1).
        """
        for i, value in enumerate(self._coeffs, self._lo):
            if value:
                return i
        return self._deg

    def shift(self, amount: int):
        """Shift coefficient indices by amount and discard negative indices.
        The result has precision max(deg + amount, 0).

        Constraints:
            amount is an integer.

        Time:
            O(deg + max(amount, 0)).

        Space:
            O(deg + max(amount, 0)).
        """
        if isinstance(self, FPSWindow):
            start = self._lo + amount
            return FPSWindow._from_window(
                self._coeffs[max(-start, 0):], max(self._deg + amount, 0), max(start, 0),
            )
        if amount <= 0:
            coeffs = self._coeffs[-amount:]
        elif self._coeffs:
            coeffs = [0] * amount + self._coeffs
        else:
            coeffs = []
        return self._from_coeffs(coeffs, max(self._deg + amount, 0))

    def __lshift__(self, k: int):
        """Multiply the series by x**k, increasing the precision by k.

        Constraints:
            k is a nonnegative integer.

        Time:
            O(k + N), where N is the number of stored coefficients.

        Space:
            O(k + N).
        """
        if not isinstance(k, int):
            return NotImplemented
        if k < 0:
            raise ValueError("negative shift count")
        return self.shift(k)

    def __rshift__(self, k: int):
        """Multiply by x**(-k) and discard negative-degree terms.
        The result has precision max(deg - k, 0).

        Constraints:
            k is a nonnegative integer.

        Time:
            O(1 + max(N - k, 0)), where N is the number of stored coefficients.

        Space:
            O(1 + max(N - k, 0)).
        """
        if not isinstance(k, int):
            return NotImplemented
        if k < 0:
            raise ValueError("negative shift count")
        return self.shift(-k)

    def ogf_to_egf(self, converter=None):
        """Divide the coefficient of x**i by i!, preserving the precision.
        Pass a GeneratingFunction converter to reuse its factorial tables.

        Constraints:
            deg <= 998244353.

        Time:
            O(N) with cached tables, where N is the number of stored
            coefficients; O(K + log(MOD)) when extending to K entries.

        Space:
            O(N) for the result and O(K) for newly allocated tables.
        """
        if converter is None:
            converter = GeneratingFunction()
        if self._lo:
            converter._extend(self._lo + len(self._coeffs) - 1 if self._coeffs else -1)
            table = converter._ifac
            coeffs = [value * table[i] % MOD for i, value in enumerate(self._coeffs, self._lo)]
            return FPSWindow._from_window(coeffs, self._deg, self._lo)
        return self._from_coeffs(converter.ogf_to_egf(self._coeffs), self._deg)

    def egf_to_ogf(self, converter=None):
        """Multiply the ordinary coefficient of x**i by i!, preserving precision.
        Pass a GeneratingFunction converter to reuse its factorial tables.

        Constraints:
            deg <= 998244353.

        Time:
            O(N) with cached tables, where N is the number of stored
            coefficients; O(K + log(MOD)) when extending to K entries.

        Space:
            O(N) for the result and O(K) for newly allocated tables.
        """
        if converter is None:
            converter = GeneratingFunction()
        if self._lo:
            converter._extend(self._lo + len(self._coeffs) - 1 if self._coeffs else -1)
            table = converter._fac
            coeffs = [value * table[i] % MOD for i, value in enumerate(self._coeffs, self._lo)]
            return FPSWindow._from_window(coeffs, self._deg, self._lo)
        return self._from_coeffs(converter.egf_to_ogf(self._coeffs), self._deg)

    def inv(self):
        """Return the multiplicative inverse at the same precision.

        Constraints:
            If deg > 0, the constant term is nonzero.

        Time:
            O(deg log(deg + 1)).

        Space:
            O(deg).
        """
        coeffs = self._coeffs
        if self._deg and (self._lo or not coeffs or not coeffs[0]):
            raise ValueError("FPS inverse requires a nonzero constant term")
        if len(coeffs) == 1:
            inverse = fps_inv(coeffs, 1)
        else:
            inverse = fps_inv(coeffs, self._deg)
        return self._from_coeffs(inverse, self._deg)

    def log(self):
        """Return the formal logarithm at the same precision.

        Constraints:
            If deg > 0, the constant term is 1.

        Time:
            O(deg log(deg + 1)).

        Space:
            O(deg).
        """
        if self._deg and (self._lo or not self._coeffs or self._coeffs[0] != 1):
            raise ValueError("FPS logarithm requires constant term 1")
        return self._from_coeffs(fps_log(self._coeffs, self._deg), self._deg)

    def exp(self):
        """Return the formal exponential at the same precision.

        Constraints:
            If deg > 0, the constant term is zero.

        Time:
            O(deg log(deg + 1)).

        Space:
            O(deg).
        """
        coeffs = self._prefix(self._deg)
        if coeffs and coeffs[0]:
            raise ValueError("FPS exponential requires constant term 0")
        return self._from_coeffs(fps_exp(coeffs, self._deg), self._deg)

    def sqrt(self):
        """Return the square root with the smaller leading residue, or None if none exists.
        A first nonzero term of degree 2t gives precision deg - t; a zero
        prefix gives a zero prefix of precision ceil(deg / 2).

        Constraints:
            Required NTT lengths are at most 2^23.

        Time:
            O(deg log(deg + 1) + 1).

        Space:
            O(deg + 1).
        """
        leading = self.valuation()
        if leading == self._deg:
            return self._from_coeffs([], (self._deg + 1) // 2)
        if leading & 1:
            return None
        index = leading - self._lo
        coeffs = self._coeffs[index:] if index else self._coeffs
        root = fps_sqrt(coeffs, self._deg - leading)
        if root is None:
            return None
        shift = leading // 2
        return self._with_coeffs(root, self._deg - shift, shift)

    def compose(self, other):
        """Return self(other(x)) at the common precision of the operands.

        Constraints:
            other is an FPS, coefficient list, or integer with constant term
            zero at positive result precision k.

        Time:
            O(k log(k + 1)**2 + 1).

        Space:
            O(k log(k + 1) + 1).
        """
        parts = self._parts(other)
        if parts is None:
            raise TypeError("FPS composition requires a series, coefficient list, or integer")
        outer, inner, deg = parts
        if inner and inner[0]:
            raise ValueError("FPS composition requires inner constant term 0")
        return self._from_coeffs(fps_compose(outer, inner, deg), deg)

    def compositional_inverse(self):
        """Return the compositional inverse at the same precision.

        Constraints:
            The constant term is zero if deg > 0 and the linear term is
            nonzero if deg > 1.

        Time:
            O(deg log(deg + 1)**2).

        Space:
            O(deg log(deg + 1)).
        """
        coeffs = self._prefix(self._deg)
        if coeffs and coeffs[0]:
            raise ValueError("FPS compositional inverse requires constant term 0")
        if self._deg > 1 and (len(coeffs) < 2 or not coeffs[1]):
            raise ValueError("FPS compositional inverse requires a nonzero linear term")
        inverse = fps_compositional_inverse(coeffs, self._deg)
        return self._from_coeffs(inverse, self._deg)

    @staticmethod
    def newton(evaluate, y0: int, deg: int) -> "FPS":
        """Solve F(x, Y) = 0 with Y[0] = y0 to precision deg.
        evaluate(y) receives an FPS at the current precision k and returns
        the residual and the derivative with respect to Y as two FPS values.

        Constraints:
            0 <= deg <= 2^23; F admits a formal Taylor expansion in Y.
            F(0, y0) = 0 and the derivative at (0, y0) is nonzero.
            Both callback results have precision at least k.

        Time:
            O(deg log(deg + 1) + sum(E(k))) for callback time E(k),
            with k doubling from 2 and capped at deg.

        Space:
            O(deg + max(S(k))) for callback workspace S(k).
        """
        def evaluate_coeffs(coeffs, precision):
            value, derivative = evaluate(FPS(coeffs, precision))
            if min(value._deg, derivative._deg) < precision:
                raise ValueError("FPS Newton callback returned insufficient precision")
            if not derivative.coef(0):
                raise ValueError("FPS Newton callback derivative has zero constant term")
            return value._prefix(precision), derivative._prefix(precision)

        return FPS._from_coeffs(fps_newton(evaluate_coeffs, y0, deg), deg)


class FPSWindow(FPS):
    """Represent an FPS through degree hi - 1, with degrees below lo zero
    and coeffs[i] stored at degree lo + i.
    """

    __slots__ = ()

    def __init__(self, coeffs: list[int], lo: int, hi: int):
        """Copy coefficients starting at degree lo, stopping before hi.

        Constraints:
            0 <= lo <= hi; coefficients are in [0, 998244353).

        Time:
            O(K), where K is the number of copied coefficients.

        Space:
            O(K).
        """
        _check_fps_window(lo, hi, hi)
        self._coeffs = coeffs[:hi - lo]
        self._lo = lo
        self._deg = hi

    @staticmethod
    def _from_window(coeffs, hi, lo) -> "FPSWindow":
        result = object.__new__(FPSWindow)
        result._coeffs = coeffs
        result._lo = lo
        result._deg = hi
        return result

    @property
    def lo(self) -> int:
        """Return the first stored degree; all lower coefficients are zero.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self._lo

    @property
    def hi(self) -> int:
        """Return the exclusive precision bound, the same as deg.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self._deg

    def __repr__(self):
        """Return a constructor expression with the stored coefficients and bounds.

        Constraints:
            No additional constraints.

        Time:
            O(K + 1) for K stored coefficients.

        Space:
            O(K + 1).
        """
        return f"FPSWindow({self._coeffs!r}, lo={self._lo}, hi={self._deg})"


def _matrix_window_ntt(left, right, lo, hi, stop, origin_left, origin_right, size):
    def transform(matrix, origin):
        transformed = []
        for row in matrix:
            values = []
            for coeffs, start in row:
                if coeffs:
                    shift = start - origin
                    poly = [0] * shift + coeffs
                    poly += [0] * (size - len(poly))
                    _butterfly(poly)
                    values.append(poly)
                else:
                    values.append(None)
            transformed.append(values)
        return transformed

    transformed_left = transform(left, origin_left)
    transformed_right = transformed_left if left is right else transform(right, origin_right)
    transposed_right = list(zip(*transformed_right))
    origin = origin_left + origin_right
    start = max(lo, origin)
    end = stop - origin
    inverse = MOD - (MOD - 1) // size
    result = []
    for row in transformed_left:
        output = []
        for column in transposed_right:
            pairs = [(a, b) for a, b in zip(row, column) if a is not None and b is not None]
            if not pairs:
                output.append(FPSWindow._from_window([], hi, start))
                continue
            if len(pairs) == 3:
                (a, x), (b, y), (c, z) = pairs
                values = [(a[i] * x[i] + b[i] * y[i] + c[i] * z[i]) % MOD for i in range(size)]
            else:
                a, b = pairs[0]
                values = [a[i] * b[i] % MOD for i in range(size)]
                for a, b in pairs[1:]:
                    for i in range(size):
                        values[i] = (values[i] + a[i] * b[i]) % MOD
            _butterfly_inv(values)
            coeffs = [values[i] * inverse % MOD for i in range(start - origin, end)]
            output.append(FPSWindow._from_window(_trim(coeffs), hi, start))
        result.append(output)
    return result


def _matrix_window_product(left, right, lo, hi):
    def prepare(matrix):
        prepared = []
        for row in matrix:
            entries = []
            for entry in row:
                coeffs, start = entry._segment(0, hi)
                end = len(coeffs)
                while end and not coeffs[end - 1]:
                    end -= 1
                entries.append((coeffs if end == len(coeffs) else coeffs[:end], start))
            prepared.append(entries)
        return prepared

    a = prepare(left)
    b = a if left is right else prepare(right)
    nonzero_a = [part for row in a for part in row if part[0]]
    nonzero_b = nonzero_a if a is b else [part for row in b for part in row if part[0]]
    origin_a = min((start for _, start in nonzero_a), default=hi)
    origin_b = min((start for _, start in nonzero_b), default=hi)
    origin = origin_a + origin_b
    columns = len(right[0])
    if lo == hi or origin >= hi:
        return [[FPSWindow._from_window([], hi, lo) for _ in range(columns)] for _ in a]

    length_a = max(start + len(coeffs) - origin_a for coeffs, start in nonzero_a)
    length_b = max(start + len(coeffs) - origin_b for coeffs, start in nonzero_b)
    full_end = min(hi, origin + length_a + length_b - 1)
    start = max(lo, origin)
    if start >= full_end:
        return [[FPSWindow._from_window([], hi, lo) for _ in range(columns)] for _ in a]
    size = _window_ntt_size(length_a, length_b, start - origin, full_end - origin)
    transposed = list(zip(*b))
    pairs = 0
    separate_work = 0
    for row in a:
        for column in transposed:
            for (x, start_x), (y, start_y) in zip(row, column):
                if min(len(x), len(y)) > 60:
                    offset = start_x + start_y
                    width = min(hi, offset + len(x) + len(y) - 1) - max(lo, offset)
                    if width > 0:
                        pairs += 1
                        length = _window_ntt_size(len(x), len(y), max(0, lo - offset), min(hi - offset, len(x) + len(y) - 1))
                        separate_work += min(3 * length * length.bit_length(), width * min(len(x), len(y)))
    transforms = len(nonzero_a) + (len(nonzero_b) if a is not b else 0) + len(a) * columns
    if (pairs and size <= 1 << 23
            and separate_work >= (transforms + pairs // 4) * size * size.bit_length()):
        return _matrix_window_ntt(a, b, lo, hi, full_end, origin_a, origin_b, size)

    result = []
    for row in a:
        output = []
        for column in transposed:
            terms = []
            for x, y in zip(row, column):
                term, offset = _fps_product_window(x, y, lo, hi)
                if term:
                    terms.append((term, offset))
            start = min((offset for _, offset in terms), default=lo)
            end = max((offset + len(term) for term, offset in terms), default=start)
            coeffs = [0] * (end - start)
            for term, offset in terms:
                for i, value in enumerate(term, offset - start):
                    coeffs[i] += value
            output.append(FPSWindow._from_window(_trim([value % MOD for value in coeffs]), hi, start))
        result.append(output)
    return result


class FPSMatrix:
    """Store a nonempty rectangular matrix of FPS values at a common precision."""

    __slots__ = ("_rows", "_deg")

    def __init__(self, rows: Sequence[Sequence[FPS | list[int] | int]], deg: int = -1):
        """Copy FPS entries, coefficient lists, or integer constants at precision deg.
        Lists and integers represent polynomials with zero coefficients above their stored length.
        By default use the least FPS precision, or the longest polynomial length without FPS entries.

        Constraints:
            rows is a nonempty rectangular sequence with at least one column.
            List coefficients are in [0, 998244353).
            deg is -1 or nonnegative and at most the precision of any FPS entry.

        Time:
            O(R C + S) for R rows, C columns, and S stored coefficients.

        Space:
            O(R C + S).
        """
        if deg == -1:
            deg = min(
                (entry.deg for row in rows for entry in row if isinstance(entry, FPS)),
                default=-1,
            )
            if deg == -1:
                deg = max(1 if isinstance(entry, int) else len(entry) for row in rows for entry in row)
        self._rows = []
        for row in rows:
            entries = []
            for entry in row:
                if isinstance(entry, FPS):
                    entries.append(entry.truncate(deg))
                elif isinstance(entry, int):
                    entries.append(FPS([entry % MOD], deg))
                else:
                    entries.append(FPS(entry, deg))
            self._rows.append(entries)
        self._deg = deg

    @staticmethod
    def _from_rows(rows, deg) -> "FPSMatrix":
        result = object.__new__(FPSMatrix)
        result._rows = rows
        result._deg = deg
        return result

    @property
    def deg(self) -> int:
        """Return the exclusive precision bound of all entries.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self._deg

    @property
    def shape(self) -> tuple[int, int]:
        """Return the numbers of rows and columns.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        return len(self._rows), len(self._rows[0])

    def __getitem__(self, index: tuple[int, int]) -> FPS:
        """Return the FPS at the pair (row, column); coefficient edits affect the matrix.

        Constraints:
            Indices are zero-based and within the matrix dimensions.

        Time:
            O(1).

        Space:
            O(1).
        """
        i, j = index
        return self._rows[i][j]

    def coef(self, n: int) -> list[list[int]]:
        """Return the matrix of coefficients of x**n.

        Constraints:
            0 <= n < deg; raises IndexError otherwise.

        Time:
            O(R C) for R rows and C columns.

        Space:
            O(R C).
        """
        return [[entry.coef(n) for entry in row] for row in self._rows]

    def copy(self) -> "FPSMatrix":
        """Return an independent copy of the matrix.

        Constraints:
            No additional constraints.

        Time:
            O(R C + S) for R rows, C columns, and S stored coefficients.

        Space:
            O(R C + S).
        """
        return FPSMatrix(self._rows)

    def window(self, lo: int, hi: int) -> "FPSMatrix":
        """Project each entry to degrees [lo, hi) at precision hi.

        Constraints:
            0 <= lo <= hi <= deg.

        Time:
            O(R C + S) for R rows, C columns, and S copied coefficients.

        Space:
            O(R C + S).
        """
        return self._from_rows([[entry.window(lo, hi) for entry in row] for row in self._rows], hi)

    def __matmul__(self, other: "FPSMatrix") -> "FPSMatrix":
        """Return the matrix product at the common precision of both matrices.

        Constraints:
            other is an FPSMatrix and the inner dimensions agree.

        Time:
            See matmul_window.

        Space:
            See matmul_window.
        """
        if not isinstance(other, FPSMatrix):
            return NotImplemented
        return self.matmul_window(other, 0, min(self._deg, other._deg))

    def matmul_window(self, other: "FPSMatrix", lo: int, hi: int) -> "FPSMatrix":
        """Return the matrix product projected to degrees [lo, hi) in each entry.

        Constraints:
            other is an FPSMatrix with a matching inner dimension K.
            0 <= lo <= hi <= the common precision; NTT lengths are at most 2^23.

        Time:
            O(R K C hi log(hi + 1) + R K C), for an R x K by K x C product.

        Space:
            O((R K + K C + R C) (hi + 1)) including the result.
        """
        if self.shape[1] != other.shape[0]:
            raise ValueError("FPSMatrix inner dimensions must agree")
        _check_fps_window(lo, hi, min(self._deg, other._deg))
        return self._from_rows(_matrix_window_product(self._rows, other._rows, lo, hi), hi)


def _partial_fraction_values(points, p):
    n = len(points)
    short = len(p) <= 16
    values = None
    if n <= (512 if short else 256):
        denominators = [1] * n
        for i in range(n):
            x = points[i]
            value = 1
            for j in range(i):
                delta = x - points[j]
                value = value * delta % MOD
                denominators[j] = denominators[j] * -delta % MOD
            denominators[i] = value
        scale = 1
    else:
        buffers, root = _multipoint_tree(points)
        inverse = fps_inv(root, n)
        inverse.reverse()
        scale = root[0]
        derivative = [(n - i) * root[i] % MOD for i in range(n - 1, -1, -1)]
        if not short:
            numerator = [0] * (n - len(p)) + p[::-1]
            values = _multipoint_apply(n, buffers.copy(), inverse, numerator)
        denominators = _multipoint_apply(n, buffers, inverse, derivative)

    if values is None:
        values = [0] * n
        shift = n - len(p)
        for i in range(n):
            x = points[i]
            value = 0
            for c in p:
                value = (value * x + c) % MOD
            values[i] = value * _pow998(x, shift) % MOD

    prefix = [1] * n
    product = 1
    for i in range(n):
        prefix[i] = product
        product = product * denominators[i] % MOD
    reciprocal = _inv998(product) * scale % MOD
    for i in range(n - 1, -1, -1):
        values[i] = values[i] * prefix[i] % MOD * reciprocal % MOD
        reciprocal = reciprocal * denominators[i] % MOD
    return values


class PartialFraction:
    """Represent P(x) / prod(1 - A[i]*x) modulo 998244353.

    Constraints:
        N = len(A) >= 1. The A[i] are distinct and nonzero modulo 998244353.
        deg(P) < N. Required NTT lengths are at most 2^23.

    Time:
        See each operation.

    Space:
        O(N) retained.
    """

    __slots__ = ("_points", "_coefficients")

    def __init__(self, A: list[int], P: list[int] | int = 1) -> None:
        """Build F(x) = P(x) / prod(1 - A[i]*x).
        P is a constant or a coefficient list in increasing degree order.

        Constraints:
            A and P satisfy the class constraints.

        Time:
            O(N log^2(N + 1)).

        Space:
            O(N log(N + 1)) during construction.
        """
        self._points = [x % MOD for x in A]
        p = _trim([P % MOD] if isinstance(P, int) else [c % MOD for c in P])
        self._coefficients = (
            _partial_fraction_values(self._points, p) if p else [0] * len(A)
        )

    def coefficients(self) -> list[int]:
        """Return a copy of C in input order such that F(x) = sum(C[i] / (1 - A[i]*x)).

        Constraints:
            No additional constraints.

        Time:
            O(N).

        Space:
            O(N).
        """
        return self._coefficients.copy()

    def calc_kth(self, k: int) -> int:
        """Return the coefficient of x**k, or zero for negative k.

        Constraints:
            k is an integer.

        Time:
            O(N log(min(abs(k), MOD) + 2)).

        Space:
            O(1).
        """
        if k < 0:
            return 0
        k %= MOD - 1
        total = 0
        for x, c in zip(self._points, self._coefficients):
            total += c * _pow998(x, k) % MOD
        return total % MOD

    __getitem__ = calc_kth

    def calc_sparse(self, terms: list[tuple[int, int]], queries: list[int]) -> list[int]:
        """Return coefficients of B(x)*F(x) at the requested degrees in query order.
        Each (degree, coefficient) in terms contributes one term of B; duplicates add.

        Constraints:
            Term degrees are nonnegative. Negative queries give zero.

        Time:
            O(S log(S + 1) + N S log(min(M, MOD) + 2)) for S terms and
            queries in total and maximum absolute degree M.

        Space:
            O(S).
        """
        result = [0] * len(queries)
        if not queries or not terms:
            return result
        limit = max(queries)
        events = []
        for s, b in terms:
            if s <= limit:
                b %= MOD
                if b:
                    events.append((s, -1, b))
        if not events:
            return result
        events.extend((k, i, 0) for i, k in enumerate(queries) if k >= 0)
        events.sort()
        last = 0
        for j, (k, index, b) in enumerate(events):
            events[j] = ((k - last) % (MOD - 1), index, b)
            last = k
        for x, c in zip(self._points, self._coefficients):
            if not c:
                continue
            value = 0
            for gap, index, b in events:
                if gap and value:
                    value = value * _pow998(x, gap) % MOD
                if index < 0:
                    value += b
                    if value >= MOD:
                        value -= MOD
                else:
                    result[index] = (result[index] + c * value) % MOD
        return result


class BostanMori:
    """Represent an exact rational Laurent series modulo 998244353.
    Arithmetic accepts another BostanMori, a polynomial coefficient list, or an integer.

    Constraints:
        Denominators are nonzero polynomials modulo 998244353.
        Required NTT lengths are at most 2^23.

    Time:
        See each operation.

    Space:
        O(N) for N stored numerator and denominator coefficients in total.
    """

    __slots__ = ("_numerator", "_denominator", "_offset")
    _ONE = [1]

    def __init__(self, numerator: list[int] | int, denominator: list[int] | int = 1) -> None:
        """Store numerator and denominator as polynomials with coefficients in increasing degree order.
        Integers represent constants, and all coefficients are reduced modulo 998244353.

        Constraints:
            The denominator is a nonzero polynomial modulo 998244353.

        Time:
            O(N + 1) for N input coefficients in total.

        Space:
            O(N + 1).
        """
        denominator = self._coefficients(denominator)
        if not denominator:
            raise ValueError("BostanMori requires a nonzero denominator")
        denominator_order = self._order(denominator)
        self._denominator = denominator[denominator_order:] if denominator_order else denominator
        numerator, self._offset = self._normalize(self._coefficients(numerator), -denominator_order)
        self._numerator = numerator

    @staticmethod
    def _coefficients(value):
        if isinstance(value, int):
            value %= MOD
            return [value] if value else []
        return _trim([coefficient % MOD for coefficient in value])

    @staticmethod
    def _order(coeffs):
        order = 0
        while not coeffs[order]:
            order += 1
        return order

    @staticmethod
    def _normalize(numerator, offset):
        if not numerator:
            return numerator, 0
        if numerator[0]:
            return numerator, offset
        order = BostanMori._order(numerator)
        return numerator[order:], offset + order

    @staticmethod
    def _from_parts(numerator, denominator, offset=0):
        result = object.__new__(BostanMori)
        result._numerator, result._offset = BostanMori._normalize(numerator, offset)
        result._denominator = denominator
        return result

    def copy(self):
        """Return a separate BostanMori representing the same rational function.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1) additional.
        """
        return self._from_parts(self._numerator, self._denominator, self._offset)

    def __getitem__(self, k: int | slice):
        """Return the coefficient of x**k, or a copy for the full slice [:].

        Constraints:
            The only slice is [:]. Negative indices refer to negative degrees.

        Time:
            See calc_kth for an integer index; O(1) for [:].

        Space:
            See calc_kth for an integer index; O(1) additional for [:].
        """
        if isinstance(k, slice):
            if k == slice(None):
                return self.copy()
            raise TypeError("BostanMori supports only the full slice [:]")
        if not isinstance(k, int):
            raise TypeError("BostanMori coefficient index must be an integer")
        return self.calc_kth(k)

    def __setitem__(self, k: int, value: int) -> None:
        """Replace the coefficient of x**k with value modulo 998244353.

        Constraints:
            k and value are integers.

        Time:
            Time of calc_kth(k) plus O(P + Q + D), where D is the gap from
            k to the current lowest degree, or zero for a zero function.

        Space:
            O(P + Q + D) for numerator length P and denominator length Q.
        """
        if not isinstance(k, int):
            raise TypeError("BostanMori coefficient index must be an integer")
        delta = (value - self.calc_kth(k)) % MOD
        if delta:
            numerator, denominator = self._numerator, self._denominator
            offset = min(k, self._offset) if numerator else k
            index = k - offset
            updated = [0] * (self._offset - offset) + numerator if numerator else []
            updated += [0] * (index + len(denominator) - len(updated))
            for i, coefficient in enumerate(denominator, index):
                updated[i] = (updated[i] + delta * coefficient) % MOD
            self._numerator, self._offset = self._normalize(_trim(updated), offset)

    def __eq__(self, other):
        """Compare the rational function with another BostanMori.

        Constraints:
            Required NTT lengths are at most 2^23.

        Time:
            O(N log(N + 1)) for N coefficients across the operands.

        Space:
            O(N) additional.
        """
        if not isinstance(other, BostanMori):
            return NotImplemented
        if self._offset != other._offset:
            return False
        left, right = self._numerator, other._numerator
        if not left or not right or self._denominator == other._denominator:
            return left == right
        return self._multiply(left, other._denominator) == self._multiply(right, self._denominator)

    def __repr__(self) -> str:
        """Return a constructor expression for the stored numerator and denominator.

        Constraints:
            No additional constraints.

        Time:
            O(N) for N stored coefficients.

        Space:
            O(N).
        """
        result = f"BostanMori({self._numerator!r}, {self._denominator!r})"
        if self._offset:
            return f"{result}.shift({self._offset})"
        return result

    @staticmethod
    def _coerce(other):
        if isinstance(other, BostanMori):
            return other
        if isinstance(other, (int, list)):
            return BostanMori._from_parts(BostanMori._coefficients(other), BostanMori._ONE)
        return NotImplemented

    @staticmethod
    def _multiply(left, right):
        if left == BostanMori._ONE:
            return right
        if right == BostanMori._ONE:
            return left
        return polynomial_mul(left, right)

    def _sum(self, other, combine):
        other = self._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        if not other._numerator:
            return self.copy()
        if not self._numerator:
            return other.copy() if combine is polynomial_add else -other
        left_denominator = self._denominator
        right_denominator = other._denominator
        left, right = self._numerator, other._numerator
        if left_denominator == right_denominator:
            denominator = left_denominator
        else:
            left = self._multiply(left, right_denominator)
            right = self._multiply(right, left_denominator)
            denominator = self._multiply(left_denominator, right_denominator)
        left_offset, right_offset = self._offset, other._offset
        offset = min(left_offset, right_offset)
        if left_offset > offset:
            left = [0] * (left_offset - offset) + left
        elif right_offset > offset:
            right = [0] * (right_offset - offset) + right
        return self._from_parts(combine(left, right), denominator, offset)

    def __add__(self, other):
        """Return the rational function self + other.

        Constraints:
            other follows the class's operand rules.

        Time:
            O(N log(N + 1) + D) for N coefficients across the operands and
            a gap D between their lowest degrees when both are nonzero.

        Space:
            O(N + D).
        """
        return self._sum(other, polynomial_add)

    __radd__ = __add__

    def __sub__(self, other):
        """Return the rational function self - other.

        Constraints:
            other follows the class's operand rules.

        Time:
            O(N log(N + 1) + D) for N coefficients across the operands and
            a gap D between their lowest degrees when both are nonzero.

        Space:
            O(N + D).
        """
        return self._sum(other, polynomial_sub)

    def __rsub__(self, other):
        """Return the rational function other - self.

        Constraints:
            other follows the class's operand rules.

        Time:
            O(N log(N + 1) + D) for N coefficients across the operands and
            a gap D between their lowest degrees when both are nonzero.

        Space:
            O(N + D).
        """
        other = self._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return other - self

    def __neg__(self):
        """Return the rational function -self.

        Constraints:
            No additional constraints.

        Time:
            O(N + 1) for numerator length N.

        Space:
            O(N + 1) additional.
        """
        return self._from_parts(fps_neg(self._numerator), self._denominator, self._offset)

    def __mul__(self, other):
        """Return the rational function self * other.

        Constraints:
            other follows the class's operand rules.

        Time:
            O(N log(N + 1)) for N coefficients across the operands.

        Space:
            O(N).
        """
        other = self._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        numerator = self._multiply(self._numerator, other._numerator)
        denominator = self._multiply(self._denominator, other._denominator)
        return self._from_parts(numerator, denominator, self._offset + other._offset)

    __rmul__ = __mul__

    def __truediv__(self, other):
        """Return the rational function self / other.

        Constraints:
            other follows the class's operand rules and is nonzero.

        Time:
            O(N log(N + 1)) for N coefficients across the operands.

        Space:
            O(N).
        """
        other = self._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        if not other._numerator:
            raise ValueError("BostanMori division requires a nonzero divisor")
        offset = self._offset - other._offset
        if self._denominator == other._denominator:
            return self._from_parts(self._numerator, other._numerator, offset)
        numerator = self._multiply(self._numerator, other._denominator)
        denominator = self._multiply(self._denominator, other._numerator)
        return self._from_parts(numerator, denominator, offset)

    def __rtruediv__(self, other):
        """Return the rational function other / self.

        Constraints:
            other follows the class's operand rules and self is nonzero.

        Time:
            O(N log(N + 1)) for N coefficients across the operands.

        Space:
            O(N).
        """
        other = self._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return other / self

    def __pow__(self, exponent: int):
        """Return the rational function raised to exponent.

        Constraints:
            exponent is a nonnegative integer.

        Time:
            O(N log(N + 1) + log(exponent + 1)) for N coefficients in the result.

        Space:
            O(N) additional.
        """
        if not isinstance(exponent, int):
            return NotImplemented
        if exponent < 0:
            raise ValueError("BostanMori exponent must be nonnegative")
        if exponent == 0:
            return self._from_parts(self._ONE, self._ONE)
        if exponent == 1:
            return self.copy()
        if not self._numerator:
            return self._from_parts([], self._ONE)
        return self._from_parts(
            self._polynomial_power(self._numerator, exponent),
            self._polynomial_power(self._denominator, exponent),
            self._offset * exponent,
        )

    @staticmethod
    def _polynomial_power(coeffs, exponent):
        if len(coeffs) == 1:
            return [pow(coeffs[0], exponent, MOD)]
        result = coeffs
        for bit in range(exponent.bit_length() - 2, -1, -1):
            result = polynomial_mul(result, result)
            if exponent >> bit & 1:
                result = polynomial_mul(result, coeffs)
        return result

    def inv(self):
        """Return the multiplicative inverse of the rational function.

        Constraints:
            The rational function is nonzero.

        Time:
            O(1).

        Space:
            O(1) additional.
        """
        if not self._numerator:
            raise ValueError("BostanMori inverse requires a nonzero function")
        return self._from_parts(self._denominator, self._numerator, -self._offset)

    def shift(self, amount: int):
        """Multiply the rational function by x**amount.

        Constraints:
            amount is an integer.

        Time:
            O(1).

        Space:
            O(1) additional.
        """
        if not isinstance(amount, int):
            raise TypeError("BostanMori shift amount must be an integer")
        return self._from_parts(self._numerator, self._denominator, self._offset + amount)

    def __lshift__(self, k: int):
        """Return the rational function multiplied by x**k.

        Constraints:
            k is a nonnegative integer.

        Time:
            O(1).

        Space:
            O(1) additional.
        """
        if not isinstance(k, int):
            return NotImplemented
        if k < 0:
            raise ValueError("negative shift count")
        return self.shift(k)

    def __rshift__(self, k: int):
        """Return the rational function divided by x**k, retaining negative degrees.

        Constraints:
            k is a nonnegative integer.

        Time:
            O(1).

        Space:
            O(1) additional.
        """
        if not isinstance(k, int):
            return NotImplemented
        if k < 0:
            raise ValueError("negative shift count")
        return self.shift(-k)

    def calc_kth(self, k: int) -> int:
        """Return the coefficient of x**k modulo 998244353 in the stored rational function.

        Constraints:
            k is an integer and may be negative.

        Time:
            O(N log(N + 1) log(d + 2)) for N stored coefficients in total
            and d the distance from k to the lowest nonzero degree when k is at least that degree.
            O(1) below the lowest degree or for a monomial denominator with the modulus fixed.

        Space:
            O(N) additional.
        """
        numerator, denominator = self._numerator, self._denominator
        k -= self._offset
        if not numerator or k < 0:
            return 0
        if len(denominator) == 1 or k == 0:
            if k >= len(numerator):
                return 0
            coefficient = numerator[k]
            return coefficient * _inv998(denominator[0]) % MOD
        if len(numerator) >= len(denominator):
            if len(numerator) > k + 1:
                numerator = numerator[:k + 1]
            if len(numerator) >= len(denominator):
                numerator = polynomial_mod(numerator, denominator)
        return bostan_mori(numerator, denominator, k)


class GeneratingFunction:
    """Convert coefficient arrays modulo 998244353, retaining factorial tables.

    Constraints:
        Every input has length at most 998244353.

    Time:
        O(1) construction; see the conversion methods.

    Space:
        O(M), where M is the largest input length, with O(1) initial space.
    """

    def __init__(self) -> None:
        """Create an empty conversion cache modulo 998244353.

        Constraints:
            No additional constraints.

        Time:
            O(1).

        Space:
            O(1).
        """
        self._fac = [1]
        self._ifac = [1]

    def _extend(self, n):
        fac = self._fac
        now = len(fac)
        if now > n:
            return
        mod = 998244353
        n = min(mod - 1, max(n, 2 * now - 1))
        fac.extend([1] * (n + 1 - now))
        ifac = self._ifac
        ifac.extend([1] * (n + 1 - now))
        block = (n + 1 - now) >> 2
        end = now + 4 * block
        a = fac[now - 1]
        b = c = d = 1
        for i in range(now, now + block):
            a = a * i % mod
            b = b * (i + block) % mod
            c = c * (i + 2 * block) % mod
            d = d * (i + 3 * block) % mod
            fac[i] = a
            fac[i + block] = b
            fac[i + 2 * block] = c
            fac[i + 3 * block] = d
        ab = a * b % mod
        abc = ab * c % mod
        value = abc * d % mod
        for i in range(end, n + 1):
            value = value * i % mod
            fac[i] = value
        inv_d = pow(value, -1, mod)
        for i in range(n, end - 1, -1):
            ifac[i] = inv_d
            inv_d = inv_d * i % mod
        inv_c = inv_d * d % mod
        inv_b = inv_c * c % mod
        inv_a = inv_b * b % mod
        for i in range(now + block - 1, now - 1, -1):
            ifac[i] = inv_a
            ifac[i + block] = inv_b
            ifac[i + 2 * block] = inv_c
            ifac[i + 3 * block] = inv_d
            inv_a = inv_a * i % mod
            inv_b = inv_b * (i + block) % mod
            inv_c = inv_c * (i + 2 * block) % mod
            inv_d = inv_d * (i + 3 * block) % mod
            fac[i + block] = fac[i + block] * a % mod
            fac[i + 2 * block] = fac[i + 2 * block] * ab % mod
            fac[i + 3 * block] = fac[i + 3 * block] * abc % mod

    def ogf_to_egf(self, a: list[int]) -> list[int]:
        """Return [a[i] / i! modulo 998244353] for the OGF coefficient array a.
        The returned EGF uses ordinary power coefficients; a is unchanged.

        Constraints:
            N = len(a) <= 998244353.

        Time:
            O(N) with cached tables; O(K + log(998244353)) when extending to K entries.

        Space:
            O(N) for the result; O(M) retained cache for largest input length M.
        """
        self._extend(len(a) - 1)
        ifac = self._ifac
        mod = 998244353
        return [value * ifac[i] % mod for i, value in enumerate(a)]

    def egf_to_ogf(self, a: list[int]) -> list[int]:
        """Return [a[i] * i! modulo 998244353] for the EGF's ordinary power coefficients a.
        The result is the OGF coefficient array of the same sequence; a is unchanged.

        Constraints:
            N = len(a) <= 998244353.

        Time:
            O(N) with cached tables; O(K + log(998244353)) when extending to K entries.

        Space:
            O(N) for the result; O(M) retained cache for largest input length M.
        """
        self._extend(len(a) - 1)
        fac = self._fac
        mod = 998244353
        return [value * fac[i] % mod for i, value in enumerate(a)]


def _euler_sums(a, deg):
    sums = [0] * deg
    for d in range(1, min(len(a), deg)):
        if a[d]:
            weight = d * a[d] % MOD
            for j in range(d, deg, d):
                sums[j] += weight
    return sums


def _euler_exp(sums):
    n = len(sums)
    if not n:
        return []
    if not any(sums):
        sums[0] = 1
        return sums
    inverse = _integer_inverses(n - 1)
    for i in range(1, n):
        sums[i] = sums[i] % MOD * inverse[i] % MOD
    if not any(sums[1:(n + 1) // 2]):
        sums[0] = 1
        return sums
    return _fps_exp(sums, n, inverse)


def euler_transform(a: list[int], deg: int = -1) -> list[int]:
    """Return the first deg coefficients of product (1 - x^i)^(-a[i]) for i >= 1.
    a[i] counts types of weight i modulo 998244353, with missing entries treated as zero.

    Constraints:
        a is empty or a[0] == 0. 0 <= deg <= 2^23, or -1 to use len(a).

    Time:
        O(deg log(deg + 1)).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    return _euler_exp(_euler_sums(a, deg))


def inverse_euler_transform(a: list[int], deg: int = -1) -> list[int]:
    """Return deg coefficients b with b[0] = 0 and product (1 - x^i)^(-b[i]) = a mod x^deg.
    The product starts at i = 1 and missing coefficients of a are zero.

    Constraints:
        Coefficients are modulo 998244353 and a[0] == 1 unless deg is zero.
        0 <= deg <= 2^23, or -1 to use len(a).

    Time:
        O(deg log(deg + 1)).

    Space:
        O(deg).
    """
    if deg < 0:
        deg = len(a)
    if deg <= 1 or len(a) == 1:
        return [0] * deg
    sums = fps_div(fps_diff(a[:deg]), a, deg - 1)
    for d in range(1, (deg + 1) // 2):
        weight = sums[d - 1] % MOD
        if weight:
            for j in range(2 * d - 1, deg - 1, d):
                sums[j] -= weight
    result = _integer_inverses(deg - 1)
    for d in range(1, deg):
        result[d] = sums[d - 1] % MOD * result[d] % MOD
    return result


class RelaxedEulerTransform:
    """Compute the Euler transform modulo 998244353 one positive degree at a time.

    Constraints: 0 <= n <= 2^23.
    Time: O(n log^2(n + 1)) for n additions.
    Space: O(n).
    """

    __slots__ = ("_product", "_sums", "_inverse", "_i", "_last")

    def __init__(self, n: int) -> None:
        """Reserve space for n additions, starting at weight 1.

        Constraints: 0 <= n <= 2^23.
        Time: O(n).
        Space: O(n).
        """
        self._product = RelaxedConvolution(n)
        self._sums = [0] * (n + 1)
        self._inverse = _integer_inverses(n)
        self._i = 0
        self._last = 1

    def add(self, a: int) -> int:
        """On call i, register a[i] = a types of weight i and return the coefficient
        of x^i in product (1 - x^j)^(-a[j]) over 1 <= j <= i, modulo 998244353.

        Constraints: 1 <= i <= n. Counts are reduced modulo 998244353.
        Time: O(n/i) plus amortized O(log^2(n + 1)), O(n log(n + 1)) worst case.
        Space: O(n) worst case.
        """
        i = self._i + 1
        self._i = i
        sums = self._sums
        weight = i * a % MOD
        if weight:
            for j in range(i, len(sums), i):
                sums[j] += weight
        value = self._product.add(sums[i] % MOD, self._last)
        self._last = value * self._inverse[i] % MOD
        return self._last


def binomial_product_sparse(
    factors: list[tuple[int, int]], limit: int
) -> list[tuple[int, int]]:
    """Expand prod(1 - c*x**d) for (c, d) in factors modulo 998244353.
    Return nonzero (degree, coefficient) pairs through limit in increasing degree order.

    Constraints:
        limit >= 0 and d > 0.

    Time:
        O(sum S_i), where S_i is the number of retained terms after i
        factors, including S_0 = 1. Worst case O(2^len(factors)).

    Space:
        O(max S_i).
    """
    terms = [(0, 1)]
    for c, d in factors:
        if d > limit:
            continue
        c = -c % MOD
        if not c:
            continue
        n = len(terms)
        if d > terms[-1][0]:
            bound = limit - d
            for j in range(n):
                s, b = terms[j]
                if s > bound:
                    break
                terms.append((s + d, c * b % MOD))
            continue
        merged = []
        i = 0
        for s, b in terms:
            s += d
            if s > limit:
                break
            while i < n and terms[i][0] < s:
                merged.append(terms[i])
                i += 1
            value = c * b
            if i < n and terms[i][0] == s:
                value += terms[i][1]
                i += 1
            value %= MOD
            if value:
                merged.append((s, value))
        merged.extend(terms[i:])
        terms = merged
    return terms


class BinomialProduct:
    """Accumulate factors 1 - c*x**d and their reciprocals modulo 998244353.

    Constraints:
        The output length n satisfies 0 <= n <= 2^23; every d is positive.

    Time:
        O(n) construction; see each method for updates and calculation.

    Space:
        O(n + K), where K counts distinct registered (c, d) pairs with
        c not in {0, 1} modulo 998244353 and d < n.
    """

    def __init__(self, n: int) -> None:
        """Set the output length n, retaining coefficients through x**(n - 1).

        Constraints:
            0 <= n <= 2^23.

        Time:
            O(n).

        Space:
            O(n).
        """
        self._n = n
        self._unit = [0] * n
        self._factors = {}

    def add_numerator(self, c: int, d: int) -> None:
        """Multiply the stored product by 1 - c*x**d; c is reduced modulo 998244353.

        Constraints:
            d > 0.

        Time:
            O(1) expected amortized.

        Space:
            O(1) additional.
        """
        if d < self._n:
            c %= MOD
            if c == 1:
                self._unit[d] -= 1
            elif c:
                key = (c, d)
                self._factors[key] = self._factors.get(key, 0) - 1

    def add_denominator(self, c: int, d: int) -> None:
        """Multiply the stored product by 1 / (1 - c*x**d); c is reduced modulo 998244353.

        Constraints:
            d > 0.

        Time:
            O(1) expected amortized.

        Space:
            O(1) additional.
        """
        if d < self._n:
            c %= MOD
            if c == 1:
                self._unit[d] += 1
            elif c:
                key = (c, d)
                self._factors[key] = self._factors.get(key, 0) + 1

    def calc(self) -> list[int]:
        """Return a new list of n coefficients of the product, in ascending degree.
        The stored factors are unchanged, and more factors may be added afterward.

        Constraints:
            No additional constraints.

        Time:
            O(n log n + K + S), where K is the number of stored pairs and
            S sums floor((n - 1) / d) over distinct uncancelled factors.

        Space:
            O(n) additional.
        """
        n = self._n
        if n <= 1:
            return [1] * n
        logarithm = _euler_sums(self._unit, n)
        for (c, d), count in self._factors.items():
            if count:
                weight = count * d % MOD
                for j in range(d, n, d):
                    weight = weight * c % MOD
                    logarithm[j] = (logarithm[j] + weight) % MOD
        return _euler_exp(logarithm)
