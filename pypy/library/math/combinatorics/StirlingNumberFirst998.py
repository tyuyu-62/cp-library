# Library: https://github.com/tyuyu-62/cp-library
"""Signed Stirling numbers of the first kind modulo 998244353."""

MOD = 998244353
_IMAG = 911660635
_IIMAG = 86583718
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


def _convolution(a, b):
    n = len(a)
    if n <= 60:
        result = [0] * (2 * n)
        for i in range(n):
            v = a[i]
            for j in range(n + 1):
                result[i + j] = (result[i + j] + v * b[j]) % MOD
        return result
    size = 2 << (n - 1).bit_length()
    x = a + [0] * (size - n)
    y = b + [0] * (size - n - 1)
    _butterfly_blocks(x, 1)
    _butterfly_blocks(y, int(n < size >> 1))
    _multiply_blocks(x, y)
    _butterfly_blocks_inv(x)
    inverse = MOD - (MOD - 1) // (size >> 2)
    return [x[i] * inverse % MOD for i in range(n * 2)]


def _inv_unit(a):
    n = len(a)
    result = [1]
    while len(result) < n:
        length = len(result)
        size = length << 1
        limit = min(n, size)
        if length < 32 or limit - length <= 8:
            for i in range(length, limit):
                value = 0
                for j in range(1, i + 1):
                    value -= a[j] * result[i - j]
                    if j & 7 == 0:
                        value %= MOD
                result.append(value % MOD)
            continue
        f = a[:limit] + [0] * (size - limit)
        g = result + [0] * length
        _butterfly_blocks(f, 0)
        _butterfly_blocks(g, 1)
        _multiply_blocks(f, g)
        _butterfly_blocks_inv(f)
        f[:length] = [0] * length
        _butterfly_blocks(f, -1)
        _multiply_blocks(f, g)
        _butterfly_blocks_inv(f)
        inverse = MOD - (MOD - 1) // (size >> 2)
        scale = -inverse * inverse % MOD
        result.extend([f[i] * scale % MOD for i in range(length, limit)])
    return result


def _exp(a, inverse):
    deg = len(a)
    initial = min(deg, 16)
    derivative = [i * a[i] % MOD for i in range(1, initial)]
    result = [1] + [0] * (initial - 1)
    for i in range(1, initial):
        value = 0
        for j in range(min(i, len(derivative))):
            value += derivative[j] * result[i - 1 - j]
            if j & 7 == 7:
                value %= MOD
        result[i] = value % MOD * inverse[i] % MOD
    if initial == deg:
        return result

    length = initial
    inverse_result = _inv_unit(result[:length >> 1])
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
        for i in range(1, length):
            derivative[i] = a[i] * i % MOD
        _butterfly_blocks(derivative, 0)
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
        for i in range(length, upper):
            derivative[i] += a[i]
        _butterfly_blocks(derivative, -1)
        _multiply_blocks(derivative, transformed_result)
        _butterfly_blocks_inv(derivative)
        result += [derivative[i] * inv_size % MOD for i in range(length, upper)]
        length = size
    for i in range(length, deg):
        value = 0
        for j in range(1, i + 1):
            value += j * a[j] % MOD * result[i - j]
            if j & 7 == 0:
                value %= MOD
        result.append(value % MOD * inverse[i] % MOD)
    return result


def _factorials(n):
    factorial = [1] * (n + 1)
    i = 2
    while i <= n:
        factorial[i] = factorial[i - 1] * i % MOD
        i += 1
    inverse_factorial = [1] * (n + 1)
    if n:
        inverse_factorial[n] = pow(factorial[n], MOD - 2, MOD)
        i = n
        while i > 1:
            inverse_factorial[i - 1] = (
                inverse_factorial[i] * i % MOD
            )
            i -= 1
    return factorial, inverse_factorial


def stirling_first_row(n: int) -> list[int]:
    """Return signed s(n, 0), ..., s(n, n).

    Constraints:
        0 <= n < 998244353; the required power-of-two transform length is at most 2^23.

    Time:
        O(N log N).

    Space:
        O(N).
    """
    if n == 0:
        return [1]
    factorial, inverse_factorial = _factorials(n >> 1)
    polynomial = [0, 1]
    size = 1
    for bit in bin(n)[3:]:
        left = [polynomial[i] * factorial[i] % MOD for i in range(size, 0, -1)]
        right = [1] * (size + 1)
        power = 1
        for i in range(1, size + 1):
            power = power * (MOD - size) % MOD
            right[i] = power * inverse_factorial[i] % MOD
        shifted = _convolution(left, right)
        shifted = [shifted[size - i] * inverse_factorial[i] % MOD for i in range(size + 1)]
        polynomial = [0] + _convolution(polynomial[1:], shifted)
        size <<= 1
        if bit == "1":
            polynomial.append(polynomial[-1])
            for i in range(size, 0, -1):
                polynomial[i] = (polynomial[i - 1] - size * polynomial[i]) % MOD
            size += 1
    return polynomial


def stirling_first_column(n: int, k: int) -> list[int]:
    """Return signed s(k, k), s(k+1, k), ..., s(n, k).

    Constraints:
        0 <= k <= n < 998244353; the required transform length is at most 2^23.

    Time:
        O(N log N).

    Space:
        O(N).
    """
    if k == 0:
        return [1] + [0] * n
    length = n - k + 1
    if k == 1:
        result = [1] * length
        for i in range(1, length):
            result[i] = -result[i - 1] * i % MOD
        return result
    if k == 2:
        result = [1] * length
        previous = MOD - 1
        for i in range(1, length):
            result[i] = (previous - (i + 1) * result[i - 1]) % MOD
            previous = -previous * (i + 1) % MOD
        return result
    inverse = [1] * (length + 1)
    series = [1] * length
    for i in range(2, length + 1):
        inverse[i] = -inverse[MOD % i] * (MOD // i) % MOD
        value = inverse[i - 1] - inverse[i]
        series[i - 1] = (value if i & 1 == 0 else -value) % MOD
    log = _inv_unit(series)
    log[0] = 0
    for i in range(1, length):
        log[i] = log[i] * k % MOD * inverse[i] % MOD
    result = _exp(log, inverse)
    scale = 1
    for i in range(1, length):
        scale = scale * (k + i) % MOD
        result[i] = result[i] * scale % MOD
    return result
