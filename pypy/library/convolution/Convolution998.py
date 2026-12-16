# Library: https://github.com/tyuyu-62/cp-library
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
    191980575, 846679052, 487428904, 494746897, 255237477, 0,
)


def _butterfly(a: list[int], degree: int, input_size: int) -> None:
    n = len(a)
    h = (n // degree).bit_length() - 1
    length = h % 3
    if length == 1:
        half = n >> 1
        if input_size <= half:
            for i in range(half):
                a[i + half] = a[i]
        else:
            for i in range(half):
                left = a[i]
                right = a[i + half]
                a[i] = (left + right) % MOD
                a[i + half] = (left - right) % MOD
    elif length == 2:
        p = n >> 2
        if input_size <= p * 2:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                imag = a1 * _IMAG
                a[i] = (a0 + a1) % MOD
                a[i + p] = (a0 - a1) % MOD
                a[i + 2 * p] = (a0 + imag) % MOD
                a[i + 3 * p] = (a0 - imag) % MOD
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
    while length < h:
        p = degree << (h - length - 3)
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
            rot1 = rot1 * _RATE4[(~block & -~block).bit_length()] % MOD
        length += 3


def _butterfly_inv(a: list[int], degree: int) -> None:
    n = len(a)
    p = degree
    while p * 8 <= n:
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
        p <<= 3
    inverse = MOD - (MOD - 1) // (n // degree)
    if p == n:
        for i in range(n):
            a[i] = a[i] * inverse % MOD
    elif p * 2 == n:
        for i in range(p):
            left = a[i]
            right = a[i + p]
            a[i] = (left + right) * inverse % MOD
            a[i + p] = (left - right) * inverse % MOD
    else:
        offset2 = p * 2
        offset3 = p * 3
        imag_inverse = _IIMAG * inverse % MOD
        for i in range(p):
            a0 = a[i]
            a1 = a[i + p]
            a2 = a[i + offset2]
            a3 = a[i + offset3]
            imag = a2 - a3
            a[i] = (a0 + a1 + a2 + a3) * inverse % MOD
            a[i + p] = ((a0 - a1) * inverse + imag * imag_inverse) % MOD
            a[i + offset2] = (a0 + a1 - a2 - a3) * inverse % MOD
            a[i + offset3] = ((a0 - a1) * inverse - imag * imag_inverse) % MOD


def _product(x: list[int], y: list[int], degree: int) -> None:
    rotation = 1
    for block, i in enumerate(range(0, len(x), degree)):
        a0 = x[i]
        b0 = y[i]
        a1 = x[i + 1]
        b1 = y[i + 1]
        a2 = x[i + 2]
        b2 = y[i + 2]
        a3 = x[i + 3]
        b3 = y[i + 3]
        a4 = x[i + 4]
        b4 = y[i + 4]
        if degree > 5:
            a5 = x[i + 5]
            b5 = y[i + 5]
        if degree > 6:
            a6 = x[i + 6]
            b6 = y[i + 6]
        if degree > 7:
            a7 = x[i + 7]
            b7 = y[i + 7]
        if degree == 5:
            x[i] = (
                a0 * b0
                + rotation * ((a1 * b4 + a2 * b3 + a3 * b2 + a4 * b1) % MOD)
            ) % MOD
            x[i + 1] = (
                a0 * b1 + a1 * b0
                + rotation * ((a2 * b4 + a3 * b3 + a4 * b2) % MOD)
            ) % MOD
            x[i + 2] = (
                a0 * b2 + a1 * b1 + a2 * b0
                + rotation * ((a3 * b4 + a4 * b3) % MOD)
            ) % MOD
            x[i + 3] = (
                a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
                + rotation * ((a4 * b4) % MOD)
            ) % MOD
            x[i + 4] = (a0 * b4 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0) % MOD
        elif degree == 6:
            x[i] = (
                a0 * b0
                + rotation * ((a1 * b5 + a2 * b4 + a3 * b3 + a4 * b2 + a5 * b1) % MOD)
            ) % MOD
            x[i + 1] = (
                a0 * b1 + a1 * b0
                + rotation * ((a2 * b5 + a3 * b4 + a4 * b3 + a5 * b2) % MOD)
            ) % MOD
            x[i + 2] = (
                a0 * b2 + a1 * b1 + a2 * b0
                + rotation * ((a3 * b5 + a4 * b4 + a5 * b3) % MOD)
            ) % MOD
            x[i + 3] = (
                a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
                + rotation * ((a4 * b5 + a5 * b4) % MOD)
            ) % MOD
            x[i + 4] = (
                a0 * b4 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0
                + rotation * ((a5 * b5) % MOD)
            ) % MOD
            x[i + 5] = (a0 * b5 + a1 * b4 + a2 * b3 + a3 * b2 + a4 * b1 + a5 * b0) % MOD
        elif degree == 7:
            x[i] = (
                a0 * b0
                + rotation * ((a1 * b6 + a2 * b5 + a3 * b4 + a4 * b3 + a5 * b2 + a6 * b1) % MOD)
            ) % MOD
            x[i + 1] = (
                a0 * b1 + a1 * b0
                + rotation * ((a2 * b6 + a3 * b5 + a4 * b4 + a5 * b3 + a6 * b2) % MOD)
            ) % MOD
            x[i + 2] = (
                a0 * b2 + a1 * b1 + a2 * b0
                + rotation * ((a3 * b6 + a4 * b5 + a5 * b4 + a6 * b3) % MOD)
            ) % MOD
            x[i + 3] = (
                a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
                + rotation * ((a4 * b6 + a5 * b5 + a6 * b4) % MOD)
            ) % MOD
            x[i + 4] = (
                a0 * b4 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0
                + rotation * ((a5 * b6 + a6 * b5) % MOD)
            ) % MOD
            x[i + 5] = (
                a0 * b5 + a1 * b4 + a2 * b3 + a3 * b2 + a4 * b1 + a5 * b0
                + rotation * ((a6 * b6) % MOD)
            ) % MOD
            x[i + 6] = (a0 * b6 + a1 * b5 + a2 * b4 + a3 * b3 + a4 * b2 + a5 * b1 + a6 * b0) % MOD
        else:
            x[i] = (
                a0 * b0
                + rotation * ((a1 * b7 + a2 * b6 + a3 * b5 + a4 * b4 + a5 * b3 + a6 * b2 + a7 * b1) % MOD)
            ) % MOD
            x[i + 1] = (
                a0 * b1 + a1 * b0
                + rotation * ((a2 * b7 + a3 * b6 + a4 * b5 + a5 * b4 + a6 * b3 + a7 * b2) % MOD)
            ) % MOD
            x[i + 2] = (
                a0 * b2 + a1 * b1 + a2 * b0
                + rotation * ((a3 * b7 + a4 * b6 + a5 * b5 + a6 * b4 + a7 * b3) % MOD)
            ) % MOD
            x[i + 3] = (
                a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
                + rotation * ((a4 * b7 + a5 * b6 + a6 * b5 + a7 * b4) % MOD)
            ) % MOD
            x[i + 4] = (
                a0 * b4 + a1 * b3 + a2 * b2 + a3 * b1 + a4 * b0
                + rotation * ((a5 * b7 + a6 * b6 + a7 * b5) % MOD)
            ) % MOD
            x[i + 5] = (
                a0 * b5 + a1 * b4 + a2 * b3 + a3 * b2 + a4 * b1 + a5 * b0
                + rotation * ((a6 * b7 + a7 * b6) % MOD)
            ) % MOD
            x[i + 6] = (
                a0 * b6 + a1 * b5 + a2 * b4 + a3 * b3 + a4 * b2 + a5 * b1 + a6 * b0
                + rotation * ((a7 * b7) % MOD)
            ) % MOD
            x[i + 7] = (a0 * b7 + a1 * b6 + a2 * b5 + a3 * b4 + a4 * b3 + a5 * b2 + a6 * b1 + a7 * b0) % MOD
        rotation = rotation * _PRODUCT_RATE[(~block & -~block).bit_length()] % MOD


def _convolution_overlap(short: list[int], long: list[int]) -> list[int]:
    small = len(short)
    large = len(long)
    degree = 8
    size = degree << (small - 1).bit_length()
    kernel = short + [0] * (size - small)
    _butterfly(kernel, degree, small)

    overlap = small - 1
    step = size - overlap
    result_size = large + overlap
    result = []
    for start in range(0, result_size, step):
        begin = start - overlap
        end = min(start + step, large)
        if start:
            x = long[begin:end]
        else:
            x = [0] * overlap + long[:end]
        input_size = len(x)
        if input_size < size:
            x += [0] * (size - input_size)
        _butterfly(x, degree, input_size)
        _product(x, kernel, degree)
        _butterfly_inv(x, degree)
        result.extend(x[overlap:min(size, result_size - begin)])
    return result


def convolution(a: list[int], b: list[int]) -> list[int]:
    """a and b are coefficient lists in increasing degree order. Return a new list of
    length len(a)+len(b)-1 with c[k]=sum(a[i]*b[k-i]) over valid indices modulo
    998244353. If either input is empty, return [].

    Constraints: N=len(a), M=len(b); coefficients in [0,998244353); N+M-1<=2^23 when N,M>0.
    Time: O(N*M) for direct multiplication, O(max(N,M) log(min(N,M))) for
          overlap-save on unequal inputs, and O((N+M) log(N+M)) otherwise.
    Space: O(N+M).
    """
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
    blocks = 1 << ((result_size - 1).bit_length() - 3)
    degree = (result_size - 1) // blocks + 1
    excess = result_size - (degree - 1) * blocks
    if excess < n and excess <= blocks >> 3:
        degree -= 1
    size = blocks * degree
    if degree == 4:
        degree = 8
    x = a + [0] * (size - n)
    _butterfly(x, degree, n)
    if a is b:
        y = x
    else:
        y = b + [0] * (size - m)
        _butterfly(y, degree, m)
    _product(x, y, degree)
    _butterfly_inv(x, degree)
    if size < result_size:
        if excess == 1:
            high = a[-1] * b[-1] % MOD
            x[0] = (x[0] - high) % MOD
            x.append(high)
            return x
        a_tail = a[-excess:]
        b_tail = a_tail if a is b else b[-excess:]
        tail = convolution(a_tail, b_tail)[excess - 1:]
        for i, value in enumerate(tail):
            x[i] = (x[i] - value) % MOD
        x.extend(tail)
        return x
    if len(x) > result_size:
        del x[result_size:]
    return x
