# Library: https://github.com/tyuyu-62/cp-library
def _make_ntt_info(mod: int, primitive_root: int):
    rank = ((mod - 1) & (1 - mod)).bit_length() - 1
    roots = [1] * (rank + 1)
    inverse_roots = [1] * (rank + 1)
    roots[rank] = pow(
        primitive_root, (mod - 1) >> rank, mod
    )
    inverse_roots[rank] = pow(roots[rank], mod - 2, mod)
    for i in range(rank - 1, -1, -1):
        roots[i] = roots[i + 1] * roots[i + 1] % mod
        inverse_roots[i] = (
            inverse_roots[i + 1] * inverse_roots[i + 1] % mod
        )

    rate2 = [0] * (rank + 1)
    inverse_rate2 = [0] * (rank + 1)
    product = 1
    inverse_product = 1
    for i in range(rank - 1):
        rate2[i + 1] = roots[i + 2] * product % mod
        inverse_rate2[i + 1] = (
            inverse_roots[i + 2] * inverse_product % mod
        )
        product = product * inverse_roots[i + 2] % mod
        inverse_product = inverse_product * roots[i + 2] % mod

    rate3 = [0] * (rank + 1)
    inverse_rate3 = [0] * (rank + 1)
    product = 1
    inverse_product = 1
    for i in range(rank - 2):
        rate3[i + 1] = roots[i + 3] * product % mod
        inverse_rate3[i + 1] = (
            inverse_roots[i + 3] * inverse_product % mod
        )
        product = product * inverse_roots[i + 3] % mod
        inverse_product = inverse_product * roots[i + 3] % mod
    return (
        roots[2] if rank >= 2 else 1,
        inverse_roots[2] if rank >= 2 else 1,
        tuple(rate2),
        tuple(inverse_rate2),
        tuple(rate3),
        tuple(inverse_rate3),
    )
_PRIMES = (998244353, 754974721, 469762049, 167772161)
_NTT_INFO = {
    754974721: _make_ntt_info(754974721, 11),
    469762049: _make_ntt_info(469762049, 3),
    167772161: _make_ntt_info(167772161, 3),
}


def _ntt(a: list[int], mod: int, invert: bool) -> None:
    n = len(a)
    h = (n - 1).bit_length()
    (
        imag,
        inverse_imag,
        rate2,
        inverse_rate2,
        rate3,
        inverse_rate3,
    ) = _NTT_INFO[mod]
    if not invert:
        length = 0
        while length < h:
            if h - length == 1:
                half = 1 << (h - length - 1)
                rotation = 1
                for block in range(1 << length):
                    offset = block << (h - length)
                    for i in range(half):
                        left = a[offset + i]
                        right = a[offset + half + i] * rotation
                        a[offset + i] = (left + right) % mod
                        a[offset + half + i] = (left - right) % mod
                    rotation = (
                        rotation
                        * rate2[(~block & -~block).bit_length()]
                        % mod
                    )
                length += 1
            else:
                quarter = 1 << (h - length - 2)
                rotation = 1
                for block in range(1 << length):
                    rotation2 = rotation * rotation % mod
                    rotation3 = rotation2 * rotation % mod
                    offset = block << (h - length)
                    for i in range(quarter):
                        a0 = a[offset + i]
                        a1 = a[offset + quarter + i] * rotation
                        a2 = a[offset + quarter * 2 + i] * rotation2
                        a3 = a[offset + quarter * 3 + i] * rotation3
                        imaginary = (a1 - a3) % mod * imag
                        a[offset + i] = (a0 + a2 + a1 + a3) % mod
                        a[offset + quarter + i] = (
                            a0 + a2 - a1 - a3
                        ) % mod
                        a[offset + quarter * 2 + i] = (
                            a0 - a2 + imaginary
                        ) % mod
                        a[offset + quarter * 3 + i] = (
                            a0 - a2 - imaginary
                        ) % mod
                    rotation = (
                        rotation
                        * rate3[(~block & -~block).bit_length()]
                        % mod
                    )
                length += 2
        return

    length = h
    while length:
        if length == 1:
            half = 1 << (h - length)
            rotation = 1
            for block in range(1 << (length - 1)):
                offset = block << (h - length + 1)
                for i in range(half):
                    left = a[offset + i]
                    right = a[offset + half + i]
                    a[offset + i] = (left + right) % mod
                    a[offset + half + i] = (
                        (left - right) * rotation % mod
                    )
                rotation = (
                    rotation
                    * inverse_rate2[
                        (~block & -~block).bit_length()
                    ]
                    % mod
                )
            length -= 1
        else:
            quarter = 1 << (h - length)
            rotation = 1
            for block in range(1 << (length - 2)):
                rotation2 = rotation * rotation % mod
                rotation3 = rotation2 * rotation % mod
                offset = block << (h - length + 2)
                for i in range(quarter):
                    a0 = a[offset + i]
                    a1 = a[offset + quarter + i]
                    a2 = a[offset + quarter * 2 + i]
                    a3 = a[offset + quarter * 3 + i]
                    imaginary = (a2 - a3) * inverse_imag % mod
                    a[offset + i] = (a0 + a1 + a2 + a3) % mod
                    a[offset + quarter + i] = (
                        (a0 - a1 + imaginary) * rotation % mod
                    )
                    a[offset + quarter * 2 + i] = (
                        (a0 + a1 - a2 - a3) * rotation2 % mod
                    )
                    a[offset + quarter * 3 + i] = (
                        (a0 - a1 - imaginary) * rotation3 % mod
                    )
                rotation = (
                    rotation
                    * inverse_rate3[
                        (~block & -~block).bit_length()
                    ]
                    % mod
                )
            length -= 2


_MOD = 998244353
_IMAG = 911660635
_IIMAG = 86583718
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


def _butterfly(a, zero_half):
    n = len(a)
    h = (n - 1).bit_length()
    length = (h - 2) % 3
    if length == 1:
        half = n >> 1
        if zero_half:
            for i in range(half):
                a[i + half] = a[i]
        else:
            for i in range(half):
                left = a[i]
                right = a[i + half]
                a[i] = (left + right) % _MOD
                a[i + half] = (left - right) % _MOD
    elif length == 2:
        p = n >> 2
        if zero_half:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                imag = a1 * _IMAG
                a[i] = (a0 + a1) % _MOD
                a[i + p] = (a0 - a1) % _MOD
                a[i + 2 * p] = (a0 + imag) % _MOD
                a[i + 3 * p] = (a0 - imag) % _MOD
        else:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                a2 = a[i + 2 * p]
                a3 = a[i + 3 * p]
                imag = (a1 - a3) * _IMAG
                a[i] = (a0 + a2 + a1 + a3) % _MOD
                a[i + p] = (a0 + a2 - a1 - a3) % _MOD
                a[i + 2 * p] = (a0 - a2 + imag) % _MOD
                a[i + 3 * p] = (a0 - a2 - imag) % _MOD
    while length + 2 < h:
        p = 1 << (h - length - 3)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % _MOD
            rot3 = rot2 * rot1 % _MOD
            rot4 = rot2 * rot2 % _MOD
            rot5 = rot4 * rot1 % _MOD
            rot6 = rot3 * rot3 % _MOD
            rot7 = rot6 * rot1 % _MOD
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
                d1 = ((a1 - a5) % _MOD) * 372528824
                d2 = ((a2 - a6) % _MOD) * _IMAG
                d3 = ((a3 - a7) % _MOD) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % _MOD) * _IMAG
                a[offset + i] = (even + odd) % _MOD
                a[offset1 + i] = (even - odd) % _MOD
                a[offset2 + i] = (diff + imag) % _MOD
                a[offset3 + i] = (diff - imag) % _MOD
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % _MOD) * _IMAG
                a[offset4 + i] = (even + odd) % _MOD
                a[offset5 + i] = (even - odd) % _MOD
                a[offset6 + i] = (diff + imag) % _MOD
                a[offset7 + i] = (diff - imag) % _MOD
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
                d1 = ((a1 - a5) % _MOD) * 372528824
                d2 = ((a2 - a6) % _MOD) * _IMAG
                d3 = ((a3 - a7) % _MOD) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % _MOD) * _IMAG
                a[offset + i] = (even + odd) % _MOD
                a[offset1 + i] = (even - odd) % _MOD
                a[offset2 + i] = (diff + imag) % _MOD
                a[offset3 + i] = (diff - imag) % _MOD
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % _MOD) * _IMAG
                a[offset4 + i] = (even + odd) % _MOD
                a[offset5 + i] = (even - odd) % _MOD
                a[offset6 + i] = (diff + imag) % _MOD
                a[offset7 + i] = (diff - imag) % _MOD
                i += 1
            rot1 = rot1 * _RATE4[(~block & -~block).bit_length()] % _MOD
        length += 3
    rot = 1
    for block in range(n >> 2):
        i = block << 2
        rot2 = rot * rot % _MOD
        rot3 = rot2 * rot % _MOD
        a0 = a[i]
        a1 = a[i + 1] * rot
        a2 = a[i + 2] * rot2
        a3 = a[i + 3] * rot3
        imag = (a1 - a3) % _MOD * _IMAG
        a[i] = (a0 + a2 + (a1 + a3)) % _MOD
        a[i + 1] = (a0 + a2 - (a1 + a3)) % _MOD
        a[i + 2] = (a0 - a2 + imag) % _MOD
        a[i + 3] = (a0 - a2 - imag) % _MOD
        rot = rot * _RATE3[(~block & -~block).bit_length()] % _MOD


def _butterfly_inv(a: list[int]) -> None:
    n = len(a)
    irot = 1
    for block in range(n >> 2):
        i = block << 2
        irot2 = irot * irot % _MOD
        irot3 = irot2 * irot % _MOD
        a0 = a[i]
        a1 = a[i + 1]
        a2 = a[i + 2]
        a3 = a[i + 3]
        imag = (a2 - a3) * _IIMAG % _MOD
        a[i] = (a0 + a1 + (a2 + a3)) % _MOD
        a[i + 1] = (a0 - a1 + imag) * irot % _MOD
        a[i + 2] = (a0 + a1 - (a2 + a3)) * irot2 % _MOD
        a[i + 3] = (a0 - a1 - imag) * irot3 % _MOD
        irot = irot * _IRATE3[(~block & -~block).bit_length()] % _MOD
    h = (n - 1).bit_length()
    length = h - 2
    if length > 2:
        rot1 = 1
        for block, offset in enumerate(range(0, n, 32)):
            rot2 = rot1 * rot1 % _MOD
            rot3 = rot2 * rot1 % _MOD
            rot4 = rot2 * rot2 % _MOD
            rot5 = rot4 * rot1 % _MOD
            rot6 = rot3 * rot3 % _MOD
            rot7 = rot6 * rot1 % _MOD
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
                imag = (a2 - a3) * _IIMAG % _MOD
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % _MOD
                d0 = even + odd
                d1 = ((diff + imag) * 509520358) % _MOD
                d2 = ((even - odd) * 86583718) % _MOD
                d3 = ((diff - imag) * 625715529) % _MOD
                a[offset + i] = (s0 + d0) % _MOD
                a[offset + i + 16] = (s0 - d0) * rot4 % _MOD
                a[offset + i + 4] = (s1 + d1) * rot1 % _MOD
                a[offset + i + 20] = (s1 - d1) * rot5 % _MOD
                a[offset + i + 8] = (s2 + d2) * rot2 % _MOD
                a[offset + i + 24] = (s2 - d2) * rot6 % _MOD
                a[offset + i + 12] = (s3 + d3) * rot3 % _MOD
                a[offset + i + 28] = (s3 - d3) * rot7 % _MOD
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % _MOD
        length -= 3
    while length > 2:
        p = 1 << (h - length)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % _MOD
            rot3 = rot2 * rot1 % _MOD
            rot4 = rot2 * rot2 % _MOD
            rot5 = rot4 * rot1 % _MOD
            rot6 = rot3 * rot3 % _MOD
            rot7 = rot6 * rot1 % _MOD
            w1 = rot1 * 509520358 % _MOD
            w5 = rot5 * 509520358 % _MOD
            w2 = rot2 * 86583718 % _MOD
            w6 = rot6 * 86583718 % _MOD
            w3 = rot3 * 625715529 % _MOD
            w7 = rot7 * 625715529 % _MOD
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
                imag = (a2 - a3) * _IIMAG % _MOD
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % _MOD
                d0 = even + odd
                d1 = diff + imag
                d2 = even - odd
                d3 = diff - imag
                a[offset + i] = (s0 + d0) % _MOD
                a[offset4 + i] = (s0 - d0) * rot4 % _MOD
                a[offset1 + i] = (s1 * rot1 + d1 * w1) % _MOD
                a[offset5 + i] = (s1 * rot5 - d1 * w5) % _MOD
                a[offset2 + i] = (s2 * rot2 + d2 * w2) % _MOD
                a[offset6 + i] = (s2 * rot6 - d2 * w6) % _MOD
                a[offset3 + i] = (s3 * rot3 + d3 * w3) % _MOD
                a[offset7 + i] = (s3 * rot7 - d3 * w7) % _MOD
                i += 1
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % _MOD
        length -= 3
    if length == 1:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % _MOD
            a[i + half] = (left - right) % _MOD
    elif length == 2:
        p = n >> 2
        for i in range(p):
            a0 = a[i]
            a1 = a[i + p]
            a2 = a[i + 2 * p]
            a3 = a[i + 3 * p]
            imag = (a2 - a3) * _IIMAG
            a[i] = (a0 + a1 + a2 + a3) % _MOD
            a[i + p] = (a0 - a1 + imag) % _MOD
            a[i + 2 * p] = (a0 + a1 - a2 - a3) % _MOD
            a[i + 3 * p] = (a0 - a1 - imag) % _MOD


def _transform(a, prime, inverse=False, half_input=False):
    if prime != _MOD:
        _ntt(a, prime, inverse)
    elif inverse:
        _butterfly_inv(a)
    else:
        _butterfly(a, half_input)


def _convolution_crt(a, b, mod, multiply):
    half = mod >> 1
    x = [(v + half) % mod - half for v in a]
    y = x if a is b else [(v + half) % mod - half for v in b]
    n = len(x)
    limit = 2 * min(sum(map(abs, x)) * max(map(abs, y)), sum(map(abs, y)) * max(map(abs, x)))
    if not limit:
        return [0] * n
    product = 998244353
    result = multiply(x, y, product)
    if product > limit:
        half = product >> 1
        return [(v if v <= half else v - product) % mod for v in result]
    for prime in _PRIMES[1:]:
        residues = multiply(x, y, prime)
        inverse = pow(product, -1, prime)
        if product * prime > limit:
            scale = product % mod
            half = prime >> 1
            mid = product >> 1
            for i, v in enumerate(residues):
                low = result[i]
                high = (v - low % prime) * inverse % prime
                if high > half or high == half and low > mid:
                    high -= prime
                result[i] = (low + scale * high) % mod
            return result
        for i, v in enumerate(residues):
            low = result[i]
            result[i] = low + product * ((v - low % prime) * inverse % prime)
        product *= prime


def _line_product(a, b, mod, cyclic):
    n = len(a)
    if n <= 32 and not cyclic:
        result = [0] * n
        for i in range(n):
            v = a[i]
            for j in range(n - i):
                result[i + j] += v * b[j]
        return [v % mod for v in result]
    if mod not in _PRIMES:
        return _convolution_crt(a, b, mod, lambda x, y, p: _line_product(x, y, p, cyclic))
    size = 2 << (n - 1).bit_length()
    left = [v % mod for v in a]
    left += [0] * (size - n)
    _transform(left, mod, False, True)
    if a is b:
        right = left
    else:
        right = [v % mod for v in b]
        right += [0] * (size - n)
        _transform(right, mod, False, True)
    for i in range(size):
        left[i] = left[i] * right[i] % mod
    _transform(left, mod, True)
    inverse = mod - (mod - 1) // size
    if cyclic:
        return [(left[i] + left[n + i]) * inverse % mod for i in range(n)]
    return [left[i] * inverse % mod for i in range(n)]


_LOW_BITS = 6
_BLOCK = 1 << _LOW_BITS


def _rank_offsets(size):
    count = size // _BLOCK
    offsets = [0] * (count + 1)
    for high in range(count):
        offsets[high + 1] = offsets[high] + (high.bit_count() + _LOW_BITS + 1) * _BLOCK
    return offsets


def _ranked_zeta(values, offsets, mod):
    block = _BLOCK
    count = len(offsets) - 1
    data = [0] * offsets[-1]
    for high in range(count):
        first_mask = high * block
        begin = offsets[high] + high.bit_count() * block
        for low in range(block):
            index = begin + low.bit_count() * block + low
            data[index] = values[first_mask + low] % mod
        end = offsets[high + 1] - block
        bit = 1
        while bit < block:
            index = begin + bit
            while index < end:
                data[index] += data[index - bit]
                index = (index + 1) | bit
            bit <<= 1
    bit = 1
    while bit < count:
        for base in range(0, count, bit << 1):
            low = base.bit_count() * block
            for high in range(base, base + bit):
                start = offsets[high]
                span = offsets[high + bit] - start
                for i in range(start + low, offsets[high + 1]):
                    data[i + span] += data[i]
        bit <<= 1
    for i in range(len(data)):
        data[i] %= mod
    return data


def _ranked_extract(data, offsets, size, mod):
    block = _BLOCK
    count = size // block
    bit = count >> 1
    while bit:
        for base in range(0, count, bit << 1):
            limit = (base.bit_count() + bit.bit_length() + _LOW_BITS + 1) * block
            for high in range(base, base + bit):
                start = offsets[high]
                span = offsets[high + bit] - start
                begin = start + (high.bit_count() + 1) * block
                for i in range(begin, start + limit):
                    data[i + span] -= data[i]
        bit >>= 1
    result = [0] * size
    for high in range(count):
        begin = offsets[high] + high.bit_count() * block
        end = begin + (_LOW_BITS + 1) * block
        bit = 1
        while bit < block:
            index = begin + block + bit
            while index < end:
                data[index] -= data[index - bit]
                index = (index + 1) | bit
            bit <<= 1
        for low in range(block):
            result[high * block + low] = data[begin + low.bit_count() * block + low] % mod
    return result


def _accumulate(left, right, out, a, b, count, mod):
    block = _BLOCK
    while count >= 4:
        a1 = a - block
        b1 = b + block
        a2 = a1 - block
        b2 = b1 + block
        a3 = a2 - block
        b3 = b2 + block
        for i in range(block):
            left[out + i] = (
                left[out + i] + left[a + i] * right[b + i]
                + left[a1 + i] * right[b1 + i]
                + left[a2 + i] * right[b2 + i]
                + left[a3 + i] * right[b3 + i]
            ) % mod
        a -= block * 4
        b += block * 4
        count -= 4
    if count >= 2:
        a1 = a - block
        b1 = b + block
        for i in range(block):
            left[out + i] = (
                left[out + i] + left[a + i] * right[b + i]
                + left[a1 + i] * right[b1 + i]
            ) % mod
        a -= block * 2
        b += block * 2
        count -= 2
    if count:
        for i in range(block):
            left[out + i] = (
                left[out + i] + left[a + i] * right[b + i]
            ) % mod


def _subset_convolution(first, second, mod):
    size = len(first)
    if size <= 4096:
        result = [0] * size
        result[0] = first[0] * second[0] % mod
        for mask in range(1, size):
            rest = mask ^ (mask & -mask)
            submask = rest
            value = 0
            while True:
                other = mask ^ submask
                value = (
                    value + first[submask] * second[other]
                    + first[other] * second[submask]
                ) % mod
                if not submask:
                    break
                submask = (submask - 1) & rest
            result[mask] = value
        return result
    block = _BLOCK
    n = size.bit_length() - 1
    count = size // block
    offsets = _rank_offsets(size)
    left = _ranked_zeta(first, offsets, mod)
    if first is second:
        right = left.copy()
    else:
        right = _ranked_zeta(second, offsets, mod)
    starts = [0] * count
    for high in range(count - 1, -1, -1):
        start = offsets[high]
        rank = high.bit_count()
        last = rank + _LOW_BITS
        pos = len(left) - offsets[count - high] - rank * block
        starts[high] = pos
        begin = pos + (last + 1) * block
        left[pos:begin] = left[start:offsets[high + 1]]
        left[begin:pos + (n + 1) * block] = [0] * ((n - last) * block)
        for d in range(min(2 * last, n), rank - 1, -1):
            out = pos + d * block
            if d <= last:
                for i in range(block):
                    left[out + i] = left[out + i] * right[start + i] % mod
                j = 1
            else:
                j = d - last
            _accumulate(
                left, right, out, out - j * block, start + j * block,
                min(d, last) - j + 1, mod,
            )
    return _ranked_extract(left, starts, size, mod)


def _primitive_root(prime):
    remaining = prime - 1
    factors = []
    d = 2
    while d * d <= remaining:
        if remaining % d == 0:
            factors.append(d)
            while remaining % d == 0:
                remaining //= d
        d = 3 if d == 2 else d + 2
    if remaining > 1:
        factors.append(remaining)
    for g in range(2, prime):
        if all((pow(g, (prime - 1) // q, prime) != 1 for q in factors)):
            return g


def _colored_product(a, b, colors, count, prime):
    size = 2 << (len(a) - 1).bit_length()
    left = [[0] * size for _ in range(count)]
    for i, value in enumerate(a):
        left[colors[i]][i] = value % prime
    for row in left:
        _transform(row, prime, False, True)
    if a is b:
        right = left
    else:
        right = [[0] * size for _ in range(count)]
        for i, value in enumerate(b):
            right[colors[i]][i] = value % prime
        for row in right:
            _transform(row, prime, False, True)
    result = [0] * len(a)
    inverse = prime - (prime - 1) // size
    for color in range(count):
        output = [0] * size
        if a is b:
            for i in range(count):
                j = (color - i) % count
                if i > j:
                    continue
                x, y = left[i], right[j]
                factor = 2 if i != j else 1
                for k in range(size):
                    output[k] += factor * (x[k] * y[k] % prime)
            for k in range(size):
                output[k] %= prime
        else:
            i = 0
            while i + 1 < count:
                x0 = left[i]
                y0 = right[color - i]
                x1 = left[i + 1]
                y1 = right[color - i - 1]
                for k in range(size):
                    output[k] = (
                        output[k]
                        + x0[k] * y0[k]
                        + x1[k] * y1[k]
                    ) % prime
                i += 2
            if i < count:
                x0 = left[i]
                y0 = right[color - i]
                for k in range(size):
                    output[k] = (output[k] + x0[k] * y0[k]) % prime
        _transform(output, prime, True)
        for k, c in enumerate(colors):
            if c == color:
                result[k] = output[k] * inverse % prime
    return result


def multivariate_convolution(a: list[int], b: list[int], dimensions, mod: int = 998244353) -> list[int]:
    """a and b are flattened coefficient arrays with axis sizes dimensions and axis 0
    varying fastest; mod is the coefficient modulus. Return a new array of length
    product(dimensions) in the same order, containing the product modulo mod with terms
    with degree at least dimensions[t] in any axis t discarded. An empty dimensions list
    represents a scalar and inputs remain unchanged.

    Constraints: len(a)=len(b)=N=product(dimensions)<=2^22; positive dimensions, dimension 0 fastest; mod>=1;
        for mod outside the four supported primes, 2*N*(mod//2)^2<998244353*754974721*469762049*167772161.
    Time: O(1+K*(d*N log N+d^2*N)), K<=4, d=len(dimensions); O(d^2*N) for all-binary dimensions.
    Space: O(max(1,d)*N).
    """
    n = len(a)
    dimensions = [v for v in dimensions if v != 1]
    if mod == 1:
        return [0] * n
    if not dimensions:
        return [a[0] * b[0] % mod]
    if all(v == 2 for v in dimensions):
        return _subset_convolution(a, b, mod)
    if len(dimensions) == 1:
        return _line_product(a, b, mod, False)
    count = len(dimensions)
    colors = [0] * n
    stride = dimensions[0]
    weight = 1
    for radix in dimensions[1:]:
        end = stride * radix
        for i in range(stride, end):
            colors[i] = (colors[i - stride] + weight) % count
        stride = end
        weight = (weight * radix + 1) % count
    if mod in _PRIMES:
        return _colored_product(a, b, colors, count, mod)
    return _convolution_crt(a, b, mod, lambda x, y, p: _colored_product(x, y, colors, count, p))


class _DftPlan:

    def __init__(self, n, mod, g, inverse):
        self.n, self.mod, self.inverse = (n, mod, inverse)
        if n > 4 and n & (n - 1) == 0:
            self.mode = 0
            if mod != _MOD and mod not in _NTT_INFO:
                info = _make_ntt_info(mod, g)
                _NTT_INFO[mod] = info
            return
        root = pow(g, (mod - 1) // n, mod)
        if inverse:
            root = pow(root, -1, mod)
        if n <= 4:
            self.root = root
            return
        if n <= 32:
            self.mode = 1
            powers = [1] * n
            for i in range(1, n):
                powers[i] = powers[i - 1] * root % mod
            self.table = [[powers[i * j % n] for i in range(n)] for j in range(n)]
            return
        self.mode = 2
        size = 1 << (2 * n - 2).bit_length()
        self.size = size
        pre, post = ([], [])
        value, step, power = (1, 1, 1)
        for i in range(n):
            pre.append(value)
            post.append(value * power % mod)
            value = value * step % mod
            step = step * root % mod
            power = power * root % mod
        self.pre, self.post = (pre, post)
        kernel = [0] * size
        value = 1
        root_inverse = pow(root, -1, mod)
        step = root_inverse
        for i in range(n):
            kernel[i] = value
            if i + 1 < n:
                kernel[size - i - 1] = value
            value = value * step % mod
            step = step * root_inverse % mod
        selected = []
        product = 1
        if mod in _PRIMES:
            selected = [mod]
        else:
            bound = n * (mod - 1) ** 2
            for p in _PRIMES:
                selected.append(p)
                product *= p
                if product > bound:
                    break
        self.kernels = []
        product = 1
        for p in selected:
            spectrum = [v % p for v in kernel]
            _transform(spectrum, p)
            scale = pow(size, -1, p)
            spectrum = [v * scale % p for v in spectrum]
            self.kernels.append((p, spectrum, product, pow(product, -1, p)))
            product *= p

    def apply(self, values):
        mod, n = (self.mod, self.n)
        if self.mode == 0:
            _transform(values, mod, self.inverse)
            return values
        if self.mode == 1:
            out = [values[0]] * n
            i = 1
            while i + 3 < n:
                a, b, c, d = values[i], values[i + 1], values[i + 2], values[i + 3]
                w, x, y, z = self.table[i], self.table[i + 1], self.table[i + 2], self.table[i + 3]
                for j in range(n):
                    out[j] = (out[j] + a * w[j] + b * x[j] + c * y[j] + d * z[j]) % mod
                i += 4
            while i < n:
                row = self.table[i]
                v = values[i]
                for j in range(n):
                    out[j] += v * row[j]
                i += 1
            for j in range(n):
                out[j] %= mod
            return out
        weighted = [v * w % mod for v, w in zip(values, self.pre)]
        result = None
        for p, kernel, product, inverse in self.kernels:
            x = [v % p for v in weighted] + [0] * (self.size - n)
            _transform(x, p, False, True)
            for i in range(self.size):
                x[i] = x[i] * kernel[i] % p
            _transform(x, p, True)
            if result is None:
                result = x[:n]
            else:
                for i in range(n):
                    result[i] += product * ((x[i] - result[i]) * inverse % p)
        return [value * weight % mod for value, weight in zip(result, self.post)]


def _apply_axes(data, dimensions, plans, mod):
    stride = 1
    binary = []
    for radix, plan in zip(dimensions, plans):
        block = stride * radix
        if radix == 2:
            binary.append(stride)
        elif radix == 3:
            root = plan.root
            for start in range(0, len(data), block):
                for i in range(start, start + stride):
                    j = i + stride
                    k = j + stride
                    x, y, z = data[i], data[j], data[k]
                    diff = (y - z) * root
                    data[i] = (x + y + z) % mod
                    data[j] = (x - z + diff) % mod
                    data[k] = (x - y - diff) % mod
        elif radix == 4:
            root = plan.root
            for start in range(0, len(data), block):
                for i in range(start, start + stride):
                    j = i + stride
                    k = j + stride
                    last = k + stride
                    u, v = data[i], data[k]
                    x, y = data[j], data[last]
                    diff = (x - y) * root
                    data[i] = (u + v + x + y) % mod
                    data[k] = (u + v - x - y) % mod
                    data[j] = (u - v + diff) % mod
                    data[last] = (u - v - diff) % mod
        elif plan is not None:
            for start in range(0, len(data), block):
                for i in range(start, start + stride):
                    line = data[i:i + block:stride]
                    data[i:i + block:stride] = plan.apply(line)
        stride = block
    i = 0
    while i < len(binary):
        stride = binary[i]
        i += 1
        if i < len(binary) and binary[i] == stride * 2:
            i += 1
            for start in range(0, len(data), stride * 4):
                for j in range(start, start + stride):
                    k = j + stride
                    l = k + stride
                    m = l + stride
                    p, q = data[j], data[k]
                    r, s = data[l], data[m]
                    x, y = p + q, p - q
                    u, v = r + s, r - s
                    data[j] = x + u
                    data[k] = y + v
                    data[l] = x - u
                    data[m] = y - v
        else:
            for start in range(0, len(data), stride * 2):
                for j in range(start, start + stride):
                    x, y = data[j], data[j + stride]
                    data[j] = x + y
                    data[j + stride] = x - y
    if binary:
        for i in range(len(data)):
            data[i] %= mod


def multivariate_cyclic_convolution(a: list[int], b: list[int], dimensions, mod: int = 998244353) -> list[int]:
    """a and b are flattened coefficient arrays with axis sizes dimensions and axis 0
    varying fastest; mod is the coefficient modulus. Return a new array of length
    product(dimensions) in the same order, containing the product modulo mod with each
    output coordinate in axis t reduced modulo dimensions[t]. An empty dimensions list
    represents a scalar and inputs remain unchanged.

    Constraints: len(a)=len(b)=N=product(dimensions); dimension 0 fastest; mod is prime<2^31;
        each dimension divides mod-1 and next_power_of_two(2*dimension-1)<=2^23.
    Time: O(N log N + sqrt(mod) + g*omega(mod-1)*log mod), where g is the least primitive root.
    Space: O(N).
    """
    n = len(a)
    dimensions = [v for v in dimensions if v != 1]
    if not dimensions:
        return [a[0] * b[0] % mod]
    longest = max((v for v in dimensions if v > 32 and v & (v - 1)), default=0)
    if longest and len(dimensions) == 1:
        return _line_product(a, b, mod, True)
    skip = dimensions.index(longest) if longest else -1
    g = _primitive_root(mod) if any(v > 2 and i != skip for i, v in enumerate(dimensions)) else None
    forward = []
    backward = []
    stride = 1
    for i, radix in enumerate(dimensions):
        if i == skip or radix == 2:
            forward.append(None)
            backward.append(None)
        else:
            forward.append(_DftPlan(radix, mod, g, False))
            backward.append(_DftPlan(radix, mod, g, True))
        if i < skip:
            stride *= radix
    x = [v % mod for v in a]
    _apply_axes(x, dimensions, forward, mod)
    if a is b:
        y = x
    else:
        y = [v % mod for v in b]
        _apply_axes(y, dimensions, forward, mod)
    if longest:
        block = stride * longest
        for start in range(0, n, block):
            for i in range(start, start + stride):
                left = x[i:i + block:stride]
                right = left if x is y else y[i:i + block:stride]
                x[i:i + block:stride] = _line_product(left, right, mod, True)
        scale = n // longest
    else:
        for i in range(n):
            x[i] = x[i] * y[i] % mod
        scale = n
    del y
    _apply_axes(x, dimensions, backward, mod)
    inverse = pow(scale, -1, mod)
    return [v * inverse % mod for v in x]
