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
        roots[2],
        inverse_roots[2],
        tuple(rate2),
        tuple(inverse_rate2),
        tuple(rate3),
        tuple(inverse_rate3),
    )


_NTT_INFO = {
    754974721: _make_ntt_info(754974721, 11),
    469762049: _make_ntt_info(469762049, 3),
    167772161: _make_ntt_info(167772161, 3),
}
_PRIMES = (998244353, *_NTT_INFO)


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


def _forward998(a):
    n = len(a)
    h = (n - 1).bit_length()
    length = (h - 2) % 3 if h >= 2 else h
    if length == 1:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % 998244353
            a[i + half] = (left - right) % 998244353
    elif length == 2:
        p = n >> 2
        for i in range(p):
            a0 = a[i]
            a1 = a[i + p]
            a2 = a[i + 2 * p]
            a3 = a[i + 3 * p]
            imag = (a1 - a3) * _IMAG
            a[i] = (a0 + a2 + a1 + a3) % 998244353
            a[i + p] = (a0 + a2 - a1 - a3) % 998244353
            a[i + 2 * p] = (a0 - a2 + imag) % 998244353
            a[i + 3 * p] = (a0 - a2 - imag) % 998244353
    while length + 2 < h:
        p = 1 << (h - length - 3)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % 998244353
            rot3 = rot2 * rot1 % 998244353
            rot4 = rot2 * rot2 % 998244353
            rot5 = rot4 * rot1 % 998244353
            rot6 = rot3 * rot3 % 998244353
            rot7 = rot6 * rot1 % 998244353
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
                d1 = ((a1 - a5) % 998244353) * 372528824
                d2 = ((a2 - a6) % 998244353) * _IMAG
                d3 = ((a3 - a7) % 998244353) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % 998244353) * _IMAG
                a[offset + i] = (even + odd) % 998244353
                a[offset1 + i] = (even - odd) % 998244353
                a[offset2 + i] = (diff + imag) % 998244353
                a[offset3 + i] = (diff - imag) % 998244353
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % 998244353) * _IMAG
                a[offset4 + i] = (even + odd) % 998244353
                a[offset5 + i] = (even - odd) % 998244353
                a[offset6 + i] = (diff + imag) % 998244353
                a[offset7 + i] = (diff - imag) % 998244353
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
                d1 = ((a1 - a5) % 998244353) * 372528824
                d2 = ((a2 - a6) % 998244353) * _IMAG
                d3 = ((a3 - a7) % 998244353) * 488723995
                even = s0 + s2
                odd = s1 + s3
                diff = s0 - s2
                imag = ((s1 - s3) % 998244353) * _IMAG
                a[offset + i] = (even + odd) % 998244353
                a[offset1 + i] = (even - odd) % 998244353
                a[offset2 + i] = (diff + imag) % 998244353
                a[offset3 + i] = (diff - imag) % 998244353
                even = d0 + d2
                odd = d1 + d3
                diff = d0 - d2
                imag = ((d1 - d3) % 998244353) * _IMAG
                a[offset4 + i] = (even + odd) % 998244353
                a[offset5 + i] = (even - odd) % 998244353
                a[offset6 + i] = (diff + imag) % 998244353
                a[offset7 + i] = (diff - imag) % 998244353
                i += 1
            rot1 = rot1 * _RATE4[(~block & -~block).bit_length()] % 998244353
        length += 3
    rot = 1
    for block in range(n >> 2):
        i = block << 2
        rot2 = rot * rot % 998244353
        rot3 = rot2 * rot % 998244353
        a0 = a[i]
        a1 = a[i + 1] * rot
        a2 = a[i + 2] * rot2
        a3 = a[i + 3] * rot3
        imag = (a1 - a3) % 998244353 * _IMAG
        a[i] = (a0 + a2 + (a1 + a3)) % 998244353
        a[i + 1] = (a0 + a2 - (a1 + a3)) % 998244353
        a[i + 2] = (a0 - a2 + imag) % 998244353
        a[i + 3] = (a0 - a2 - imag) % 998244353
        rot = rot * _RATE3[(~block & -~block).bit_length()] % 998244353


def _inverse998(a):
    n = len(a)
    irot = 1
    for block in range(n >> 2):
        i = block << 2
        irot2 = irot * irot % 998244353
        irot3 = irot2 * irot % 998244353
        a0 = a[i]
        a1 = a[i + 1]
        a2 = a[i + 2]
        a3 = a[i + 3]
        imag = (a2 - a3) * _IIMAG % 998244353
        a[i] = (a0 + a1 + (a2 + a3)) % 998244353
        a[i + 1] = (a0 - a1 + imag) * irot % 998244353
        a[i + 2] = (a0 + a1 - (a2 + a3)) * irot2 % 998244353
        a[i + 3] = (a0 - a1 - imag) * irot3 % 998244353
        irot = irot * _IRATE3[(~block & -~block).bit_length()] % 998244353
    h = (n - 1).bit_length()
    length = h - 2 if h >= 2 else h
    if length > 2:
        rot1 = 1
        for block, offset in enumerate(range(0, n, 32)):
            rot2 = rot1 * rot1 % 998244353
            rot3 = rot2 * rot1 % 998244353
            rot4 = rot2 * rot2 % 998244353
            rot5 = rot4 * rot1 % 998244353
            rot6 = rot3 * rot3 % 998244353
            rot7 = rot6 * rot1 % 998244353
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
                imag = (a2 - a3) * _IIMAG % 998244353
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % 998244353
                d0 = even + odd
                d1 = ((diff + imag) * 509520358) % 998244353
                d2 = ((even - odd) * 86583718) % 998244353
                d3 = ((diff - imag) * 625715529) % 998244353
                a[offset + i] = (s0 + d0) % 998244353
                a[offset + i + 16] = (s0 - d0) * rot4 % 998244353
                a[offset + i + 4] = (s1 + d1) * rot1 % 998244353
                a[offset + i + 20] = (s1 - d1) * rot5 % 998244353
                a[offset + i + 8] = (s2 + d2) * rot2 % 998244353
                a[offset + i + 24] = (s2 - d2) * rot6 % 998244353
                a[offset + i + 12] = (s3 + d3) * rot3 % 998244353
                a[offset + i + 28] = (s3 - d3) * rot7 % 998244353
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % 998244353
        length -= 3
    while length > 2:
        p = 1 << (h - length)
        rot1 = 1
        for block, offset in enumerate(range(0, n, p * 8)):
            rot2 = rot1 * rot1 % 998244353
            rot3 = rot2 * rot1 % 998244353
            rot4 = rot2 * rot2 % 998244353
            rot5 = rot4 * rot1 % 998244353
            rot6 = rot3 * rot3 % 998244353
            rot7 = rot6 * rot1 % 998244353
            w1 = rot1 * 509520358 % 998244353
            w5 = rot5 * 509520358 % 998244353
            w2 = rot2 * 86583718 % 998244353
            w6 = rot6 * 86583718 % 998244353
            w3 = rot3 * 625715529 % 998244353
            w7 = rot7 * 625715529 % 998244353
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
                imag = (a2 - a3) * _IIMAG % 998244353
                s0 = even + odd
                s1 = diff + imag
                s2 = even - odd
                s3 = diff - imag
                even = a4 + a5
                odd = a6 + a7
                diff = a4 - a5
                imag = (a6 - a7) * _IIMAG % 998244353
                d0 = even + odd
                d1 = diff + imag
                d2 = even - odd
                d3 = diff - imag
                a[offset + i] = (s0 + d0) % 998244353
                a[offset4 + i] = (s0 - d0) * rot4 % 998244353
                a[offset1 + i] = (s1 * rot1 + d1 * w1) % 998244353
                a[offset5 + i] = (s1 * rot5 - d1 * w5) % 998244353
                a[offset2 + i] = (s2 * rot2 + d2 * w2) % 998244353
                a[offset6 + i] = (s2 * rot6 - d2 * w6) % 998244353
                a[offset3 + i] = (s3 * rot3 + d3 * w3) % 998244353
                a[offset7 + i] = (s3 * rot7 - d3 * w7) % 998244353
                i += 1
            rot1 = rot1 * _IRATE4[(~block & -~block).bit_length()] % 998244353
        length -= 3
    if length == 1:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % 998244353
            a[i + half] = (left - right) % 998244353
    elif length == 2:
        p = n >> 2
        for i in range(p):
            a0 = a[i]
            a1 = a[i + p]
            a2 = a[i + 2 * p]
            a3 = a[i + 3 * p]
            imag = (a2 - a3) * _IIMAG
            a[i] = (a0 + a1 + a2 + a3) % 998244353
            a[i + p] = (a0 - a1 + imag) % 998244353
            a[i + 2 * p] = (a0 + a1 - a2 - a3) % 998244353
            a[i + 3 * p] = (a0 - a1 - imag) % 998244353


def _transform(a, prime, inverse=False):
    if prime != 998244353:
        _ntt(a, prime, inverse)
    elif inverse:
        _inverse998(a)
    else:
        _forward998(a)


def _multiplicative_prime(a, b, prime):
    n = len(a)
    bits = n.bit_length() - 1
    mask = n - 1

    def forward(values):
        spectra = []
        for valuation in range(bits - 1):
            size = n >> (valuation + 2)
            positive = [0] * size
            negative = [0] * size
            index = 1 << valuation
            for i in range(size):
                x = values[index]
                y = values[n - index]
                positive[i] = (x + y) % prime
                negative[i] = (x - y) % prime
                index = index * 5 & mask
            _transform(positive, prime)
            _transform(negative, prime)
            spectra.append((positive, negative))
        spectra.append(([values[n >> 1] % prime], []))
        return spectra

    left = forward(a)
    right = left if a is b else forward(b)
    result = [0] * n
    result[n >> 1] = sum(left[i][0][0] * right[bits - 1 - i][0][0] for i in range(bits)) % prime
    for v in range(bits - 2, -1, -1):
        size = n >> (v + 2)
        positive, negative = left[v]
        yp, yn = right[0]
        factor = 2 if a is b and v else 1
        for k in range(size):
            positive[k] *= factor * yp[k]
            negative[k] *= factor * yn[k]
        first = 0 if a is not b else (v + 1) >> 1
        for i in range(first, v):
            j = v - i
            factor = 2 if a is b and i != j else 1
            xp, xn = left[i]
            yp, yn = right[j]
            for k in range(size):
                positive[k] += factor * xp[k] * yp[k]
                negative[k] += factor * xn[k] * yn[k]
        for k in range(size):
            positive[k] %= prime
            negative[k] %= prime
        _transform(positive, prime, True)
        _transform(negative, prime, True)
        inverse = pow(size << 1, -1, prime)
        index = 1 << v
        for k in range(size):
            result[index] = (positive[k] + negative[k]) * inverse % prime
            result[n - index] = (positive[k] - negative[k]) * inverse % prime
            index = index * 5 & mask
    result[0] = (sum(a) * sum(b) - sum(result)) % prime
    return result


def multiplicative_convolution(a: list[int], b: list[int], mod: int=998244353) -> list[int]:
    """a[i] and b[i] are weights on indices modulo L=len(a), and mod is the
    coefficient modulus. Return a new length-L list with c[k]=sum(a[i]*b[j]
    for i*j%L==k) modulo mod, including zero; inputs remain unchanged.

    Constraints: len(a)=len(b)=L=2^N; N>=0; mod>=1; L<=2^25;
        for mod outside the four supported NTT primes,
        2*L^2*(mod//2)^2<998244353*754974721*469762049*167772161.
    Time: O(L log L), excluding integer bit costs.
    Space: O(L).
    """
    n = len(a)
    if mod == 1:
        return [0] * n
    if n <= 32:
        result = [0] * n
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                result[i * j & (n - 1)] += x * y
        return [value % mod for value in result]
    if mod in _PRIMES:
        return _multiplicative_prime(a, b, mod)
    half = mod // 2
    x = [(value + half) % mod - half for value in a]
    y = x if a is b else [(value + half) % mod - half for value in b]
    bound = sum(map(abs, x)) * sum(map(abs, y))
    if not bound:
        return [0] * n
    product = 1
    result = None
    for prime in _PRIMES:
        residues = _multiplicative_prime(x, y, prime)
        if result is None:
            result = residues
        else:
            inverse = pow(product, -1, prime)
            for i, value in enumerate(residues):
                result[i] += product * ((value - result[i]) * inverse % prime)
        product *= prime
        if product > 2 * bound:
            break
    half = product // 2
    for i, value in enumerate(result):
        if value > half:
            value -= product
        result[i] = value % mod
    return result
