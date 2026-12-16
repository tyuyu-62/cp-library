# Library: https://github.com/tyuyu-62/cp-library
def _make_ntt_info(mod: int, primitive_root: int):
    rank = (mod - 1 & 1 - mod).bit_length() - 1
    roots = [1] * (rank + 1)
    inverse_roots = [1] * (rank + 1)
    roots[rank] = pow(primitive_root, mod - 1 >> rank, mod)
    inverse_roots[rank] = pow(roots[rank], mod - 2, mod)
    for i in range(rank - 1, -1, -1):
        roots[i] = roots[i + 1] * roots[i + 1] % mod
        inverse_roots[i] = inverse_roots[i + 1] * inverse_roots[i + 1] % mod
    rate2 = [0] * (rank + 1)
    product = 1
    rate2[1] = mod - 1
    for i in range(rank - 2):
        rate2[i + 2] = -roots[i + 2] * product % mod
        product = product * inverse_roots[i + 2] % mod
    rate3 = [0] * (rank + 1)
    inverse_rate3 = [0] * (rank + 1)
    product = 1
    inverse_product = 1
    for i in range(rank - 2):
        rate3[i + 1] = roots[i + 3] * product % mod
        inverse_rate3[i + 1] = inverse_roots[i + 3] * inverse_product % mod
        product = product * inverse_roots[i + 3] % mod
        inverse_product = inverse_product * roots[i + 3] % mod
    return (
        roots[2],
        inverse_roots[2],
        tuple(rate2),
        tuple(rate3),
        tuple(inverse_rate3),
    )


_NTT_INFO = {
    754974721: _make_ntt_info(754974721, 11),
    469762049: _make_ntt_info(469762049, 3),
    167772161: _make_ntt_info(167772161, 3),
}


def _ntt(a: list[int], mod: int) -> None:
    n = len(a)
    h = (n - 1).bit_length()
    imag, _, _, rate3, _ = _NTT_INFO[mod]
    length = h & 1
    if length:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % mod
            a[i + half] = (left - right) % mod
    while length < h - 2:
        quarter = 1 << h - length - 2
        rotation = 1
        for block in range(1 << length):
            rotation2 = rotation * rotation % mod
            rotation3 = rotation2 * rotation % mod
            offset = block << h - length
            for i in range(quarter):
                a0 = a[offset + i]
                a1 = a[offset + quarter + i] * rotation
                a2 = a[offset + quarter * 2 + i] * rotation2
                a3 = a[offset + quarter * 3 + i] * rotation3
                imaginary = (a1 - a3) % mod * imag
                a[offset + i] = (a0 + a2 + a1 + a3) % mod
                a[offset + quarter + i] = (a0 + a2 - a1 - a3) % mod
                a[offset + quarter * 2 + i] = (a0 - a2 + imaginary) % mod
                a[offset + quarter * 3 + i] = (a0 - a2 - imaginary) % mod
            rotation = rotation * rate3[(~block & -~block).bit_length()] % mod
        length += 2


def _ntt_inv(a, mod):
    n = len(a)
    h = (n - 1).bit_length()
    _, inverse_imag, _, _, inverse_rate3 = _NTT_INFO[mod]
    length = h - 2
    while length > 1:
        quarter = 1 << h - length
        rotation = 1
        for block in range(1 << length - 2):
            rotation2 = rotation * rotation % mod
            rotation3 = rotation2 * rotation % mod
            offset = block << h - length + 2
            for i in range(quarter):
                a0 = a[offset + i]
                a1 = a[offset + quarter + i]
                a2 = a[offset + quarter * 2 + i]
                a3 = a[offset + quarter * 3 + i]
                imaginary = (a2 - a3) * inverse_imag % mod
                a[offset + i] = (a0 + a1 + a2 + a3) % mod
                a[offset + quarter + i] = (a0 - a1 + imaginary) * rotation % mod
                a[offset + quarter * 2 + i] = (a0 + a1 - a2 - a3) * rotation2 % mod
                a[offset + quarter * 3 + i] = (
                    (a0 - a1 - imaginary) * rotation3 % mod
                )
            rotation = (
                rotation * inverse_rate3[(~block & -~block).bit_length()] % mod
            )
        length -= 2
    if length:
        half = n >> 1
        for i in range(half):
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % mod
            a[i + half] = (left - right) % mod


def _multiply_blocks(x, y, mod):
    rate = _NTT_INFO[mod][2]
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
        x[i] = (a0 * b0 + root * ((a1 * b3 + a2 * b2 + a3 * b1) % mod)) % mod
        x[i + 1] = (a0 * b1 + a1 * b0 + root * ((a2 * b3 + a3 * b2) % mod)) % mod
        x[i + 2] = (a0 * b2 + a1 * b1 + a2 * b0 + root * (a3 * b3 % mod)) % mod
        x[i + 3] = (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) % mod
        root = root * rate[(~block & -~block).bit_length()] % mod


_MOD = 998244353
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
                a[i] = value % _MOD
                a[i + half] = -value % _MOD
        else:
            for i in range(half):
                left = a[i]
                right = a[i + half]
                a[i] = (left + right) % _MOD
                a[i + half] = (left - right) % _MOD
    elif length == 2:
        p = n >> 2
        if zero_half > 0:
            for i in range(p):
                a0 = a[i]
                a1 = a[i + p]
                imag = a1 * _IMAG
                a[i] = (a0 + a1) % _MOD
                a[i + p] = (a0 - a1) % _MOD
                a[i + 2 * p] = (a0 + imag) % _MOD
                a[i + 3 * p] = (a0 - imag) % _MOD
        elif zero_half < 0:
            for i in range(p):
                a2 = a[i + 2 * p]
                a3 = a[i + 3 * p]
                imag = a3 * _IMAG
                a[i] = (a2 + a3) % _MOD
                a[i + p] = (a2 - a3) % _MOD
                a[i + 2 * p] = (-a2 - imag) % _MOD
                a[i + 3 * p] = (-a2 + imag) % _MOD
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


def _butterfly_blocks_inv(a):
    n = len(a)
    h = (n - 1).bit_length()
    length = h - 2 if h >= 2 else h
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


def _multiply998(x, y):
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
        x[i] = (a0 * b0 + root * ((a1 * b3 + a2 * b2 + a3 * b1) % _MOD)) % _MOD
        x[i + 1] = (a0 * b1 + a1 * b0 + root * ((a2 * b3 + a3 * b2) % _MOD)) % _MOD
        x[i + 2] = (a0 * b2 + a1 * b1 + a2 * b0 + root * (a3 * b3 % _MOD)) % _MOD
        x[i + 3] = (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) % _MOD
        root = root * _PRODUCT_RATE[(~block & -~block).bit_length()] % _MOD


def _cyclic_prime(a, b, size, mod):
    x = [v % mod for v in a]
    y = x if a is b else [v % mod for v in b]
    return _cyclic_transform(x, y, size, mod)


def _cyclic_transform(x, y, size, mod):
    n = len(x)
    x += [0] * (size - n)
    if x is not y:
        y += [0] * (size - n)
    if mod == 998244353:
        _butterfly_blocks(x, int(n != size))
        if x is not y:
            _butterfly_blocks(y, int(n != size))
        _multiply998(x, y)
        del y
        _butterfly_blocks_inv(x)
    else:
        _ntt(x, mod)
        if x is not y:
            _ntt(y, mod)
        _multiply_blocks(x, y, mod)
        del y
        _ntt_inv(x, mod)
    inverse = mod - (mod - 1) // (size >> 2)
    if n == size:
        return [v * inverse % mod for v in x]
    return [(x[i] + x[n + i]) * inverse % mod for i in range(n)]


def _cyclic_crt(x, y, size, mod):
    n = len(x)
    limit = 2 * min(sum(map(abs, x)) * max(map(abs, y)), sum(map(abs, y)) * max(map(abs, x)))
    if not limit:
        return [0] * n
    product = 998244353
    result = _cyclic_prime(x, y, size, product)
    if product > limit:
        half = product >> 1
        return [(v if v <= half else v - product) % mod for v in result]
    for prime in _NTT_INFO:
        residues = _cyclic_prime(x, y, size, prime)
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


def multiplicative_convolution(a: list[int], b: list[int], mod: int = 998244353) -> list[int]:
    """a[i] and b[i] are weights on indices modulo the prime P=len(a), and mod is the
    coefficient modulus. Return a new length-P list with c[k]=sum(a[i]*b[j] for
    i*j%P==k) modulo mod, including index zero. Inputs remain unchanged.

    Constraints: len(a)=len(b)=P is prime; mod>=1; S=next_power_of_two(2*P-3)<=2^23;
        for mod outside the four supported primes, 2*(P-1)*(mod//2)^2<998244353*754974721*469762049*167772161.
    Time: O(P log P + sqrt(P) + g*omega(P-1)*log P), where g is the least primitive root.
    Space: O(P).
    """
    prime = len(a)
    if mod == 1:
        return [0] * prime
    if prime <= 32:
        result = [0] * prime
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                result[i * j % prime] += x * y
        return [v % mod for v in result]
    g = _primitive_root(prime)
    order = [0] * (prime - 1)
    half = prime >> 1
    power = 1
    for i in range(half):
        order[i] = power
        order[half + i] = prime - power
        power = power * g % prime
    n = prime - 1
    size = n if n & (n - 1) == 0 else 2 << (n - 1).bit_length()
    if mod == 998244353 or mod in _NTT_INFO:
        x = [a[i] % mod for i in order]
        y = x if a is b else [b[i] % mod for i in order]
        product = _cyclic_transform(x, y, size, mod)
    else:
        half = mod >> 1
        x = [(a[i] + half) % mod - half for i in order]
        y = x if a is b else [(b[i] + half) % mod - half for i in order]
        product = _cyclic_crt(x, y, size, mod)
    result = [0] * prime
    result[0] = (a[0] * sum(b) + b[0] * (sum(a) - a[0])) % mod
    for i, index in enumerate(order):
        result[index] = product[i]
    return result
