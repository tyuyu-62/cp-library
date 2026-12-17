# Library: https://github.com/tyuyu-62/cp-library
_MASK = (1 << 64) - 1
_HALF = 1 << 63


_P1 = 998244353
_P2 = 1004535809
_P3 = 754974721
_P4 = 985661441
_P5 = 935329793
_P12 = _P1 * _P2
_P34 = _P3 * _P4
_P1234 = _P12 * _P34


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
    _P1: _make_ntt_info(_P1, 3),
    _P2: _make_ntt_info(_P2, 3),
    _P3: _make_ntt_info(_P3, 11),
    _P4: _make_ntt_info(_P4, 3),
    _P5: _make_ntt_info(_P5, 3),
}
_PRIMES = tuple(_NTT_INFO)


def _specialize_mod(mod):
    if mod == _P1:
        return _P1
    if mod == _P2:
        return _P2
    if mod == _P3:
        return _P3
    if mod == _P4:
        return _P4
    return _P5


def _ntt(a: list[int], mod: int) -> None:
    n = len(a)
    h = (n - 1).bit_length()
    imag, _, _, rate3, _ = _NTT_INFO[mod]
    length = h & 1
    if length:
        half = n >> 1
        for i in range(half):
            mod = _specialize_mod(mod)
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
                mod = _specialize_mod(mod)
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
                mod = _specialize_mod(mod)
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
            mod = _specialize_mod(mod)
            left = a[i]
            right = a[i + half]
            a[i] = (left + right) % mod
            a[i + half] = (left - right) % mod


def _multiply_blocks(x, y, mod):
    rate = _NTT_INFO[mod][2]
    root = 1
    for block, i in enumerate(range(0, len(x), 4)):
        mod = _specialize_mod(mod)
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


def _convolution_overlap(a, b, size, mod):
    overlap = len(a) - 1
    step = size - overlap
    inverse = mod - (mod - 1) // (size >> 2)
    x = [v * inverse % mod for v in a]
    x += [0] * (size - len(a))
    _ntt(x, mod)
    result = []
    length = len(b) + overlap
    for start in range(0, length, step):
        if start:
            y = [v % mod for v in b[start - overlap:start + step]]
        else:
            y = [0] * overlap + [v % mod for v in b[:step]]
        y += [0] * (size - len(y))
        _ntt(y, mod)
        _multiply_blocks(y, x, mod)
        _ntt_inv(y, mod)
        result.extend(y[overlap:overlap + min(step, length - start)])
    return result


def _prime_convolution(a, b, size, result_size, mod):
    if len(b) >= max(4096, 16 * len(a)):
        return _convolution_overlap(a, b, 8 << (len(a) - 1).bit_length(), mod)
    wrapped = result_size == (size >> 1) + 1
    if wrapped:
        size >>= 1
        result_size -= 1
    x = [v % mod for v in a]
    x += [0] * (size - len(a))
    _ntt(x, mod)
    if a is b:
        y = x
    else:
        y = [v % mod for v in b]
        y += [0] * (size - len(b))
        _ntt(y, mod)
    _multiply_blocks(x, y, mod)
    del y
    _ntt_inv(x, mod)
    inverse = mod - (mod - 1) // (size >> 2)
    del x[result_size:]
    for i in range(result_size):
        x[i] = x[i] * inverse % mod
    if wrapped:
        top = a[-1] * b[-1] % mod
        x[0] = (x[0] - top) % mod
        x.append(top)
    return x


def _join(lo, mid, radix):
    half = radix // 2
    result = []
    for i, value in enumerate(mid):
        if value > half or value == half and lo[i] > _P12 // 2:
            value -= radix
        result.append((lo[i] + _P12 * value) & _MASK)
    return result


def convolution(a: list[int], b: list[int]) -> list[int]:
    """a and b are coefficient lists in increasing degree order. Return a new list of
    length len(a)+len(b)-1 with c[k]=sum(a[i]*b[k-i]) over valid indices modulo 2^64. If
    either input is empty, return [].

    Constraints: Integer lists of lengths N,M; N+M-1<=2^21 when N,M>0.
    Time: O(N*M) for direct multiplication, otherwise O(K*S log S), K<=5, S=next_power_of_two(N+M-1).
    Space: O(S).
    """
    n, m = len(a), len(b)
    if not n or not m:
        return []
    length = n + m - 1
    if n > m:
        a, b = b, a
        n, m = m, n
    if n <= 32 or n * m <= 4096:
        if n == 1:
            value = a[0] & _MASK
            return [(value * (v & _MASK)) & _MASK for v in b]
        narrow = max(map(abs, a)).bit_length() + (n - 1).bit_length() + max(map(abs, b)).bit_length() <= 63
        if narrow or m < 2048 or n - a.count(0) <= 4:
            if not narrow:
                a = [v & _MASK for v in a]
                b = [v & _MASK for v in b]
            result = [0] * length
            for i, value in enumerate(a):
                if value:
                    for j, other in enumerate(b):
                        result[i + j] += value * other
            return [v & _MASK for v in result]
    size = 1 << (length - 1).bit_length()
    x = [((v + _HALF) & _MASK) - _HALF for v in a]
    y = x if a is b else [((v + _HALF) & _MASK) - _HALF for v in b]
    bound = min(sum(map(abs, x)) * max(map(abs, y)), sum(map(abs, y)) * max(map(abs, x)))
    if not bound:
        return [0] * length
    bound *= 2
    lo = _prime_convolution(x, y, size, length, _P1)
    if bound < _P1:
        return [(v if v <= _P1 // 2 else v - _P1) & _MASK for v in lo]
    second = _prime_convolution(x, y, size, length, _P2)
    inv = pow(_P1, -1, _P2)
    for i in range(length):
        lo[i] += _P1 * ((second[i] - lo[i]) * inv % _P2)
    del second
    if bound < _P12:
        return [(v if v <= _P12 // 2 else v - _P12) & _MASK for v in lo]
    mid = _prime_convolution(x, y, size, length, _P3)
    inv = pow(_P12, -1, _P3)
    for i in range(length):
        mid[i] = (mid[i] - lo[i] % _P3) * inv % _P3
    if bound < _P12 * _P3:
        return _join(lo, mid, _P3)
    fourth = _prime_convolution(x, y, size, length, _P4)
    inv = pow(_P12, -1, _P4)
    inv3 = pow(_P3, -1, _P4)
    for i in range(length):
        digit = (fourth[i] - lo[i] % _P4) * inv % _P4
        mid[i] += _P3 * ((digit - mid[i]) * inv3 % _P4)
    del fourth
    if bound < _P1234:
        return _join(lo, mid, _P34)
    high = _prime_convolution(x, y, size, length, _P5)
    scale = _P12 % _P5
    inv = pow(_P1234, -1, _P5)
    step = _P1234 & _MASK
    result = []
    for i in range(length):
        low = lo[i]
        middle = mid[i]
        last = ((high[i] - low % _P5 - middle % _P5 * scale) % _P5) * inv % _P5
        if last > _P5 // 2 or last == _P5 // 2 and (
            middle > _P34 // 2 or middle == _P34 // 2 and low > _P12 // 2
        ):
            last -= _P5
        result.append((low + _P12 * middle + step * last) & _MASK)
    return result
