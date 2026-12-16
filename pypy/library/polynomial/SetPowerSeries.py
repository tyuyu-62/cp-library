# Library: https://github.com/tyuyu-62/cp-library
"""Set power series operations by subset convolution."""


_LOW_BITS = 6
_BLOCK = 1 << _LOW_BITS


def _rank_offsets(size):
    count = max(1, size // _BLOCK)
    width = min(size.bit_length(), _LOW_BITS + 1)
    offsets = [0] * (count + 1)
    for high in range(count):
        offsets[high + 1] = offsets[high] + (high.bit_count() + width) * _BLOCK
    return offsets


def _ranked_zeta(values, offsets, mod):
    block = _BLOCK
    count = len(offsets) - 1
    width = min(len(values), block)
    data = [0] * offsets[-1]
    for high in range(count):
        first_mask = high * block
        begin = offsets[high] + high.bit_count() * block
        for low in range(width):
            index = begin + low.bit_count() * block + low
            data[index] = values[first_mask + low] % mod
        end = offsets[high + 1] - block
        bit = 1
        while bit < width:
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


def _accumulate(left, right, out, a, b, count, width, mod):
    block = _BLOCK
    while count >= 4:
        a1 = a - block
        b1 = b + block
        a2 = a1 - block
        b2 = b1 + block
        a3 = a2 - block
        b3 = b2 + block
        for i in range(width):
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
        for i in range(width):
            left[out + i] = (
                left[out + i] + left[a + i] * right[b + i]
                + left[a1 + i] * right[b1 + i]
            ) % mod
        a -= block * 2
        b += block * 2
        count -= 2
    if count:
        for i in range(width):
            left[out + i] = (
                left[out + i] + left[a + i] * right[b + i]
            ) % mod


def _ranked_subset(first, second, mod, divide):
    size = len(first)
    block = _BLOCK
    n = size.bit_length() - 1
    count = size // block
    offsets = _rank_offsets(size)
    left = _ranked_zeta(first, offsets, mod)
    if divide:
        right = _ranked_zeta([-value for value in second], offsets, mod)
    elif first is second:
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
        if divide:
            degrees = range(1, n + 1)
        else:
            degrees = range(min(2 * last, n), rank - 1, -1)
        for d in degrees:
            out = pos + d * block
            if divide:
                j = 1
            elif d <= last:
                for i in range(block):
                    left[out + i] = left[out + i] * right[start + i] % mod
                j = 1
            else:
                j = d - last
            _accumulate(
                left, right, out, out - j * block, start + j * block,
                min(d, last) - j + 1, block, mod,
            )
    return _ranked_extract(left, starts, size, mod)


def _subset_convolution_naive(first, second, mod):
    size = len(first)
    result = [0] * size
    if not size:
        return result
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


def subset_convolution(first, second, mod: int = 998244353) -> list[int]:
    """Return c[S] = sum(first[T] * second[S ^ T]) over T subset S, modulo mod.

    Constraints:
        len(first) == len(second) is zero or a power of two; 1 <= mod.

    Time:
        O(3^N) for N <= 15, otherwise O(N^2 2^N), where len(first) = 2^N.

    Space:
        O(N 2^N).
    """
    size = len(first)
    if not size:
        return []
    if size != len(second) or size & (size - 1):
        raise ValueError("lengths must be equal powers of two")
    if size <= 32768 and (
        max(map(abs, first)) * max(map(abs, second)) * size < 1 << 63
    ):
        result = [0] * size
        result[0] = first[0] * second[0] % mod
        for mask in range(1, size):
            rest = mask ^ (mask & -mask)
            submask = rest
            value = 0
            while True:
                other = mask ^ submask
                value += (
                    first[submask] * second[other]
                    + first[other] * second[submask]
                )
                if not submask:
                    break
                submask = (submask - 1) & rest
            result[mask] = value % mod
        return result
    if size <= 4096:
        return _subset_convolution_naive(first, second, mod)
    return _ranked_subset(first, second, mod, False)


def _subset_divide(first, second, mod):
    size = len(first)
    if size <= 256:
        result = [0] * size
        for mask in range(size):
            value = first[mask]
            submask = mask
            while submask:
                value -= second[submask] * result[mask ^ submask]
                submask = (submask - 1) & mask
            result[mask] = value % mod
        return result
    return _ranked_subset(first, second, mod, True)


def _set_power_series_from_derivatives(derivatives, series, mod):
    size = len(series)
    count = len(derivatives) - 1
    if count == 0:
        return [derivatives[0]] + [0] * (size - 1)
    if count == 1:
        coefficient = derivatives[1]
        result = [coefficient * value % mod for value in series]
        result[0] = derivatives[0]
        return result
    log_size = size.bit_length() - 1
    if size < 16384:
        values = [[value] for value in derivatives]
        block_size = 1
        for bit in range(log_size):
            block = series[block_size:2 * block_size]
            for degree in range(min(count, log_size - bit - 1) + 1):
                if degree == count:
                    values[degree].extend([0] * block_size)
                else:
                    values[degree].extend(
                        subset_convolution(values[degree + 1], block, mod)
                    )
            block_size <<= 1
        return values[0]
    block = _BLOCK
    stride = (log_size + 1) * block
    blocks = []
    for level in range(log_size):
        length = 1 << level
        offsets = _rank_offsets(length)
        ranked = _ranked_zeta(series[length:length * 2], offsets, mod)
        blocks.append((ranked, offsets))
    start = log_size - count
    result = [0] * ((log_size + 1) * size)
    positions = list(range(0, len(result), stride))
    constant = [derivatives[-1]] * block
    for pos in range(0, (1 << start) * (log_size + 1), stride):
        result[pos:pos + block] = constant
    for stage in range(start + 1, log_size + 1):
        for level in range(stage - 1, -1, -1):
            length = 1 << level
            ranked, offsets = blocks[level]
            width = min(length, block)
            shift = length if length < block else length * (log_size + 1)
            for high in range(len(offsets) - 1):
                left = positions[high]
                right = offsets[high]
                last = high.bit_count() + _LOW_BITS
                for d in range(level + 1):
                    a = left + d * block
                    out = a + shift + block
                    for i in range(width):
                        result[out + i] = result[a + i] * ranked[right + i] % mod
                    _accumulate(
                        result, ranked, out, a - block, right + block,
                        min(d, last), width, mod,
                    )
        for level in range(1, min(stage, _LOW_BITS)):
            length = 1 << level
            for d in range(1, level + 1):
                for i in range(d * block, d * block + length):
                    result[i + length] = (result[i + length] + result[i]) % mod
        for level in range(_LOW_BITS, stage):
            length = 1 << level
            shift = length * (log_size + 1)
            for pos in range(block, shift, stride):
                for i in range(pos, pos + level * block):
                    result[i + shift] = (result[i + shift] + result[i]) % mod
        constant = [derivatives[log_size - stage]] * block
        for pos in range(0, (1 << stage) * (log_size + 1), stride):
            result[pos:pos + block] = constant
    return _ranked_extract(result, positions, size, mod)


def set_power_series_power(series, exponent: int, mod: int = 998244353) -> list[int]:
    """Return series raised to exponent under subset convolution, modulo mod.

    Constraints:
        len(series) is zero or a power of two; 0 <= exponent; 1 <= mod.

    Time:
        O(N^2 2^N + (N + 1) log(exponent + 1)), where len(series) = 2^N.

    Space:
        O(N 2^N).
    """
    size = len(series)
    if not size:
        return []
    if exponent == 0:
        return [1] + [0] * (size - 1)
    if size & (size - 1):
        raise ValueError("lengths must be equal powers of two")
    if exponent == 1:
        return [value % mod for value in series]
    if exponent == 2:
        return subset_convolution(series, series, mod)
    log_size = size.bit_length() - 1
    constant = series[0] % mod
    if constant == 0 and exponent > log_size:
        return [0] * size
    count = min(log_size, exponent)
    derivatives = [pow(constant, exponent, mod)]
    coefficient = 1
    for degree in range(1, count + 1):
        coefficient = coefficient * (exponent - degree + 1) % mod
        derivatives.append(coefficient * pow(constant, exponent - degree, mod) % mod)
    return _set_power_series_from_derivatives(derivatives, series, mod)


def set_power_series_exp(series, mod: int = 998244353) -> list[int]:
    """Return sum(series**k / k!) under subset convolution, modulo mod.

    Constraints:
        len(series) is zero or a power of two; series[0] == 0.
        mod is prime and larger than log2(len(series)).

    Time:
        O(N^2 2^N), where len(series) = 2^N.

    Space:
        O(N 2^N).
    """
    size = len(series)
    if not size:
        return []
    if size & (size - 1):
        raise ValueError("length must be a power of two")
    result = [1]
    while len(result) < size:
        block_size = len(result)
        result.extend(subset_convolution(result, series[block_size:2 * block_size], mod))
    return result


def set_power_series_log(series, mod: int = 998244353) -> list[int]:
    """Return the logarithm of series under subset convolution, modulo mod.

    Constraints:
        len(series) is zero or a power of two; series[0] == 1 modulo mod.
        mod is prime and larger than log2(len(series)).

    Time:
        O(N^2 2^N), where len(series) = 2^N.

    Space:
        O(N 2^N).
    """
    size = len(series)
    if not size:
        return []
    if size & (size - 1):
        raise ValueError("length must be a power of two")
    result = [0]
    while len(result) < size:
        block_size = len(result)
        result.extend(_subset_divide(series[block_size:2 * block_size], series[:block_size], mod))
    return result


def set_power_series_compose(polynomial, series, mod: int = 998244353) -> list[int]:
    """Return f(series) modulo mod, with polynomial[k] the coefficient of t**k in f.

    The result has len(series) coefficients indexed by subset mask.

    Constraints:
        len(series) is zero or a power of two; 1 <= mod.

    Time:
        O(N^2 2^N + (N + 1) M), where len(series) = 2^N and M = len(polynomial).

    Space:
        O(N 2^N + M).
    """
    size = len(series)
    if not size:
        return []
    if not polynomial:
        return [0] * size
    count = min(size.bit_length() - 1, len(polynomial) - 1)
    constant = series[0] % mod
    derivatives = []
    if constant == 0:
        derivatives.append(polynomial[0] % mod)
        factorial = 1
        for degree in range(1, count + 1):
            factorial = factorial * degree % mod
            derivatives.append(polynomial[degree] * factorial % mod)
    else:
        current = [value % mod for value in polynomial]
        for degree in range(count + 1):
            value = 0
            for coefficient in reversed(current):
                value = (value * constant + coefficient) % mod
            derivatives.append(value)
            if degree < count:
                for index in range(len(current) - 1):
                    current[index] = current[index + 1] * (index + 1) % mod
                current.pop()
    return _set_power_series_from_derivatives(derivatives, series, mod)


def set_power_series_power_projection(
    series, weights, length: int, mod: int = 998244353
) -> list[int]:
    """Return sum(weights[S] * (series**k)[S]) modulo mod for 0 <= k < length.

    Powers use subset convolution, and the result has length entries.

    Constraints:
        len(series) == len(weights) is zero or a power of two; 0 <= length; 1 <= mod.

    Time:
        O(N^2 2^N + (N + 1) length), where len(series) = 2^N.

    Space:
        O(N 2^N + length).
    """
    if not length:
        return []
    if not series:
        return [0] * length
    if length == 1:
        return [weights[0] % mod]
    if length == 2:
        return [weights[0] % mod, sum(a * b for a, b in zip(series, weights)) % mod]
    count = min(len(series).bit_length() - 1, length - 1)
    size = len(series)
    log_size = size.bit_length() - 1
    state = list(reversed(weights))
    coefficients = []
    for degree in range(count + 1):
        coefficients.append(state[-1] % mod)
        if degree == count:
            break
        state[-1] = 0
        for bit_index in range(log_size - degree):
            block_size = 1 << bit_index
            begin = size - 2 * block_size
            target = size - block_size
            contribution = subset_convolution(
                state[begin:target], series[block_size:2 * block_size], mod
            )
            for index in range(block_size):
                state[target + index] = (state[target + index] + contribution[index]) % mod
                state[begin + index] = 0
    result = [0] * length
    constant = series[0] % mod
    if constant == 0:
        result[0] = coefficients[0]
        factorial = 1
        for degree in range(1, len(coefficients)):
            factorial = factorial * degree % mod
            result[degree] = coefficients[degree] * factorial % mod
        return result
    row = [0] * (count + 1)
    row[0] = 1
    result[0] = coefficients[0]
    for exponent in range(1, length):
        limit = min(count, exponent)
        for degree in range(limit, 0, -1):
            row[degree] = row[degree - 1] * exponent % mod
        row[0] = row[0] * constant % mod
        value = 0
        for degree in range(limit + 1):
            value = (value + coefficients[degree] * row[degree]) % mod
        result[exponent] = value
    return result
