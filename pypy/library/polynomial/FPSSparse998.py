# Library: https://github.com/tyuyu-62/cp-library
"""Sparse formal power series operations over 998244353.

A sparse series is represented by a list of ``(degree, coefficient)``
pairs in strictly increasing degree order. Coefficients must be nonzero
integers in the range [0, 998244353). Functions do not modify inputs and
return a dense coefficient list of the requested length.
"""


MOD = 998244353
_INV2 = 499122177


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


def _inverses(n):
    inverses = [1] * n
    for i in range(2, n):
        inverses[i] = -inverses[MOD % i] * (MOD // i) % MOD
    return inverses


def _propagate(result, degrees, values, weights=None, shift=0):
    n = len(result)
    budget = (n - shift) >> 8
    for i in range(shift, n):
        value = result[i]
        if not value:
            continue
        budget -= 1
        if budget < 0:
            return False
        value %= MOD
        if weights is not None and i != shift:
            value = value * pow(i - shift, -1, MOD) % MOD
        result[i] = value
        for j in range(len(degrees)):
            k = i + degrees[j]
            if k >= n:
                break
            if weights:
                result[k] += (weights[j] - (k - shift) * values[j]) % MOD * value
            else:
                result[k] += values[j] * value
    return True


def _fill_series(result, degrees, values, inverses=None):
    n = len(result)
    count = len(degrees)
    if count == 1:
        degree = degrees[0]
        factor = values[0]
        if inverses is None:
            for i in range(degree, n):
                result[i] = (result[i] + factor * result[i - degree]) % MOD
        else:
            for i in range(degree, n):
                result[i] = factor * result[i - degree] % MOD * inverses[i] % MOD
        return result
    for used in range(1, count + 1):
        end = degrees[used] if used < count else n
        for i in range(degrees[used - 1], end):
            total = result[i]
            j = 0
            while j + 7 < used:
                total = (
                    total
                    + values[j] * result[i - degrees[j]]
                    + values[j + 1] * result[i - degrees[j + 1]]
                    + values[j + 2] * result[i - degrees[j + 2]]
                    + values[j + 3] * result[i - degrees[j + 3]]
                    + values[j + 4] * result[i - degrees[j + 4]]
                    + values[j + 5] * result[i - degrees[j + 5]]
                    + values[j + 6] * result[i - degrees[j + 6]]
                    + values[j + 7] * result[i - degrees[j + 7]]
                ) % MOD
                j += 8
            while j + 1 < used:
                total += values[j] * result[i - degrees[j]] + values[j + 1] * result[i - degrees[j + 1]]
                j += 2
            if j < used:
                total += values[j] * result[i - degrees[j]]
            if inverses is None:
                result[i] = total % MOD
            else:
                result[i] = total % MOD * inverses[i] % MOD
    return result


def _negative_terms(terms, deg, factor):
    degrees = []
    values = []
    for i in range(1, len(terms)):
        d, v = terms[i]
        if d >= deg:
            break
        degrees.append(d)
        values.append(-v * factor % MOD)
    return degrees, values


def fps_inv_sparse(
    terms: list[tuple[int, int]],
    deg: int,
) -> list[int]:
    """Return the inverse of a sparse series modulo x**deg.

    Constraints:
        terms[0] is a nonzero constant term.
        deg >= 0.

    Time:
        O(deg * (K + 1)), where K is the number of nonconstant terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    inverse = pow(terms[0][1], MOD - 2, MOD)
    result = [0] * deg
    result[0] = inverse
    degrees, values = _negative_terms(terms, deg, inverse)
    if degrees and degrees[0] >= 32 and deg >= 256:
        if _propagate(result, degrees, values):
            return result
        result = [0] * deg
        result[0] = inverse
    return _fill_series(result, degrees, values)


def fps_div_sparse(
    numerator: list[int],
    denominator: list[tuple[int, int]],
    deg: int,
) -> list[int]:
    """Divide a dense series by a sparse series modulo x**deg.

    Constraints:
        denominator[0] is a nonzero constant term.
        deg >= 0.

    Time:
        O(deg * (K + 1)), where K is the number of nonconstant denominator
        terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    inverse = pow(denominator[0][1], MOD - 2, MOD)
    result = [0] * deg
    for i in range(min(deg, len(numerator))):
        result[i] = numerator[i] * inverse % MOD
    degrees, values = _negative_terms(denominator, deg, inverse)
    return _fill_series(result, degrees, values)


def fps_log_sparse(
    terms: list[tuple[int, int]],
    deg: int,
) -> list[int]:
    """Return log(f) modulo x**deg for a sparse f with f[0] == 1.

    Constraints:
        terms[0] == (0, 1).
        deg >= 0.

    Time:
        O(deg * (K + 1)), where K is the number of nonconstant terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    result = [0] * deg
    degrees, values = _negative_terms(terms, deg, 1)
    if not degrees:
        return result
    for d, v in zip(degrees, values):
        result[d] = -d * v % MOD
    if degrees[0] >= 32 and deg >= 256:
        if _propagate(result, degrees, values):
            for i in range(degrees[0], deg):
                if result[i]:
                    result[i] = result[i] * pow(i, -1, MOD) % MOD
            return result
        result = [0] * deg
        for d, v in zip(degrees, values):
            result[d] = -d * v % MOD
    _fill_series(result, degrees, values)
    inverses = _inverses(deg)
    for i in range(degrees[0], deg):
        result[i] = result[i] * inverses[i] % MOD
    return result


def fps_exp_sparse(
    terms: list[tuple[int, int]],
    deg: int,
) -> list[int]:
    """Return exp(f) modulo x**deg for a sparse f with f[0] == 0.

    A zero constant term is omitted from ``terms``.

    Constraints:
        terms does not contain a degree-zero term.
        deg >= 0.

    Time:
        O(deg * (K + 1)), where K is the number of terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    result = [0] * deg
    result[0] = 1
    degrees = []
    values = []
    for d, v in terms:
        if d >= deg:
            break
        degrees.append(d)
        values.append(d * v % MOD)
    if not degrees:
        return result
    if degrees[0] >= 32 and deg >= 256:
        if _propagate(result, degrees, values, ()):
            return result
        result = [0] * deg
        result[0] = 1
    return _fill_series(result, degrees, values, _inverses(deg))


def _power_series(terms, exponent, deg, shift, constant):
    n = deg - shift
    result = [0] * deg
    result[shift] = constant
    leading, first = terms[0]
    limit = min(deg, leading + n)
    if len(terms) == 1 or terms[1][0] >= limit:
        return result
    inverse = pow(first, MOD - 2, MOD)
    degrees = []
    values = []
    weights = []
    for index in range(1, len(terms)):
        d, v = terms[index]
        if d >= limit:
            break
        d -= leading
        v = v * inverse % MOD
        degrees.append(d)
        values.append(v)
        weights.append((exponent + 1) * d % MOD * v % MOD)
    if degrees[0] >= 32 and n >= 256:
        if _propagate(result, degrees, values, weights, shift):
            return result
        result = [0] * deg
        result[shift] = constant
    inverses = _inverses(n)
    count = len(degrees)
    for used in range(1, count + 1):
        end = degrees[used] if used < count else n
        for i in range(shift + degrees[used - 1], shift + end):
            total = weighted = 0
            j = 0
            while j + 7 < used:
                u0 = result[i - degrees[j]]
                u1 = result[i - degrees[j + 1]]
                u2 = result[i - degrees[j + 2]]
                u3 = result[i - degrees[j + 3]]
                u4 = result[i - degrees[j + 4]]
                u5 = result[i - degrees[j + 5]]
                u6 = result[i - degrees[j + 6]]
                u7 = result[i - degrees[j + 7]]
                total = (
                    total
                    + values[j] * u0
                    + values[j + 1] * u1
                    + values[j + 2] * u2
                    + values[j + 3] * u3
                    + values[j + 4] * u4
                    + values[j + 5] * u5
                    + values[j + 6] * u6
                    + values[j + 7] * u7
                ) % MOD
                weighted = (
                    weighted
                    + weights[j] * u0
                    + weights[j + 1] * u1
                    + weights[j + 2] * u2
                    + weights[j + 3] * u3
                    + weights[j + 4] * u4
                    + weights[j + 5] * u5
                    + weights[j + 6] * u6
                    + weights[j + 7] * u7
                ) % MOD
                j += 8
            while j < used:
                value = result[i - degrees[j]]
                total += values[j] * value
                weighted += weights[j] * value
                j += 1
            result[i] = (weighted % MOD * inverses[i - shift] - total) % MOD
    return result


def fps_pow_sparse(
    terms: list[tuple[int, int]],
    exponent: int,
    deg: int,
) -> list[int]:
    """Return f**exponent modulo x**deg for a sparse series f.

    Constraints:
        exponent >= 0.
        deg >= 0.

    Time:
        O(deg * (K + 1) + log(exponent + 1)), where K is the number of terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    if exponent == 0:
        return [1] + [0] * (deg - 1)
    if not terms:
        return [0] * deg
    shift = terms[0][0] * exponent
    if shift >= deg:
        return [0] * deg
    if exponent == 1:
        result = [0] * deg
        for d, v in terms:
            if d >= deg:
                break
            result[d] = v
        return result
    if exponent == 2:
        result = [0] * deg
        for j, (d, v) in enumerate(terms):
            if 2 * d >= deg:
                break
            result[d * 2] = (result[d * 2] + v * v) % MOD
            twice = v * 2
            for k in range(j + 1, len(terms)):
                e, x = terms[k]
                if d + e >= deg:
                    break
                result[d + e] = (result[d + e] + twice * x) % MOD
        return result
    constant = pow(terms[0][1], exponent, MOD)
    return _power_series(terms, exponent % MOD, deg, shift, constant)


def fps_sqrt_sparse(
    terms: list[tuple[int, int]],
    deg: int,
) -> list[int]:
    """Return a square root of f modulo x**deg, or None.

    The smaller modular square root of the first nonzero coefficient is
    selected. Coefficients from degree deg onward are treated as zero to
    select otherwise non-unique trailing coefficients.

    Constraints:
        deg >= 0.

    Time:
        O(deg * (K + 1) + log(MOD)), where K is the number of terms.

    Space:
        O(deg + K).
    """
    if deg <= 0:
        return []
    if not terms or terms[0][0] >= deg:
        return [0] * deg
    leading, value = terms[0]
    if leading & 1:
        return None
    root = _mod_sqrt(value)
    if root < 0:
        return None
    return _power_series(terms, _INV2, deg, leading >> 1, root)
