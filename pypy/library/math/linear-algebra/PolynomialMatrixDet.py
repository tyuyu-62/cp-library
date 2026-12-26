# Library: https://github.com/tyuyu-62/cp-library
"""Determinant of a polynomial matrix over a prime field."""


def _det_subtract(r, p, c, mod):
    if mod == 998244353:
        for k in range(len(p)):
            r[k] = (r[k] - c * p[k]) % 998244353
    elif mod == 1000000007:
        for k in range(len(p)):
            r[k] = (r[k] - c * p[k]) % 1000000007
    else:
        for k in range(len(p)):
            r[k] = (r[k] - c * p[k]) % mod


def _monic_rows(a, mod):
    n = len(a[0])
    size = (len(a) - 1) * n
    rows = [None] * n
    scale = 1
    shifts = 0
    mask = 7 if mod <= 1 << 30 else 1
    for i in range(n):
        r = [v % mod for layer in a for v in layer[i]]
        while True:
            count = 0
            for j in range(n):
                c = r[size + j] % mod
                if not c:
                    continue
                p = rows[j]
                if p is None:
                    if sum(t is not None for t in rows[j + 1:]) & 1:
                        scale = -scale
                    scale = scale * c % mod
                    inv = pow(c, -1, mod)
                    rows[j] = [x % mod * inv % mod for x in r]
                    break
                count += 1
                if count & mask:
                    for k in range(len(r)):
                        r[k] -= c * p[k]
                else:
                    _det_subtract(r, p, c, mod)
            else:
                shifts += 1
                r = [x % mod for x in r[:size]]
                if shifts > size or not any(r):
                    return None
                r = [0] * n + r
                continue
            break
    for j in range(n - 1, -1, -1):
        r = rows[j]
        count = 0
        for i in range(j + 1, n):
            c = r[size + i]
            if c:
                p = rows[i]
                count += 1
                if count & mask:
                    for k in range(size):
                        r[k] -= c * p[k]
                else:
                    _det_subtract(r, p, c, mod)
        rows[j] = [r[k] % mod for k in range(size)]
    return rows, scale, shifts


def _concentrate(rows, d, mod):
    n = len(rows)
    size = n * d
    cols = [list(range(i, size, n)) for i in range(n)]
    result = [1]
    mask = 7 if mod <= 1 << 30 else 1
    while rows:
        u = rows[0]
        h = size + 1
        for i in range(1, len(rows)):
            col = cols[i]
            for t in range(1, min(h, len(col) + 1)):
                if u[col[-t]]:
                    h = t
                    pivot = i
                    break
            if h == 1:
                break
        if h > size:
            poly = [u[k] for k in cols.pop(0)] + [1]
            rows.pop(0)
            if len(result) == 1:
                result = poly
            else:
                out = [0] * (len(result) + len(poly) - 1)
                for i, c in enumerate(poly):
                    for k in range(len(result)):
                        out[i + k] = (out[i + k] + c * result[k]) % mod
                result = out
            continue

        donor = cols[pivot]
        inv = pow(u[donor[-h]], -1, mod)
        w = [0] * size
        for col in cols:
            for k in range(h, len(col)):
                w[col[k]] = u[col[k - h]]
        if h == 1:
            slot = donor[-1]
            p = [x * inv % mod for x in u]
            p[slot] = inv
            for i in range(1, len(rows)):
                r = rows[i]
                b = u[cols[i][-1]]
                if i == pivot:
                    _det_subtract(w, r, b, mod)
                    continue
                c = r[slot]
                r[slot] = 0
                w[slot] -= b * c
                if i & mask:
                    if mod == 998244353:
                        for k in range(size):
                            w[k] -= b * r[k]
                            r[k] = (r[k] - c * p[k]) % 998244353
                    elif mod == 1000000007:
                        for k in range(size):
                            w[k] -= b * r[k]
                            r[k] = (r[k] - c * p[k]) % 1000000007
                    else:
                        for k in range(size):
                            w[k] -= b * r[k]
                            r[k] = (r[k] - c * p[k]) % mod
                else:
                    if mod == 998244353:
                        for k in range(size):
                            w[k] = (w[k] - b * r[k]) % 998244353
                            r[k] = (r[k] - c * p[k]) % 998244353
                    elif mod == 1000000007:
                        for k in range(size):
                            w[k] = (w[k] - b * r[k]) % 1000000007
                            r[k] = (r[k] - c * p[k]) % 1000000007
                    else:
                        for k in range(size):
                            w[k] = (w[k] - b * r[k]) % mod
                            r[k] = (r[k] - c * p[k]) % mod
            c = w[slot] % mod
            w[slot] = u[cols[0][-1]]
            for k in range(size):
                w[k] = (w[k] % mod - c * p[k]) % mod
            rows[0] = w
            donor.pop()
            cols[0].append(slot)
            if donor:
                rows[pivot] = p
            else:
                del rows[pivot], cols[pivot]
            continue
        slots = donor[-h:]
        for i in range(1, len(rows)):
            col = cols[i]
            if len(col) < h:
                continue
            c = u[col[-h]]
            if c:
                r = rows[i]
                _det_subtract(w, r, c, mod)
        rows[0] = w
        rows[pivot] = [x * inv % mod for x in u]
        rows[pivot][slots[0]] = inv
        del donor[-h:]
        cols[0].extend(slots)
        factors = [[r[k] for k in slots] for r in rows]
        for i, r in enumerate(rows):
            if i != pivot:
                for k in slots:
                    r[k] = 0
        for t in range(h - 1, -1, -1):
            p = rows[pivot]
            if t:
                shifted = [0] * size
                for col in cols:
                    for k in range(t, len(col)):
                        shifted[col[k]] = p[col[k - t]]
                p = shifted
            for i, r in enumerate(rows):
                if i == pivot:
                    continue
                c = factors[i][t]
                if c:
                    for j in range(1, min(t, len(donor)) + 1):
                        factors[i][t - j] = (
                            factors[i][t - j] - c * rows[pivot][donor[-j]]
                        ) % mod
                    _det_subtract(r, p, c, mod)
        for k in range(min(h, len(cols[0]) - h)):
            idx = slots[h - k - 1]
            w[idx] = (w[idx] + u[cols[0][-h - k - 1]]) % mod
        if not donor:
            del rows[pivot], cols[pivot]
    return result


def _det998_at_point(r):
    n = len(r)
    det = 1
    for j in range(n - 2):
        if not r[j][j]:
            for i in range(j + 1, n):
                if r[i][j]:
                    r[i], r[j] = r[j], r[i]
                    det = -det
                    break
            else:
                return 0
        p = r[j]
        det = det * p[j] % 998244353
        inv = pow(p[j], -1, 998244353)
        for i in range(j + 1, n):
            row = r[i]
            c = row[j] * inv % 998244353
            for k in range(j + 1, n):
                row[k] = (row[k] - c * p[k]) % 998244353
    u, v = r[-2], r[-1]
    return det * ((u[-2] * v[-1] - u[-1] * v[-2]) % 998244353) % 998244353


def _det_ntt998(a, size):
    n = len(a[0])
    degree = n * (len(a) - 1)
    roots = [1]
    while len(roots) < size // 2:
        z = pow(3, 249561088 // len(roots), 998244353)
        roots.extend([v * z % 998244353 for v in roots])
    table = []
    for i in range(n):
        for j in range(n):
            f = [layer[i][j] % 998244353 for layer in a] + [0] * (size - len(a))
            half = size >> 1
            while half:
                for block, start in enumerate(range(0, size, 2 * half)):
                    z = roots[block]
                    for k in range(start, start + half):
                        u = f[k]
                        v = f[k + half] * z % 998244353
                        f[k] = (u + v) % 998244353
                        f[k + half] = (u - v) % 998244353
                half >>= 1
            table.append(f)
    out = []
    for values in zip(*table):
        mat = [list(values[k:k + n]) for k in range(0, n * n, n)]
        out.append(_det998_at_point(mat))
    half = 1
    while half < size:
        for block, start in enumerate(range(0, size, 2 * half)):
            z = roots[block]
            for k in range(start, start + half):
                u = out[k]
                v = out[k + half]
                out[k] = (u + v) % 998244353
                out[k + half] = (u - v) * z % 998244353
        half <<= 1
    inv = 998244353 - 998244352 // size
    out = [out[-k] * inv % 998244353 for k in range(min(size, degree + 1))]
    if degree == size:
        top = _det998_at_point([[x % 998244353 for x in row] for row in a[-1]])
        out[0] = (out[0] - top) % 998244353
        out.append(top)
    return out


def polynomial_matrix_det(
    a: list[list[list[int]]], mod: int = 998244353
) -> list[int]:
    """Return det(sum_i a[i] x^i) modulo mod, in ascending degree order.

    The result has length n*d+1, including trailing zeros.

    Constraints:
        mod is prime. a contains d+1 square integer matrices of order n, d >= 0.

    Time:
        O((d+1)^2 n^3) field operations.

    Space:
        O((d+1) n^2).
    """
    n = len(a[0])
    d = len(a) - 1
    if not n:
        return [1]
    if n == 1:
        return [layer[0][0] % mod for layer in a]
    if mod == 998244353 and d >= 48 and n <= 32:
        size = 1 << (n * d - 1).bit_length()
        if size <= 1 << 23 and size * n * n <= 1 << 24 and d * d * n >= (44 + n // 2) * size:
            return _det_ntt998(a, size)
    data = _monic_rows(a, mod)
    if data is None:
        return [0] * (n * d + 1)
    rows, scale, shifts = data
    if not d:
        return [scale]
    poly = _concentrate(rows, d, mod)
    return [x * scale % mod for x in poly[shifts:]] + [0] * shifts
