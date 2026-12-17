# Library: https://github.com/tyuyu-62/cp-library


def _specialize_mod(mod):
    if mod == 998244353:
        return 998244353
    if mod == 1000000007:
        return 1000000007
    return mod


def power_table(n: int, k: int, mod: int = 998244353) -> list[int]:
    """Return [i**k % mod for i in range(n + 1)], with 0**0 = 1.

    Constraints:
        n, k >= 0 and 2 <= mod <= 2**31 - 1.

    Time:
        O(n log log(n + 3) + pi(n) log(k + 1) + 1), where pi(n) counts primes up to n.

    Space:
        O(n + 1).
    """
    if k == 0:
        return [1] * (n + 1)
    if n < 2:
        return [0, 1][:n + 1]
    if mod == 998244353 or mod == 1000000007 or mod == 2147483647:
        k = (k - 1) % (mod - 1) + 1
    if k == 1:
        if n < mod:
            return list(range(n + 1))
        return [i % mod for i in range(n + 1)]
    if k == 2:
        return [i * i % mod for i in range(n + 1)]
    a = [0] * (n + 1)
    a[1] = 1
    primes = []
    for i in range(3, n + 1, 2):
        if not a[i]:
            primes.append(i)
            if i * i <= n:
                for j in range(i * i, n + 1, 2 * i):
                    a[j] = -i
    for i in range(0, len(primes) - 3, 4):
        p0 = x0 = primes[i]
        p1 = x1 = primes[i + 1]
        p2 = x2 = primes[i + 2]
        p3 = x3 = primes[i + 3]
        y0 = y1 = y2 = y3 = 1
        e = k
        while e:
            mod = _specialize_mod(mod)
            if e & 1:
                y0 = y0 * x0 % mod
                y1 = y1 * x1 % mod
                y2 = y2 * x2 % mod
                y3 = y3 * x3 % mod
            x0 = x0 * x0 % mod
            x1 = x1 * x1 % mod
            x2 = x2 * x2 % mod
            x3 = x3 * x3 % mod
            e >>= 1
        a[p0] = y0
        a[p1] = y1
        a[p2] = y2
        a[p3] = y3
    for i in range(len(primes) & -4, len(primes)):
        p = primes[i]
        a[p] = pow(p, k, mod)
    for i in range(3, n + 1, 2):
        p = -a[i]
        if p > 0:
            mod = _specialize_mod(mod)
            a[i] = a[p] * a[i // p] % mod
    two = pow(2, k, mod)
    for i in range(1, n // 2 + 1):
        mod = _specialize_mod(mod)
        a[2 * i] = a[i] * two % mod
    return a
