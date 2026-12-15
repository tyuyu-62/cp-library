# Library: https://github.com/tyuyu-62/cp-library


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
    a = [0] * (n + 1)
    a[1] = 1
    two = pow(2, k, mod)
    a[2] = two
    for i in range(3, n + 1, 2):
        p = a[i]
        if p:
            a[i] = a[p] * a[i // p] % mod
        else:
            base = i
            power = 1
            e = k
            while e:
                if e & 1:
                    power = power * base % mod
                base = base * base % mod
                e >>= 1
            a[i] = power
            if i * i <= n:
                for j in range(i * i, n + 1, 2 * i):
                    a[j] = i
    for i in range(2, n // 2 + 1):
        a[2 * i] = a[i] * two % mod
    return a
