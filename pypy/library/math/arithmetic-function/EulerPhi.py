# Library: https://github.com/tyuyu-62/cp-library
"""Euler's totient function."""


def euler_phi(n: int) -> int:
    """Return the number of integers in [1, n] coprime to n.

    Constraints:
        n >= 1.

    Time:
        O(sqrt(n)).

    Space:
        O(1).
    """
    result = n
    if n & 1 == 0:
        result -= result >> 1
        while n & 1 == 0:
            n >>= 1
    if n % 3 == 0:
        result -= result // 3
        n //= 3
        while n % 3 == 0:
            n //= 3
    if n % 5 == 0:
        result -= result // 5
        n //= 5
        while n % 5 == 0:
            n //= 5
    divisor = 7
    steps = (4, 2, 4, 2, 4, 6, 2, 6)
    i = 0
    while divisor * divisor <= n:
        if n % divisor == 0:
            result -= result // divisor
            n //= divisor
            while n % divisor == 0:
                n //= divisor
        divisor += steps[i]
        i = (i + 1) & 7
    if n > 1:
        result -= result // n
    return result


def euler_phi_table(n: int) -> list[int]:
    """Return [phi(0), phi(1), ..., phi(n)].

    Constraints:
        n >= 0.

    Time:
        O(N).

    Space:
        O(N).
    """
    phi = [0] * (n + 1)
    if n == 0:
        return phi
    phi[1] = 1
    primes = []
    for i in range(3, n // 3 + 1, 2):
        value = phi[i]
        if not value:
            primes.append(i)
            value = phi[i] = i - 1
        for p in primes:
            j = i * p
            if j > n:
                break
            if i % p == 0:
                phi[j] = value * p
                break
            phi[j] = value * (p - 1)
    for i in range((n // 3 + 1) | 1, n + 1, 2):
        if not phi[i]:
            phi[i] = i - 1
    for i in range(2, n - 1, 4):
        phi[i] = phi[i >> 1]
        phi[i + 2] = phi[(i + 2) >> 1] << 1
    if n & 2:
        phi[n & -2] = phi[n >> 1]
    return phi
