# Library: https://github.com/tyuyu-62/cp-library
"""Combinations with large n and small k modulo a prime."""


class CombinationLarge:
    """Combinations for large n and relatively small k.

    Constraints:
        mod is prime, 0 <= N < mod and each C(n, k) has min(k, n-k) < mod.

    Time:
        O(N + log mod) construction and O(k + log mod) per query.

    Space:
        O(N).
    """

    def __init__(
        self,
        N: int = 10 ** 6,
        mod: int = 998244353,
    ) -> None:
        self._fac = [1]
        self._ifac = [1]
        self._mod = mod
        self.make_table(N)

    def _modulus(self) -> int:
        mod = self._mod
        if mod == 998244353:
            return 998244353
        if mod == 1000000007:
            return 1000000007
        return mod

    def make_table(self, n: int) -> None:
        """Extend the factorial and inverse factorial tables through n.

        Constraints:
            0 <= n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(n) on expansion.
        """
        fac = self._fac
        now = len(fac)
        if now > n:
            return
        mod = self._mod
        n = max(n, min(now << 1, mod - 1))
        fac = [1] * (n + 1)
        ifac = [1] * (n + 1)
        fac[:now] = self._fac
        ifac[:now] = self._ifac
        block = (n + 1 - now) >> 2
        end = now + 4 * block
        a = fac[now - 1]
        b = c = d = 1
        for i in range(now, now + block):
            m = self._modulus()
            a = a * i % m
            b = b * (i + block) % m
            c = c * (i + 2 * block) % m
            d = d * (i + 3 * block) % m
            fac[i] = a
            fac[i + block] = b
            fac[i + 2 * block] = c
            fac[i + 3 * block] = d
        ab = a * b % mod
        abc = ab * c % mod
        value = abc * d % mod
        for i in range(end, n + 1):
            value = value * i % mod
            fac[i] = value
        inv_d = pow(value, -1, mod)
        for i in range(n, end - 1, -1):
            ifac[i] = inv_d
            inv_d = inv_d * i % mod
        inv_c = inv_d * d % mod
        inv_b = inv_c * c % mod
        inv_a = inv_b * b % mod
        for i in range(now + block - 1, now - 1, -1):
            m = self._modulus()
            ifac[i] = inv_a
            ifac[i + block] = inv_b
            ifac[i + 2 * block] = inv_c
            ifac[i + 3 * block] = inv_d
            inv_a = inv_a * i % m
            inv_b = inv_b * (i + block) % m
            inv_c = inv_c * (i + 2 * block) % m
            inv_d = inv_d * (i + 3 * block) % m
            fac[i + block] = fac[i + block] * a % m
            fac[i + 2 * block] = fac[i + 2 * block] * ab % m
            fac[i + 3 * block] = fac[i + 3 * block] * abc % m
        self._fac = fac
        self._ifac = ifac

    def _falling(self, n, k):
        if n < len(self._fac):
            return self._fac[n] * self._ifac[n - k] % self._modulus()
        a = b = c = d = 1
        end = n - k
        while n >= end + 4:
            mod = self._modulus()
            a = a * n % mod
            b = b * (n - 1) % mod
            c = c * (n - 2) % mod
            d = d * (n - 3) % mod
            n -= 4
        mod = self._modulus()
        value = a * b % mod * (c * d % mod) % mod
        while n > end:
            value = value * n % mod
            n -= 1
        return value

    def C(self, n: int, k: int) -> int:
        """Return n choose k modulo mod, or zero if k is outside [0, n].

        Constraints:
            t = min(k, n-k) < mod.

        Time:
            O(t + 1), plus O(log mod) on table expansion.

        Space:
            O(t + 1) on expansion, otherwise O(1).
        """
        if n < k or k < 0:
            return 0
        if n - k < k:
            k = n - k
        if n >= self._mod:
            n %= self._mod
            if n < k:
                return 0
            if n - k < k:
                k = n - k
        self.make_table(k)
        return self._falling(n, k) * self._ifac[k] % self._modulus()

    def P(self, n: int, k: int) -> int:
        """Return the number of k-permutations of n modulo mod, or zero if k is outside [0, n].

        Constraints:
            n and k are integers.

        Time:
            O(k + 1).

        Space:
            O(1).
        """
        if n < k or k < 0:
            return 0
        if n >= self._mod:
            n %= self._mod
            if n < k:
                return 0
        return self._falling(n, k)

    def H(self, n: int, k: int) -> int:
        """Return the number of size-k multisets from n kinds.

        Time:
            O(min(K, N-1)).
        """
        if n < 0 or k < 0:
            return 0
        if not n:
            return int(not k)
        return self.C(n + k - 1, k)

    def fac(self, n: int) -> int:
        """Return n factorial.

        Time:
            Amortized O(1).
        """
        self.make_table(n)
        return self._fac[n]


Combination_large = CombinationLarge
