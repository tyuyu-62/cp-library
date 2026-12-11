# Library: https://github.com/tyuyu-62/cp-library
"""Combinations modulo a prime."""

from math import isqrt


class Combination:
    """Precomputed factorials modulo a prime.

    Constraints:
        Every requested n is smaller than mod.

    Time:
        O(N) construction and amortized extension.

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

    def make_table(self, n: int) -> None:
        """Extend the table through n.

        Time:
            Amortized O(N).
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
        for i in range(now, n + 1):
            fac[i] = fac[i - 1] * i % mod
        ifac[n] = pow(fac[n], -1, mod)
        for i in range(n, now, -1):
            ifac[i - 1] = ifac[i] * i % mod
        self._fac = fac
        self._ifac = ifac

    def C(self, n: int, k: int) -> int:
        """Return n choose k.

        Time:
            Amortized O(1).
        """
        if n < k or k < 0 or n < 0:
            return 0
        self.make_table(n)
        return (
            self._fac[n]
            * self._ifac[k]
            % self._mod
            * self._ifac[n - k]
            % self._mod
        )

    def prefix_sums(self, c: int, upper: list[int]) -> list[int]:
        """Return the sum of binom(c + i, j) modulo mod at each index i.

        The sum includes exactly the terms with 0 <= j <= upper[i].

        Constraints:
            0 <= c and c + len(upper) - 1 < mod for nonempty upper.

        Time:
            O(K + N * sqrt(K) + K log K) worst case, excluding table growth,
            where K = len(upper) and N = c + K - 1. If no sorting is needed,
            O(K + D + log(c + 1)), where D includes initialization steps.

        Space:
            O(K), including the output and excluding the factorial table.
        """
        values = [0] * len(upper)
        first = -1
        last = -1
        low = self._mod
        high = 0
        previous_bound = 0
        row_cost = 0
        queries = 0
        reflected = False
        for i, bound in enumerate(upper):
            if bound < 0:
                continue
            n = c + i
            if bound >= n:
                values[i] = -1
                reflected = True
                continue
            opposite = n - bound - 1
            if opposite < bound:
                bound = opposite
                values[i] = 2 * (bound + 1) + 1
                reflected = True
            else:
                values[i] = 2 * (bound + 1)
            if first == -1:
                first = i
                row_cost = bound
            else:
                rows = i - last
                columns = bound - previous_bound
                row_cost += max(rows, columns, rows - columns) + 2 * rows
            last = i
            previous_bound = bound
            low = min(low, bound)
            high = max(high, bound)
            queries += 1

        if queries:
            order = range(first, last + 1)
            span = last - first
            block_size = max(1, isqrt(span * (high - low) // queries))
            block_size = min(span + 1, block_size)
            sort_cost = 88 * queries
            if (
                high > low
                and row_cost - low - 3 * span > sort_cost + block_size * queries
            ):
                stride = 2 * (high + 1) + 1

                def mo_key(index):
                    block = (index - first) // block_size
                    bound = values[index] >> 1
                    return block * stride + (-bound if block & 1 else bound)

                mo_order = sorted(
                    (i for i in order if values[i] > 0), key=mo_key,
                )
                indices = iter(mo_order)
                previous_index = next(indices)
                previous_bound = (values[previous_index] >> 1) - 1
                mo_cost = previous_bound
                for i in indices:
                    bound = (values[i] >> 1) - 1
                    rows = i - previous_index
                    columns = bound - previous_bound
                    mo_cost += max(abs(rows), abs(columns), abs(rows - columns)) + 2 * abs(rows)
                    previous_index = i
                    previous_bound = bound
                if mo_cost + sort_cost < row_cost:
                    order = mo_order
            self.make_table(c + last)
            self._prefix_walk(c, values, order)

        if reflected:
            mod = self._mod
            power = pow(2, c, mod)
            for i, value in enumerate(values):
                if value < 0:
                    values[i] = (power + value + 1) % mod
                power = (power << 1) % mod
        return values

    def _prefix_walk(self, c: int, values: list[int], order: range | list[int]) -> None:
        mod = self._mod
        fac = self._fac
        ifac = self._ifac
        inv2 = (mod + 1) // 2
        n = c + order[0]
        r = 0
        prefix = 1
        for i in order:
            code = values[i]
            if code <= 0:
                continue
            next_n = c + i
            next_r = (code >> 1) - 1
            while n < next_n and r < next_r:
                r += 1
                prefix = (2 * prefix + fac[n] * ifac[r] % mod * ifac[n - r]) % mod
                n += 1
            while n < next_n:
                prefix = (2 * prefix - fac[n] * ifac[r] % mod * ifac[n - r]) % mod
                n += 1
            while n > next_n and r > next_r:
                n -= 1
                term = fac[n] * ifac[r] % mod * ifac[n - r] % mod
                prefix = (prefix - term) * inv2 % mod
                r -= 1
            if r != next_r:
                low = min(r, next_r) + 1
                high = max(r, next_r) + 1
                total = 0
                for j in range(low, high):
                    total += ifac[j] * ifac[n - j] % mod
                change = fac[n] * (total % mod)
                prefix = (prefix + (change if next_r > r else -change)) % mod
                r = next_r
            while n > next_n:
                n -= 1
                term = fac[n] * ifac[r] % mod * ifac[n - r] % mod
                prefix = (prefix + term) * inv2 % mod
            values[i] = ~prefix if code & 1 else prefix

    def P(self, n: int, k: int) -> int:
        """Return the number of k-permutations of n.

        Time:
            Amortized O(1).
        """
        if n < k or k < 0 or n < 0:
            return 0
        self.make_table(n)
        return (
            self._fac[n] * self._ifac[n - k] % self._mod
        )

    def H(self, n: int, k: int) -> int:
        """Return the number of size-k multisets from n kinds.

        Time:
            Amortized O(1).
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

    def ifac(self, n: int) -> int:
        """Return the inverse of n factorial.

        Time:
            Amortized O(1).
        """
        self.make_table(n)
        return self._ifac[n]

    def inv(self, n: int) -> int:
        """Return the modular inverse of n.

        Time:
            Amortized O(1).
        """
        self.make_table(n)
        return (
            self._fac[n - 1] * self._ifac[n] % self._mod
        )

    def iC(self, n: int, k: int) -> int:
        """Return the inverse of n choose k.

        Time:
            Amortized O(1).
        """
        if n < k or k < 0 or n < 0:
            return 0
        self.make_table(n)
        fac = self._fac
        ifac = self._ifac
        mod = self._mod
        return ifac[n] * fac[k] % mod * fac[n - k] % mod

    def iP(self, n: int, k: int) -> int:
        """Return the inverse of the number of k-permutations.

        Time:
            Amortized O(1).
        """
        if n < k or k < 0 or n < 0:
            return 0
        self.make_table(n)
        return (
            self._ifac[n] * self._fac[n - k] % self._mod
        )

    def iH(self, n: int, k: int) -> int:
        """Return the inverse of H(n, k).

        Time:
            Amortized O(1).
        """
        if n < 0 or k < 0:
            return 0
        if not n:
            return int(not k)
        return self.iC(n + k - 1, k)

    def stirling_number_second(
        self,
        n: int,
        k: int,
    ) -> int:
        """Return the Stirling number of the second kind.

        Time:
            O(K log N).

        Space:
            O(1), excluding the factorial table.
        """
        if k < 0 or n < 0:
            return 0
        self.make_table(k)
        result = 0
        mod = self._mod
        i = 0
        while i <= k:
            value = self.C(k, i) * pow(i, n, mod) % mod
            if (k - i) & 1:
                result -= value
            else:
                result += value
            i += 1
        return result % mod * self._ifac[k] % mod
