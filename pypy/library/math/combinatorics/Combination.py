# Library: https://github.com/tyuyu-62/cp-library
"""Combinations modulo a prime."""

from math import isqrt


class Combination:
    """Precomputed factorials modulo a prime.

    Constraints:
        mod is prime and all factorial indices are smaller than mod.

    Time:
        O(N + log mod) construction. For fixed mod, growing through index n
        costs O(n) in total up to 2 * 10 ** 7, then O(n) per expansion.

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

        Above 2 * 10 ** 7, each expansion ends exactly at the requested index.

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
        n = max(n, min(now << 1, 2 * 10 ** 7, mod - 1))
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

    def C(self, n: int, k: int) -> int:
        """Return n choose k, or zero if k is outside [0, n].

        Constraints:
            n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        if n < k or k < 0:
            return 0
        self.make_table(n)
        mod = self._modulus()
        ifac = self._ifac
        return self._fac[n] * ifac[k] % mod * ifac[n - k] % mod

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
                row_cost += max(rows, columns, rows - columns)
            last = i
            previous_bound = bound
            low = min(low, bound)
            high = max(high, bound)
            queries += 1

        if queries:
            order = range(first, last + 1)
            span = last - first
            block_size = max(1, isqrt(3 * span * (high - low) // queries))
            block_size = min(span + 1, block_size)
            sort_cost = 88 * queries
            if (
                high > low
                and row_cost - low - span > sort_cost + block_size * queries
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
                    mo_cost += max(abs(rows), abs(columns), abs(rows - columns))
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
        if not isinstance(order, range):
            self._prefix_mo(c, values, order)
            return
        mod = self._mod
        fac = self._fac
        ifac = self._ifac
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
            if r != next_r:
                total = 0
                for j in range(min(r, next_r) + 1, max(r, next_r) + 1):
                    total += ifac[j] * ifac[n - j] % self._modulus()
                change = fac[n] * (total % mod)
                prefix = (prefix + (change if next_r > r else -change)) % mod
                r = next_r
            values[i] = ~prefix if code & 1 else prefix

    def _prefix_mo(self, c, values, order):
        mod = self._mod
        fac = self._fac
        ifac = self._ifac
        scaled = [0] * min(len(values), len(fac) - c)
        inv2 = (mod + 1) // 2
        power = 1
        for i in range(len(scaled)):
            power = power * inv2 % mod
            scaled[i] = fac[c + i] * power % mod

        row = order[0]
        r = 0
        prefix = pow(inv2, row, mod)
        for i in order:
            code = values[i]
            target = (code >> 1) - 1
            if (row < i and r < target) or (row > i and r > target):
                diagonal = row - r
                end = min(i, diagonal + target) if i > row else max(i, diagonal + target)
                offset = c + diagonal - 1
                total = 0
                for j in range(min(row, end), max(row, end)):
                    total += scaled[j] * ifac[j - diagonal + 1] % self._modulus()
                change = ifac[offset] * (total % mod)
                prefix += change if end > row else -change
                r += end - row
                row = end
            if row != i:
                total = 0
                for j in range(min(row, i), max(row, i)):
                    total += scaled[j] * ifac[c + j - r] % self._modulus()
                change = ifac[r] * (total % mod)
                prefix += change if i < row else -change
                row = i
            if r != target:
                total = 0
                for j in range(min(r, target) + 1, max(r, target) + 1):
                    total += ifac[j] * ifac[c + i - j] % self._modulus()
                change = 2 * scaled[i] * (total % mod)
                prefix += change if target > r else -change
                r = target
            prefix %= mod
            values[i] = ~prefix if code & 1 else prefix
        power = 1
        for i, value in enumerate(values):
            if value > 0:
                values[i] = value * power % mod
            elif value < -1:
                values[i] = ~(~value * power % mod)
            power = power * 2 % mod

    def P(self, n: int, k: int) -> int:
        """Return the number of k-permutations of n, or zero if k is outside [0, n].

        Constraints:
            n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        if n < k or k < 0:
            return 0
        self.make_table(n)
        return self._fac[n] * self._ifac[n - k] % self._modulus()

    def H(self, n: int, k: int) -> int:
        """Return the number of size-k multisets from n kinds.

        Constraints:
            n + k - 1 < mod when n > 0 and k >= 0.

        Time:
            O(1) if cached, otherwise O(n + k + log mod).

        Space:
            O(1) if cached, otherwise O(n + k).
        """
        if n < 0 or k < 0:
            return 0
        if not n:
            return int(not k)
        return self.C(n + k - 1, k)

    def ballot(self, a: int, b: int, d: int = 1) -> int:
        """Count sequences of a steps +1 and b steps -d with nonnegative prefix sums.

        Constraints:
            d >= 1 and a + b < mod. Negative step counts give zero.

        Time:
            O(1) if cached, otherwise O(a + b + log mod).

        Space:
            O(1) if cached, otherwise O(a + b).
        """
        if b < 0 or a < d * b:
            return 0
        n = a + b
        return (self.C(n, b) - d * self.C(n, b - 1)) % self._modulus()

    def catalan(self, n: int, m: int = 1) -> int:
        """Return the coefficient of x^n in the m-th power of the Catalan generating function.
        For m = 0, the result is one if n = 0 and zero otherwise.

        Constraints:
            2*n + m - 1 < mod for n, m > 0. Negative arguments give zero.

        Time:
            O(1) if cached, otherwise O(n + m + log mod).

        Space:
            O(1) if cached, otherwise O(n + m).
        """
        if n < 0 or m < 0:
            return 0
        if not n or not m:
            return int(not n)
        return self.ballot(n + m - 1, n)

    def narayana(self, n: int, k: int) -> int:
        """Count balanced strings of n parenthesis pairs containing exactly k occurrences of '()'.

        Constraints:
            n < mod. The empty string contributes one at (0, 0).

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        if k < 1 or k > n:
            return int(n == k == 0)
        mod = self._modulus()
        return self.C(n, k) * self.C(n, k - 1) % mod * self.inv(n) % mod

    def multinomial(self, counts: list[int]) -> int:
        """Count distinct arrangements with the given multiplicities, including one for empty counts.

        Constraints:
            sum(counts) < mod. A negative multiplicity gives zero.

        Time:
            O(k + 1) if cached for k counts, otherwise O(k + sum(counts) + log mod).

        Space:
            O(1) if cached, otherwise O(sum(counts)).
        """
        n = 0
        for count in counts:
            if count < 0:
                return 0
            n += count
        self.make_table(n)
        ifac = self._ifac
        result = self._fac[n]
        for count in counts:
            result = result * ifac[count] % self._modulus()
        return result

    def fac(self, n: int) -> int:
        """Return n factorial.

        Constraints:
            0 <= n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        self.make_table(n)
        return self._fac[n]

    def ifac(self, n: int) -> int:
        """Return the inverse of n factorial.

        Constraints:
            0 <= n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        self.make_table(n)
        return self._ifac[n]

    def inv(self, n: int) -> int:
        """Return the modular inverse of n.

        Constraints:
            1 <= n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        self.make_table(n)
        return self._fac[n - 1] * self._ifac[n] % self._modulus()

    def iC(self, n: int, k: int) -> int:
        """Return the modular inverse of n choose k, or zero if k is outside [0, n].

        Constraints:
            n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        if n < k or k < 0:
            return 0
        self.make_table(n)
        fac = self._fac
        ifac = self._ifac
        mod = self._modulus()
        return ifac[n] * fac[k] % mod * fac[n - k] % mod

    def iP(self, n: int, k: int) -> int:
        """Return the modular inverse of the number of k-permutations of n, or zero if k is outside [0, n].

        Constraints:
            n < mod.

        Time:
            O(1) if cached, otherwise O(n + log mod).

        Space:
            O(1) if cached, otherwise O(n).
        """
        if n < k or k < 0:
            return 0
        self.make_table(n)
        return self._ifac[n] * self._fac[n - k] % self._modulus()

    def iH(self, n: int, k: int) -> int:
        """Return the inverse of H(n, k).

        Constraints:
            n + k - 1 < mod when n > 0 and k >= 0.

        Time:
            O(1) if cached, otherwise O(n + k + log mod).

        Space:
            O(1) if cached, otherwise O(n + k).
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
