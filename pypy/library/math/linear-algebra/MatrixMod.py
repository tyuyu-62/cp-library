# Library: https://github.com/tyuyu-62/cp-library
"""Matrices over a prime field."""

from math import isqrt


def _power_remainder(polynomial, exponent, mod):
    n = len(polynomial) - 1
    x = [1]
    mask = 7 if mod <= 1 << 30 else 1
    for bit in bin(exponent)[2:]:
        offset = int(bit)
        length = len(x)
        y = [0] * ((length << 1) - 1 + offset)
        for i, v in enumerate(x):
            if not v:
                continue
            start = i + offset
            y[start + i] += v * v
            twice = v * 2 % mod
            if i & mask:
                for j in range(i):
                    y[start + j] += twice * x[j]
            else:
                for j in range(i):
                    y[start + j] = (y[start + j] + twice * x[j]) % mod
        for i in range(len(y) - n - 1, -1, -1):
            v = y[i + n] % mod
            if not v:
                continue
            if i & mask:
                for j in range(n):
                    y[i + j] -= v * polynomial[j]
            else:
                for j in range(n):
                    y[i + j] = (y[i + j] - v * polynomial[j]) % mod
        x = [v % mod for v in y[:n]]
    return x


def _specialize_mod(mod):
    if mod == 998244353:
        return 998244353
    if mod == 1000000007:
        return 1000000007
    return mod


def _eliminate(a, height, width, mod, determinant):
    if not width:
        return 1 if determinant else 0
    rows = list(range(0, height * width, width))
    pending = [0] * height
    rank = 0
    det = 1
    mask = 7 if mod <= 1 << 30 else 1
    for column in range(width):
        pivot = rank
        while pivot < height and not a[rows[pivot] + column] % mod:
            pivot += 1
        if pivot == height:
            if determinant:
                return 0
            continue
        row = rows[pivot]
        dirty = pending[pivot]
        if pivot != rank:
            rows[pivot], rows[rank] = rows[rank], row
            pending[pivot] = pending[rank]
            det = -det
        value = a[row + column] % mod
        if determinant:
            det = det * value % mod
        if rank + 1 == height or column + 1 == width:
            rank += 1
            break
        first = rank + 1
        while first < height and not a[rows[first] + column]:
            first += 1
        if first == height:
            rank += 1
            continue
        inverse = pow(value, -1, mod)
        if dirty:
            for j in range(column + 1, width):
                a[row + j] %= mod
        for i in range(first, height):
            target = rows[i]
            factor = a[target + column] % mod * inverse % mod
            if not factor:
                continue
            pending[i] = (pending[i] + 1) & mask
            if not pending[i]:
                for j in range(column + 1, width):
                    mod = _specialize_mod(mod)
                    a[target + j] = (a[target + j] - factor * a[row + j]) % mod
            else:
                for j in range(column + 1, width):
                    a[target + j] -= factor * a[row + j]
        rank += 1
    return det if determinant else rank


def _inverse(a, n, mod):
    swaps = []
    pending = [0] * n
    mask = 7 if mod <= 1 << 30 else 1
    for column in range(n):
        pivot = column
        while pivot < n and not a[pivot * n + column] % mod:
            pivot += 1
        if pivot == n:
            return None
        row = column * n
        if pivot != column:
            start = pivot * n
            for j in range(n):
                a[row + j], a[start + j] = a[start + j], a[row + j]
            pending[pivot] = pending[column]
            swaps.append((column, pivot))
        pending[column] = 0
        inverse = pow(a[row + column], -1, mod)
        a[row + column] = 1
        for j in range(n):
            a[row + j] = a[row + j] % mod * inverse % mod
        for i in range(n):
            if i == column:
                continue
            target = i * n
            factor = a[target + column] % mod
            a[target + column] = 0
            if not factor:
                continue
            pending[i] = (pending[i] + 1) & mask
            if not pending[i]:
                for j in range(n):
                    mod = _specialize_mod(mod)
                    a[target + j] = (a[target + j] - factor * a[row + j]) % mod
            else:
                for j in range(n):
                    a[target + j] -= factor * a[row + j]
    for i in range(n * n):
        a[i] %= mod
    for x, y in reversed(swaps):
        for row in range(0, n * n, n):
            a[row + x], a[row + y] = a[row + y], a[row + x]
    return a


def _adjugate_data(
    source: list[int],
    n: int,
    mod: int,
) -> list[int]:
    width = n << 1
    a = [0] * (n * width)
    for i in range(n):
        source_row = i * n
        row = i * width
        a[row:row + n] = source[source_row:source_row + n]
        a[row + n + i] = 1
    determinant = 1
    rank = 0
    pivot_columns = []
    for column in range(n):
        pivot = rank
        while pivot < n and not a[pivot * width + column]:
            pivot += 1
        if pivot == n:
            continue
        if pivot != rank:
            left = rank * width
            right = pivot * width
            for j in range(width):
                a[left + j], a[right + j] = (
                    a[right + j], a[left + j]
                )
            determinant = -determinant
        row = rank * width
        value = a[row + column]
        determinant = determinant * value % mod
        inverse = pow(value, -1, mod)
        for j in range(column, width):
            a[row + j] = a[row + j] * inverse % mod
        for i in range(n):
            if i == rank:
                continue
            target = i * width
            factor = a[target + column]
            if not factor:
                continue
            a[target + column] = 0
            for j in range(column + 1, width):
                a[target + j] = (
                    a[target + j] - factor * a[row + j]
                ) % mod
        pivot_columns.append(column)
        rank += 1
    if rank == n:
        result = [0] * (n * n)
        for i in range(n):
            source_row = i * width + n
            target = i * n
            for j in range(n):
                result[target + j] = (
                    a[source_row + j] * determinant % mod
                )
        return result
    if rank + 1 < n:
        return [0] * (n * n)

    free = 0
    for column in pivot_columns:
        if column != free:
            break
        free += 1
    right = [0] * n
    right[free] = 1
    for i, column in enumerate(pivot_columns):
        right[column] = -a[i * width + free] % mod
    if (free + n - 1) & 1:
        determinant = -determinant % mod
    left_row = rank * width + n
    result = [0] * (n * n)
    for i in range(n):
        value = right[i] * determinant % mod
        row = i * n
        for j in range(n):
            result[row + j] = value * a[left_row + j] % mod
    return result


def _row_reduce_data(
    source: list[int],
    height: int,
    width: int,
    columns: int,
    mod: int,
    reduced: bool,
) -> tuple:
    a = source.copy()
    rank = 0
    pivot_columns = []
    for column in range(columns):
        pivot = rank
        while pivot < height and not a[pivot * width + column]:
            pivot += 1
        if pivot == height:
            continue
        if pivot != rank:
            left = rank * width
            right = pivot * width
            for j in range(width):
                a[left + j], a[right + j] = (
                    a[right + j], a[left + j]
                )
        row = rank * width
        inverse = pow(a[row + column], -1, mod)
        if reduced:
            for j in range(column, width):
                a[row + j] = a[row + j] * inverse % mod
            for i in range(height):
                if i == rank:
                    continue
                target = i * width
                factor = a[target + column]
                if not factor:
                    continue
                a[target + column] = 0
                for j in range(column + 1, width):
                    a[target + j] = (
                        a[target + j] - factor * a[row + j]
                    ) % mod
        else:
            for i in range(rank + 1, height):
                target = i * width
                factor = a[target + column] * inverse % mod
                if not factor:
                    continue
                a[target + column] = 0
                for j in range(column + 1, width):
                    a[target + j] = (
                        a[target + j] - factor * a[row + j]
                    ) % mod
        pivot_columns.append(column)
        rank += 1
        if rank == height:
            break
    return a, rank, pivot_columns


class MatrixMod:
    """Dense matrix over a prime field.

    Entries are stored in one row-major list. Public operations do not
    modify their operands.

    Constraints:
        mod is prime.
    """

    __slots__ = ("h", "w", "data", "mod")

    def __init__(
        self,
        matrix: list[list[int]],
        mod: int,
    ) -> None:
        self.h = len(matrix)
        self.w = len(matrix[0]) if matrix else 0
        self.mod = mod
        data = [0] * (self.h * self.w)
        for i in range(self.h):
            row = matrix[i]
            offset = i * self.w
            for j in range(self.w):
                data[offset + j] = row[j] % mod
        self.data = data

    @classmethod
    def _from_data(
        cls,
        height: int,
        width: int,
        data: list[int],
        mod: int,
    ):
        result = cls.__new__(cls)
        result.h = height
        result.w = width
        result.data = data
        result.mod = mod
        return result

    @classmethod
    def zero(
        cls,
        height: int,
        width: int,
        mod: int,
    ):
        """Return a height by width zero matrix.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        return cls._from_data(
            height, width, [0] * (height * width), mod
        )

    @classmethod
    def identity(cls, n: int, mod: int):
        """Return the n by n identity matrix.

        Time:
            O(N^2).

        Space:
            O(N^2).
        """
        data = [0] * (n * n)
        for i in range(n):
            data[i * n + i] = 1
        return cls._from_data(n, n, data, mod)

    def copy(self):
        """Return a copy.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        return self._from_data(
            self.h, self.w, self.data.copy(), self.mod
        )

    def __len__(self) -> int:
        return self.h

    def __iter__(self):
        width = self.w
        data = self.data
        for i in range(self.h):
            yield data[i * width:(i + 1) * width]

    def __getitem__(self, index):
        """Return an element for (row, column), or a copied row.

        Time:
            O(1) for an element and O(W) for a row.
        """
        if isinstance(index, tuple):
            i, j = index
            if i < 0:
                i += self.h
            if j < 0:
                j += self.w
            if not 0 <= i < self.h or not 0 <= j < self.w:
                raise IndexError
            return self.data[i * self.w + j]
        if index < 0:
            index += self.h
        if not 0 <= index < self.h:
            raise IndexError
        width = self.w
        return self.data[index * width:(index + 1) * width]

    def __setitem__(self, index, value) -> None:
        """Set an element for (row, column), or replace a row.

        Time:
            O(1) for an element and O(W) for a row.
        """
        width = self.w
        mod = self.mod
        if isinstance(index, tuple):
            i, j = index
            if i < 0:
                i += self.h
            if j < 0:
                j += width
            self.data[i * width + j] = value % mod
            return
        if index < 0:
            index += self.h
        offset = index * width
        for j in range(width):
            self.data[offset + j] = value[j] % mod

    def __eq__(self, other) -> bool:
        return (
            isinstance(other, MatrixMod)
            and self.h == other.h
            and self.w == other.w
            and self.mod == other.mod
            and self.data == other.data
        )

    def __neg__(self):
        """Return -self.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        mod = self.mod
        return self._from_data(
            self.h,
            self.w,
            [(-value) % mod for value in self.data],
            mod,
        )

    def __add__(self, other):
        """Return the elementwise sum.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        mod = self.mod
        left = self.data
        right = other.data
        result = [0] * len(left)
        for i in range(len(left)):
            value = left[i] + right[i]
            if value >= mod:
                value -= mod
            result[i] = value
        return self._from_data(
            self.h, self.w, result, mod
        )

    def __sub__(self, other):
        """Return the elementwise difference.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        mod = self.mod
        left = self.data
        right = other.data
        result = [0] * len(left)
        for i in range(len(left)):
            value = left[i] - right[i]
            if value < 0:
                value += mod
            result[i] = value
        return self._from_data(
            self.h, self.w, result, mod
        )

    def __mul__(self, other):
        """Return a matrix product or scalar product.

        Time:
            O(H W K) for a matrix and O(H W) for a scalar.

        Space:
            O(H K).
        """
        if isinstance(other, MatrixMod):
            return self.product(other)
        mod = self.mod
        other %= mod
        return self._from_data(
            self.h,
            self.w,
            [value * other % mod for value in self.data],
            mod,
        )

    def __rmul__(self, other):
        return self * other

    def __matmul__(self, other):
        return self.product(other)

    def __pow__(self, exponent: int):
        return self.pow(exponent)

    def hadamard(self, other):
        """Return the elementwise product.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        mod = self.mod
        left = self.data
        right = other.data
        return self._from_data(
            self.h,
            self.w,
            [
                left[i] * right[i] % mod
                for i in range(len(left))
            ],
            mod,
        )

    def tolist(self) -> list[list[int]]:
        """Return the matrix as a list of rows.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        width = self.w
        data = self.data
        return [
            data[i * width:(i + 1) * width]
            for i in range(self.h)
        ]

    def __str__(self) -> str:
        """Return rows separated by newlines.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        width = self.w
        data = self.data
        return "\n".join(
            " ".join(map(
                str, data[i * width:(i + 1) * width]
            ))
            for i in range(self.h)
        )

    def transpose(self):
        """Return the transpose.

        Time:
            O(H W).

        Space:
            O(H W).
        """
        height = self.h
        width = self.w
        data = self.data
        result = [0] * (height * width)
        for i in range(height):
            row = i * width
            for j in range(width):
                result[j * height + i] = data[row + j]
        return self._from_data(
            width, height, result, self.mod
        )

    def trace(self) -> int:
        """Return the trace.

        Constraints:
            The matrix is square.

        Time:
            O(N).

        Space:
            O(1).
        """
        n = self.h
        data = self.data
        result = 0
        for i in range(n):
            result += data[i * n + i]
        return result % self.mod

    def product(self, other):
        """Return the H by K product of this H by W matrix and the W by K matrix other.

        Constraints:
            self.w == other.h.
            self.mod == other.mod.

        Time:
            O(H W K).

        Space:
            O(H K).
        """
        height = self.h
        middle = self.w
        width = other.w
        mod = self.mod
        a = self.data
        b = other.data
        result = [0] * (height * width)
        for i in range(0, height - 3, 4):
            k = 0
            left0 = i * middle
            out0 = i * width
            left1 = (i + 1) * middle
            out1 = (i + 1) * width
            left2 = (i + 2) * middle
            out2 = (i + 2) * width
            left3 = (i + 3) * middle
            out3 = (i + 3) * width
            if mod <= 1 << 30:
                while k + 7 < middle:
                    a00 = a[left0 + k]
                    a10 = a[left1 + k]
                    a20 = a[left2 + k]
                    a30 = a[left3 + k]
                    b0 = k * width
                    a01 = a[left0 + k + 1]
                    a11 = a[left1 + k + 1]
                    a21 = a[left2 + k + 1]
                    a31 = a[left3 + k + 1]
                    b1 = b0 + width
                    a02 = a[left0 + k + 2]
                    a12 = a[left1 + k + 2]
                    a22 = a[left2 + k + 2]
                    a32 = a[left3 + k + 2]
                    b2 = b1 + width
                    a03 = a[left0 + k + 3]
                    a13 = a[left1 + k + 3]
                    a23 = a[left2 + k + 3]
                    a33 = a[left3 + k + 3]
                    b3 = b2 + width
                    a04 = a[left0 + k + 4]
                    a14 = a[left1 + k + 4]
                    a24 = a[left2 + k + 4]
                    a34 = a[left3 + k + 4]
                    b4 = b3 + width
                    a05 = a[left0 + k + 5]
                    a15 = a[left1 + k + 5]
                    a25 = a[left2 + k + 5]
                    a35 = a[left3 + k + 5]
                    b5 = b4 + width
                    a06 = a[left0 + k + 6]
                    a16 = a[left1 + k + 6]
                    a26 = a[left2 + k + 6]
                    a36 = a[left3 + k + 6]
                    b6 = b5 + width
                    a07 = a[left0 + k + 7]
                    a17 = a[left1 + k + 7]
                    a27 = a[left2 + k + 7]
                    a37 = a[left3 + k + 7]
                    b7 = b6 + width
                    for j in range(width):
                        mod = _specialize_mod(mod)
                        v0 = b[b0 + j]
                        v1 = b[b1 + j]
                        v2 = b[b2 + j]
                        v3 = b[b3 + j]
                        v4 = b[b4 + j]
                        v5 = b[b5 + j]
                        v6 = b[b6 + j]
                        v7 = b[b7 + j]
                        result[out0 + j] = (
                            result[out0 + j]
                            + a00 * v0
                            + a01 * v1
                            + a02 * v2
                            + a03 * v3
                            + a04 * v4
                            + a05 * v5
                            + a06 * v6
                            + a07 * v7
                        ) % mod
                        result[out1 + j] = (
                            result[out1 + j]
                            + a10 * v0
                            + a11 * v1
                            + a12 * v2
                            + a13 * v3
                            + a14 * v4
                            + a15 * v5
                            + a16 * v6
                            + a17 * v7
                        ) % mod
                        result[out2 + j] = (
                            result[out2 + j]
                            + a20 * v0
                            + a21 * v1
                            + a22 * v2
                            + a23 * v3
                            + a24 * v4
                            + a25 * v5
                            + a26 * v6
                            + a27 * v7
                        ) % mod
                        result[out3 + j] = (
                            result[out3 + j]
                            + a30 * v0
                            + a31 * v1
                            + a32 * v2
                            + a33 * v3
                            + a34 * v4
                            + a35 * v5
                            + a36 * v6
                            + a37 * v7
                        ) % mod
                    k += 8
            while k + 1 < middle:
                a00 = a[left0 + k]
                a10 = a[left1 + k]
                a20 = a[left2 + k]
                a30 = a[left3 + k]
                b0 = k * width
                a01 = a[left0 + k + 1]
                a11 = a[left1 + k + 1]
                a21 = a[left2 + k + 1]
                a31 = a[left3 + k + 1]
                b1 = b0 + width
                for j in range(width):
                    mod = _specialize_mod(mod)
                    v0 = b[b0 + j]
                    v1 = b[b1 + j]
                    result[out0 + j] = (
                        result[out0 + j]
                        + a00 * v0
                        + a01 * v1
                    ) % mod
                    result[out1 + j] = (
                        result[out1 + j]
                        + a10 * v0
                        + a11 * v1
                    ) % mod
                    result[out2 + j] = (
                        result[out2 + j]
                        + a20 * v0
                        + a21 * v1
                    ) % mod
                    result[out3 + j] = (
                        result[out3 + j]
                        + a30 * v0
                        + a31 * v1
                    ) % mod
                k += 2
            if k < middle:
                right = k * width
                v = a[left0 + k]
                for j in range(width):
                    result[out0 + j] = (result[out0 + j] + v * b[right + j]) % mod
                v = a[left1 + k]
                for j in range(width):
                    result[out1 + j] = (result[out1 + j] + v * b[right + j]) % mod
                v = a[left2 + k]
                for j in range(width):
                    result[out2 + j] = (result[out2 + j] + v * b[right + j]) % mod
                v = a[left3 + k]
                for j in range(width):
                    result[out3 + j] = (result[out3 + j] + v * b[right + j]) % mod
        for i in range(height // 4 * 4, height):
            k = 0
            left = i * middle
            out = i * width
            while k + 1 < middle:
                a0 = a[left + k]
                b0 = k * width
                a1 = a[left + k + 1]
                b1 = b0 + width
                for j in range(width):
                    result[out + j] = (
                        result[out + j]
                        + a0 * b[b0 + j]
                        + a1 * b[b1 + j]
                    ) % mod
                k += 2
            if k < middle:
                right = k * width
                v = a[left + k]
                for j in range(width):
                    result[out + j] = (result[out + j] + v * b[right + j]) % mod
        return self._from_data(
            height, width, result, mod
        )

    def pow(self, exponent: int):
        """Return a new matrix equal to self raised to the nonnegative integer exponent.

        Constraints:
            The matrix is square.
            exponent >= 0.

        Time:
            O(N^2 + N^3 log(exponent + 1)).

        Space:
            O(N^2 + log(exponent + 1)).
        """
        n = self.h
        mod = self.mod
        if exponent == 0 or not n:
            return self.identity(n, mod)
        if n == 1:
            return self._from_data(1, 1, [pow(self.data[0], exponent, mod)], mod)
        if n == 2:
            a, b, c, d = self.data
            trace = (a + d) % mod
            det = (a * d - b * c) % mod
            x, y = 1, 0
            for bit in bin(exponent)[3:]:
                square = x * x % mod
                x, y = (square * trace + 2 * x * y) % mod, (y * y - square * det) % mod
                if bit == "1":
                    x, y = (x * trace + y) % mod, -x * det % mod
            return self._from_data(
                2, 2, [(x * a + y) % mod, x * b % mod, x * c % mod, (x * d + y) % mod], mod
            )
        step = min(16, isqrt(n) + 1)
        if n < 32 or exponent.bit_length() + exponent.bit_count() <= step + n // step + 12:
            result = self.copy()
            for bit in bin(exponent)[3:]:
                result = result.product(result)
                if bit == "1":
                    result = result.product(self)
            return result
        coefficients = _power_remainder(self.characteristic(), exponent, mod)
        while coefficients and not coefficients[-1]:
            coefficients.pop()
        if not coefficients:
            return self.zero(n, n, mod)
        if not any(coefficients[:-1]):
            result = self.pow(len(coefficients) - 1)
            return result if coefficients[-1] == 1 else result * coefficients[-1]
        step = min(step, isqrt(len(coefficients)) + 1)
        powers = [self]
        for _ in range(1, step):
            powers.append(powers[-1].product(self))
        result = None
        for start in range((len(coefficients) - 1) // step * step, -1, -step):
            if result is None:
                result = self.zero(n, n, mod)
            else:
                result = result.product(powers[-1])
            data = result.data
            v = coefficients[start]
            for j in range(0, n * n, n + 1):
                data[j] += v
            for i in range(1, min(step, len(coefficients) - start)):
                factor = coefficients[start + i]
                if not factor:
                    continue
                source = powers[i - 1].data
                for j in range(n * n):
                    mod = _specialize_mod(mod)
                    data[j] = (data[j] + factor * source[j]) % mod
            for j in range(0, n * n, n + 1):
                data[j] %= mod
        return result

    def det(self) -> int:
        """Return the determinant of this matrix modulo its prime modulus.

        Constraints:
            The matrix is square.

        Time:
            O(N^3).

        Space:
            O(N^2).
        """
        return _eliminate(self.data.copy(), self.h, self.w, self.mod, True)

    def characteristic(self) -> list[int]:
        """Return coefficients of det(x I - self).

        The coefficient of x^i is returned at index i.

        Constraints:
            The matrix is square.

        Time:
            O(N^3).

        Space:
            O(N^2).
        """
        n = self.h
        mod = self.mod
        a = self.data.copy()
        for column in range(n - 2):
            pivot = column + 1
            while (
                pivot < n
                and not a[pivot * n + column]
            ):
                pivot += 1
            if pivot == n:
                continue
            next_row = column + 1
            if pivot != next_row:
                left = next_row * n
                right = pivot * n
                for j in range(n):
                    a[left + j], a[right + j] = (
                        a[right + j], a[left + j]
                    )
                for i in range(n):
                    left = i * n + next_row
                    right = i * n + pivot
                    a[left], a[right] = a[right], a[left]
            row = next_row * n
            inverse = pow(a[row + column], -1, mod)
            for i in range(column + 2, n):
                target = i * n
                factor = a[target + column] * inverse % mod
                if not factor:
                    continue
                for j in range(column, n):
                    mod = _specialize_mod(mod)
                    a[target + j] = (
                        a[target + j] - factor * a[row + j]
                    ) % mod
                for j in range(n):
                    mod = _specialize_mod(mod)
                    index = j * n + next_row
                    a[index] = (
                        a[index] + factor * a[j * n + i]
                    ) % mod

        polynomials = [[1]]
        for i in range(n):
            previous = polynomials[i]
            polynomial = [0] * (i + 2)
            diagonal = a[i * n + i]
            for k in range(i + 1):
                polynomial[k + 1] = previous[k]
            for k in range(i + 1):
                polynomial[k] = (
                    polynomial[k]
                    + diagonal * previous[k]
                ) % mod
            product = 1
            for j in range(i - 1, -1, -1):
                product = -product * a[(j + 1) * n + j] % mod
                factor = product * a[j * n + i] % mod
                previous = polynomials[j]
                for k in range(j + 1):
                    mod = _specialize_mod(mod)
                    polynomial[k] = (
                        polynomial[k] + factor * previous[k]
                    ) % mod
            polynomials.append(polynomial)
        result = polynomials[n]
        for i in range(1, n + 1, 2):
            index = n - i
            result[index] = -result[index] % mod
        return result

    def rank(self) -> int:
        """Return the rank of this matrix.

        Constraints:
            The modulus is prime.

        Time:
            O(H W min(H, W)).

        Space:
            O(H W).
        """
        if self.h <= 1 or self.w <= 1:
            return int(any(self.data))
        if self.h > 2 * self.w:
            data = []
            for i in range(self.w):
                data.extend(self.data[i::self.w])
            return _eliminate(data, self.w, self.h, self.mod, False)
        return _eliminate(self.data.copy(), self.h, self.w, self.mod, False)

    def ref(self):
        """Return a row echelon form.

        Time:
            O(H W min(H, W)).

        Space:
            O(H W).
        """
        data, _, _ = _row_reduce_data(
            self.data,
            self.h,
            self.w,
            self.w,
            self.mod,
            False,
        )
        return self._from_data(
            self.h, self.w, data, self.mod
        )

    def rref(self):
        """Return the reduced row echelon form.

        Time:
            O(H W min(H, W)).

        Space:
            O(H W).
        """
        data, _, _ = _row_reduce_data(
            self.data,
            self.h,
            self.w,
            self.w,
            self.mod,
            True,
        )
        return self._from_data(
            self.h, self.w, data, self.mod
        )

    def inv(self):
        """Return the inverse of this matrix, or None when it is singular.

        Constraints:
            The matrix is square.

        Time:
            O(N^3).

        Space:
            O(N^2).
        """
        data = _inverse(self.data.copy(), self.h, self.mod)
        if data is None:
            return None
        return self._from_data(
            self.h, self.w, data, self.mod
        )

    def solve_linear(self, vector: list[int]):
        """Return a particular solution and a null-space basis.

        The return value is (solution, basis), where every solution is
        solution plus a linear combination of basis. None is returned
        when the system is inconsistent.

        Constraints:
            len(vector) == self.h.

        Time:
            O(H W min(H, W)).

        Space:
            O(H W + W^2).
        """
        height = self.h
        columns = self.w
        width = columns + 1
        data = [0] * (height * width)
        source = self.data
        mod = self.mod
        for i in range(height):
            row = i * width
            source_row = i * columns
            data[row:row + columns] = (
                source[source_row:source_row + columns]
            )
            data[row + columns] = vector[i] % mod
        data, rank, pivot_columns = _row_reduce_data(
            data, height, width, columns, mod, True
        )
        for i in range(rank, height):
            if data[i * width + columns]:
                return None

        solution = [0] * columns
        for i, column in enumerate(pivot_columns):
            solution[column] = data[i * width + columns]
        basis = []
        pivot_index = 0
        for free in range(columns):
            if (
                pivot_index < rank
                and pivot_columns[pivot_index] == free
            ):
                pivot_index += 1
                continue
            vector = [0] * columns
            vector[free] = 1
            for i, column in enumerate(pivot_columns):
                vector[column] = -data[i * width + free] % mod
            basis.append(vector)
        return solution, basis

    def solve(self, vector: list[int]):
        """Return a particular solution and a null-space basis.

        This is an alias of solve_linear.

        Time:
            O(H W min(H, W)).

        Space:
            O(H W + W^2).
        """
        return self.solve_linear(vector)

    def adjugate(self):
        """Return the adjugate, including for singular matrices.

        Constraints:
            The matrix is square.

        Time:
            O(N^3).

        Space:
            O(N^2).
        """
        n = self.h
        return self._from_data(
            n,
            n,
            _adjugate_data(self.data, n, self.mod),
            self.mod,
        )
