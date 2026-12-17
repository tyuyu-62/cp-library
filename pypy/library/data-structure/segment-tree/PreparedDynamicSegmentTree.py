# Library: https://github.com/tyuyu-62/cp-library
from bisect import bisect_left


class PreparedDynamicSegmentTree:
    """Dynamic segment tree over positions known before construction.

    Positions may be sparse. Only positions supplied to the constructor can
    be set or got, while range endpoints may be arbitrary. Positions that
    have not been set have value e.

    Args:
        positions: All positions that may be set. They may be unsorted and
            may contain duplicates.
        op: Associative binary operation.
        e: Identity element of op.

    Constraints:
        op is associative and e is its identity element.
        Every set and get position is included in positions.
        All half-open ranges are valid.

    Time:
        O(K log K) construction, where K is the number of distinct positions.
        O(log K) per point or range operation.

    Space:
        O(K).
    """

    __slots__ = ("_op", "_e", "_positions", "_index", "_shift", "_starts", "_size", "_data")

    def __init__(self, positions, op, e) -> None:
        points = sorted(set(positions))
        count = len(points)
        size = 1 << (count - 1).bit_length() if count else 1
        self._op = op
        self._e = e
        self._positions = points
        self._starts = None
        if count >= 32 and all(isinstance(x, int) for x in points):
            span = points[-1] - points[0]
            shift = max(0, span.bit_length() - count.bit_length() + 4)
            starts = [0] * ((span >> shift) + 2)
            base = points[0]
            for x in points:
                starts[((x - base) >> shift) + 1] += 1
            for i in range(1, len(starts)):
                starts[i] += starts[i - 1]
            self._shift = shift
            self._starts = starts
        self._index = {
            position: i + size
            for i, position in enumerate(points)
        }
        self._size = size
        self._data = [e] * (size << 1)

    def __len__(self) -> int:
        """Return the number of prepared positions in O(1)."""
        return len(self._positions)

    def set(self, i: int, x) -> None:
        """Set the value at position i to x.

        Constraints: i is a prepared position.
        Time: O(1 + log(K + 1)), assuming constant-time dictionary lookups.
        Space: O(1) auxiliary, excluding callbacks.
        """
        node = self._index[i]
        data = self._data
        op = self._op
        data[node] = x
        while node > 1:
            data[node >> 1] = op(data[node & -2], data[node | 1])
            node >>= 1

    def get(self, i: int):
        """Return the value at position i in O(1)."""
        return self._data[self._index[i]]

    def _lower_bound(self, x):
        positions = self._positions
        size = self._size
        if not positions or x <= positions[0]:
            return size
        if x > positions[-1]:
            return size + len(positions)
        if self._starts is None or not isinstance(x, int):
            return size + bisect_left(positions, x)
        node = self._index.get(x)
        if node is not None:
            return node
        bucket = (x - positions[0]) >> self._shift
        starts = self._starts
        return size + bisect_left(positions, x, starts[bucket], starts[bucket + 1])

    def prod(self, l: int, r: int):
        """Return the product at the prepared positions in the interval [l, r).

        Constraints: l <= r.
        Time: O(1 + log(K + 1)), assuming constant-time dictionary lookups.
        Space: O(1) auxiliary, excluding callbacks.
        """
        left = self._lower_bound(l)
        right = self._lower_bound(r)
        if left == right:
            return self._e
        data = self._data
        if left == self._size and right == left + len(self._positions):
            return data[1]
        op = self._op
        width = right - left
        if ((width + (width >> 5)) ^ width) > width:
            lv = rv = self._e
            while left < right:
                if left & 1:
                    lv = op(lv, data[left])
                    left += 1
                if right & 1:
                    right -= 1
                    rv = op(data[right], rv)
                left >>= 1
                right >>= 1
            return op(lv, rv)
        h = (left ^ right).bit_length() - 1
        mid = right >> h << h
        h = (mid - left).bit_length() - 1
        node = (mid >> h) - 1
        value = data[node]
        pos = node << h
        while left < pos:
            h = (pos - left).bit_length() - 1
            value = op(data[(pos >> h) - 1], value)
            pos -= 1 << h
        while mid < right:
            h = (right - mid).bit_length() - 1
            value = op(value, data[mid >> h])
            mid += 1 << h
        return value

    def all_prod(self):
        """Return the product at all prepared positions in O(1)."""
        return self._data[1]

    def max_right(self, l: int, upper: int, f) -> int:
        """Return the largest r in [l, upper] satisfying f(prod(l, r)).

        Constraints: l <= upper, f(e) is true, and f is monotone as r increases.
        Time: O(1 + log(K + 1)), assuming constant-time dictionary lookups.
        Space: O(1) auxiliary, excluding callbacks.
        """
        left = self._lower_bound(l)
        right = self._lower_bound(upper)
        size = self._size
        data = self._data
        op = self._op
        value = self._e
        while left < right:
            h = min(left & -left, right - left).bit_length() - 1
            node = left >> h
            merged = op(value, data[node])
            if f(merged):
                value = merged
                left += 1 << h
                continue
            while node < size:
                node <<= 1
                merged = op(value, data[node])
                if f(merged):
                    value = merged
                    node += 1
            return self._positions[node - size]
        return upper

    def min_left(self, lower: int, r: int, f) -> int:
        """Return the smallest l in [lower, r] satisfying f(prod(l, r)).

        Constraints: lower <= r, f(e) is true, and f is monotone as l decreases.
        Time: O(1 + log(K + 1)), assuming constant-time dictionary lookups.
        Space: O(1) auxiliary, excluding callbacks.
        """
        left = self._lower_bound(lower)
        right = self._lower_bound(r)
        size = self._size
        data = self._data
        op = self._op
        value = self._e
        while left < right:
            h = min(right & -right, right - left).bit_length() - 1
            node = (right >> h) - 1
            merged = op(data[node], value)
            if f(merged):
                value = merged
                right -= 1 << h
                continue
            while node < size:
                node = node << 1 | 1
                merged = op(data[node], value)
                if f(merged):
                    value = merged
                    node -= 1
            return self._positions[node - size] + 1
        return lower

    def __str__(self) -> str:
        """Return values at all prepared positions in O(K)."""
        size = self._size
        count = len(self._positions)
        return str(self._data[size:size + count])

    def __getitem__(self, i: int):
        """Return the value at position i in O(1)."""
        return self.get(i)

    def __setitem__(self, i: int, x) -> None:
        """Set the value at position i to x.

        Constraints: i is a prepared position.
        Time: O(1 + log(K + 1)), assuming constant-time dictionary lookups.
        Space: O(1) auxiliary, excluding callbacks.
        """
        self.set(i, x)
