# Library: https://github.com/tyuyu-62/cp-library
from math import sqrt


def isqrt(x: int) -> int:
    y = int(sqrt(x))
    while (y + 1) * (y + 1) <= x:
        y += 1
    while y * y > x:
        y -= 1
    return y


def _bucket_left(a, x):
    n = len(a)
    if n <= 16:
        i = 0
        while i < n and a[i] < x:
            i += 1
        return i
    i = 0
    while n > 1:
        step = n >> 1
        i += (a[i + step - 1] < x) * step
        n -= step
    return i + (a[i] < x)


def _bucket_right(a, x):
    n = len(a)
    if n <= 16:
        i = 0
        while i < n and not x < a[i]:
            i += 1
        return i
    i = 0
    while n > 1:
        step = n >> 1
        i += (not x < a[i + step - 1]) * step
        n -= step
    return i + (not x < a[i])


class SortedSetMulti:
    """Sorted multiset based on square-root decomposition.

    B is the number of buckets, and L is the largest bucket size.

    Args:
        a: Initial elements including duplicates.

    Constraints:
        Elements are totally ordered.

    Time:
        O(N) construction if a is sorted, otherwise O(N log N).

    Space:
        O(N).
    """

    BUCKET_RATIO = 4
    SPLIT_RATIO = 8
    __slots__ = ("size", "a", "_maxes", "_bit")

    def __init__(self, a=[]) -> None:
        """Build a sorted multiset from a.

        Constraints:
            The elements of a are totally ordered.

        Time:
            O(N) if a is sorted, otherwise O(N log N).

        Space:
            O(N) including the input copy.
        """
        a = list(a)
        n = len(a)
        i = 1
        while i < n:
            if a[i - 1] > a[i]:
                a.sort()
                break
            i += 1
        self.size = n
        if n <= self.SPLIT_RATIO:
            num_bucket = int(n > 0)
        else:
            num_bucket = isqrt((n - 1) // self.BUCKET_RATIO) + 1
        self.a = [
            a[n * i // num_bucket:n * (i + 1) // num_bucket]
            for i in range(num_bucket)
        ]
        self._maxes = [bucket[-1] for bucket in self.a]
        self._bit = None

    def __iter__(self):
        """Iterate over all elements in ascending order.

        Time:
            O(N).
        """
        for bucket in self.a:
            for value in bucket:
                yield value

    def __reversed__(self):
        """Iterate over all elements in descending order.

        Time:
            O(N).
        """
        for bucket in reversed(self.a):
            for value in reversed(bucket):
                yield value

    def __eq__(self, other) -> bool:
        """Return whether all elements including duplicates equal other.

        Time:
            O(N).
        """
        return list(self) == list(other)

    def __len__(self) -> int:
        """Return the number of elements including duplicates.

        Time:
            O(1).
        """
        return self.size

    def __repr__(self) -> str:
        """Return a debug representation.

        Time:
            O(N).
        """
        return "SortedSetMulti" + str(self.a)

    def __str__(self) -> str:
        """Return a multiset-like string.

        Time:
            O(N).
        """
        value = str(list(self))
        return "{" + value[1:len(value) - 1] + "}"

    def _build_index(self):
        bit = [0] + [len(bucket) for bucket in self.a]
        for i in range(1, len(bit)):
            parent = i + (i & -i)
            if parent < len(bit):
                bit[parent] += bit[i]
        self._bit = bit
        return bit

    def _update(self, b, delta):
        bit = self._bit
        if bit is not None:
            b += 1
            while b < len(bit):
                bit[b] += delta
                b += b & -b

    def _prefix(self, b):
        if len(self.a) <= 32:
            total = 0
            for j in range(b):
                total += len(self.a[j])
            return total
        bit = self._bit
        if bit is None:
            bit = self._build_index()
        total = 0
        while b:
            total += bit[b]
            b &= b - 1
        return total

    def _locate(self, i):
        if i < 0:
            i += self.size
        if i < 0 or i >= self.size:
            raise IndexError
        if i == 0:
            return 0, 0
        if i == self.size - 1:
            return len(self.a) - 1, -1
        if len(self.a) <= 32:
            b = 0
            while i >= len(self.a[b]):
                i -= len(self.a[b])
                b += 1
            return b, i
        bit = self._bit
        if bit is None:
            bit = self._build_index()
        b = 0
        step = 1 << (len(self.a).bit_length() - 1)
        while step:
            j = b + step
            if j < len(bit):
                count = bit[j]
                take = count <= i
                i -= count * take
                b += step * take
            step >>= 1
        return b, i

    def _position(self, x):
        b = _bucket_left(self._maxes, x)
        if b == len(self.a):
            bucket = self.a[-1]
            return bucket, b - 1, len(bucket)
        bucket = self.a[b]
        return bucket, b, _bucket_left(bucket, x)

    def __contains__(self, x) -> bool:
        """Return whether x is contained.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)).

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_left(self._maxes, x)
        if b == len(self.a):
            return False
        bucket = self.a[b]
        return bucket[_bucket_left(bucket, x)] == x

    def count(self, x) -> int:
        """Return the number of occurrences of x.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)), plus O(B) for the first rank lookup after
            construction, a bucket split or a bucket removal.

        Space:
            O(B) for the cached index.
        """
        return self.index_right(x) - self.index(x)

    def add(self, x) -> bool:
        """Add one x and return True.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(L + B) in the worst case.

        Space:
            O(L + B) including split storage.
        """
        if not self.size:
            self.a = [[x]]
            self._maxes = [x]
            self.size = 1
            self._bit = None
            return True
        bucket, b, i = self._position(x)
        bucket.insert(i, x)
        self.size += 1
        if len(bucket) > len(self.a) * self.SPLIT_RATIO:
            mid = len(bucket) >> 1
            self.a[b:b + 1] = [bucket[:mid], bucket[mid:]]
            self._maxes[b:b + 1] = [bucket[mid - 1], bucket[-1]]
            self._bit = None
        else:
            self._maxes[b] = bucket[-1]
            self._update(b, 1)
        return True

    def _pop(self, bucket, b, i):
        value = bucket.pop(i)
        self.size -= 1
        if bucket:
            self._maxes[b] = bucket[-1]
            self._update(b, -1)
        else:
            del self.a[b]
            del self._maxes[b]
            self._bit = None
        return value

    def discard(self, x) -> bool:
        """Discard one x and return whether it was contained.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(L + B) in the worst case.

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_left(self._maxes, x)
        if b == len(self.a):
            return False
        bucket = self.a[b]
        i = _bucket_left(bucket, x)
        if bucket[i] != x:
            return False
        self._pop(bucket, b, i)
        return True

    def lt(self, x):
        """Return the largest element less than x, or None.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)).

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_left(self._maxes, x)
        if b < len(self.a):
            bucket = self.a[b]
            i = _bucket_left(bucket, x)
            if i:
                return bucket[i - 1]
        if b:
            return self._maxes[b - 1]

    def le(self, x):
        """Return the largest element less than or equal to x, or None.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)).

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_right(self._maxes, x)
        if b < len(self.a):
            bucket = self.a[b]
            i = _bucket_right(bucket, x)
            if i:
                return bucket[i - 1]
        if b:
            return self._maxes[b - 1]

    def gt(self, x):
        """Return the smallest element greater than x, or None.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)).

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_right(self._maxes, x)
        if b < len(self.a):
            bucket = self.a[b]
            return bucket[_bucket_right(bucket, x)]

    def ge(self, x):
        """Return the smallest element greater than or equal to x.

        Return None if it does not exist.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)).

        Space:
            O(1) auxiliary space.
        """
        b = _bucket_left(self._maxes, x)
        if b < len(self.a):
            bucket = self.a[b]
            return bucket[_bucket_left(bucket, x)]

    def __getitem__(self, i: int):
        """Return the i-th element including duplicates.

        Negative indices are supported.

        Constraints:
            -N <= i < N.

        Time:
            O(log(N + 1)), plus O(B) for the first rank lookup after
            construction, a bucket split or a bucket removal.

        Space:
            O(B) for the cached index.
        """
        b, i = self._locate(i)
        return self.a[b][i]

    def pop(self, i: int = -1):
        """Remove and return the i-th element including duplicates.

        Negative indices are supported.

        Constraints:
            -N <= i < N.

        Time:
            O(L + B) in the worst case.

        Space:
            O(B) for the cached index.
        """
        b, i = self._locate(i)
        return self._pop(self.a[b], b, i)

    def index(self, x) -> int:
        """Return the number of elements less than x.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)), plus O(B) for the first rank lookup after
            construction, a bucket split or a bucket removal.

        Space:
            O(B) for the cached index.
        """
        b = _bucket_left(self._maxes, x)
        if b == len(self.a):
            return self.size
        return self._prefix(b) + _bucket_left(self.a[b], x)

    def index_right(self, x) -> int:
        """Return the number of elements less than or equal to x.

        Constraints:
            x is comparable to all stored elements.

        Time:
            O(log(N + 1)), plus O(B) for the first rank lookup after
            construction, a bucket split or a bucket removal.

        Space:
            O(B) for the cached index.
        """
        b = _bucket_right(self._maxes, x)
        if b == len(self.a):
            return self.size
        return self._prefix(b) + _bucket_right(self.a[b], x)
