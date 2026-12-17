# Library: https://github.com/tyuyu-62/cp-library
class MexSetMulti:
    """Maintain a multiset of integers in [0, n) and its minimum excluded value."""

    __slots__ = ("_levels", "_mex", "_counts")

    def __init__(self, n: int):
        """Create an empty multiset with exclusive value bound n.

        Constraints: n >= 0.
        Time: O(n + 1).
        Space: O(n + 1).
        """
        self._counts = [0] * n
        self._mex = 0
        self._levels = levels = []
        length = n + 1
        while True:
            blocks = (length + 31) >> 5
            level = [4294967295] * blocks
            level[-1] = (1 << (((length - 1) & 31) + 1)) - 1
            levels.append(level)
            if blocks == 1:
                break
            length = blocks

    def add(self, x: int) -> None:
        """Add one occurrence of x.

        Constraints: 0 <= x < n.
        Time: O(1 + log_32(n + 1)).
        Space: O(1) auxiliary.
        """
        counts = self._counts
        counts[x] += 1
        if counts[x] != 1:
            return
        levels = self._levels
        update = x == self._mex
        depth = 0
        while True:
            level = levels[depth]
            block = x >> 5
            word = level[block] & ~(1 << (x & 31))
            level[block] = word
            if word:
                break
            depth += 1
            x = block
        if update:
            x = (block << 5) + (word & -word).bit_length() - 1
            while depth:
                depth -= 1
                word = levels[depth][x]
                x = (x << 5) + (word & -word).bit_length() - 1
            self._mex = x

    def discard(self, x: int) -> None:
        """Remove one occurrence of x; an absent value is unchanged.

        Constraints: 0 <= x < n.
        Time: O(1 + log_32(n + 1)).
        Space: O(1) auxiliary.
        """
        counts = self._counts
        if not counts[x]:
            return
        counts[x] -= 1
        if counts[x]:
            return
        if x < self._mex:
            self._mex = x
        for level in self._levels:
            block = x >> 5
            word = level[block]
            level[block] = word | (1 << (x & 31))
            if word:
                return
            x = block

    def mex(self) -> int:
        """Return the smallest missing nonnegative integer, or n if all are present.

        Constraints: None.
        Time: O(1).
        Space: O(1) auxiliary.
        """
        return self._mex
