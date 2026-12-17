# Library: https://github.com/tyuyu-62/cp-library

class RangeMexQuerySuffix:
    """Point updates and suffix mex queries on a fixed-length integer array."""

    __slots__ = ("_a", "_n", "_size", "_tree", "_positions")

    def __init__(self, a):
        """Copy the integer sequence a of length n.

        Constraints: a contains integers; n >= 0.
        Time: O(n + 1).
        Space: O(n + 1).
        """
        self._a = list(a)
        self._n = n = len(self._a)
        self._size = size = 1 << (max(1, n) - 1).bit_length()
        self._tree = tree = [-1] * (size << 1)
        self._positions = _SuffixMexPositions(self._a, tree)
        for node in range(size - 1, 0, -1):
            tree[node] = min(tree[node << 1], tree[node << 1 | 1])

    def set(self, i: int, x: int) -> None:
        """Replace a[i] with the integer x.

        Constraints: 0 <= i < n.
        Time: O(log(n + 1)).
        Space: O(log(n + 1)) auxiliary.
        """
        old = self._a[i]
        if old == x:
            return
        positions = self._positions
        roots = positions._roots
        size = self._size
        tree = self._tree
        if 0 <= old < self._n:
            roots[old] = positions._erase(roots[old], i + 1)
            if tree[size + old] == i:
                self._refresh(size + old, positions._last(old))
        if 0 <= x < self._n:
            roots[x] = positions._insert(roots[x], i + 1)
            if tree[size + x] < i:
                self._refresh(size + x, i)
        self._a[i] = x

    def _refresh(self, node, last):
        tree = self._tree
        tree[node] = last
        while node > 1:
            last = min(last, tree[node ^ 1])
            node >>= 1
            if tree[node] == last:
                break
            tree[node] = last

    def mex(self, l: int) -> int:
        """Return the smallest nonnegative integer absent from a[l:n].

        Constraints: 0 <= l <= n.
        Time: O(log(n + 1)).
        Space: O(1) auxiliary.
        """
        tree = self._tree
        if tree[self._size] < l:
            return 0
        if tree[1] >= l:
            return self._n
        node = 1
        while node < self._size:
            node <<= 1
            if tree[node] >= l:
                node |= 1
        return node - self._size


class _SuffixMexPositions:
    __slots__ = ("_roots", "_left", "_right", "_height")

    def __init__(self, a, tree):
        n = len(a)
        self._roots = roots = [0] * n
        self._left = [0] * (n + 1)
        self._right = [0] * (n + 1)
        self._height = [0] * (n + 1)
        for x in a:
            if 0 <= x < n:
                roots[x] += 1
        end = 0
        for value, count in enumerate(roots):
            end += count
            roots[value] = end
        if not end:
            return
        items = [0] * end
        for i in range(n - 1, -1, -1):
            x = a[i]
            if 0 <= x < n:
                roots[x] -= 1
                items[roots[x]] = i + 1
        size = len(tree) >> 1
        for value in range(n - 1, -1, -1):
            start = roots[value]
            if start == end:
                roots[value] = 0
                continue
            tree[size + value] = items[end - 1] - 1
            if start + 1 == end:
                node = items[start]
                roots[value] = node
                self._height[node] = 1
            else:
                roots[value] = self._build(items, start, end)
            end = start

    def _build(self, items, left, right):
        mid = (left + right) >> 1
        node = items[mid]
        if left < mid:
            self._left[node] = self._build(items, left, mid)
        if mid + 1 < right:
            self._right[node] = self._build(items, mid + 1, right)
        self._height[node] = (right - left).bit_length()
        return node

    def _pull(self, node):
        height = self._height
        height[node] = 1 + max(height[self._left[node]], height[self._right[node]])

    def _rotate_left(self, node):
        child = self._right[node]
        self._right[node] = self._left[child]
        self._left[child] = node
        self._pull(node)
        self._pull(child)
        return child

    def _rotate_right(self, node):
        child = self._left[node]
        self._left[node] = self._right[child]
        self._right[child] = node
        self._pull(node)
        self._pull(child)
        return child

    def _balance(self, node):
        left = self._left
        right = self._right
        height = self._height
        lh = height[left[node]]
        rh = height[right[node]]
        if lh - rh > 1:
            child = left[node]
            if height[left[child]] < height[right[child]]:
                left[node] = self._rotate_left(child)
            return self._rotate_right(node)
        if rh - lh > 1:
            child = right[node]
            if height[right[child]] < height[left[child]]:
                right[node] = self._rotate_right(child)
            return self._rotate_left(node)
        height[node] = max(lh, rh) + 1
        return node

    def _restore(self, root, path, child):
        left = self._left
        right = self._right
        height = self._height
        while path:
            node = path.pop()
            if node > 0:
                right[node] = child
            else:
                node = -node
                left[node] = child
            old = height[node]
            child = self._balance(node)
            if height[child] == old and path:
                if child != node:
                    parent = path[-1]
                    if parent > 0:
                        right[parent] = child
                    else:
                        left[-parent] = child
                return root
        return child

    def _insert(self, root, node):
        left = self._left
        right = self._right
        left[node] = right[node] = 0
        self._height[node] = 1
        if not root:
            return node
        path = []
        cur = root
        while cur:
            if node < cur:
                path.append(-cur)
                cur = left[cur]
            else:
                path.append(cur)
                cur = right[cur]
        return self._restore(root, path, node)

    def _erase(self, root, node):
        left = self._left
        right = self._right
        path = []
        cur = root
        while cur != node:
            if node < cur:
                path.append(-cur)
                cur = left[cur]
            else:
                path.append(cur)
                cur = right[cur]
        if not left[node] or not right[node]:
            child = left[node] or right[node]
        else:
            successor = right[node]
            branch = []
            while left[successor]:
                branch.append(-successor)
                successor = left[successor]
            right[successor] = self._restore(right[node], branch, right[successor])
            left[successor] = left[node]
            child = self._balance(successor)
        return self._restore(root, path, child)

    def _last(self, value):
        node = self._roots[value]
        if not node:
            return -1
        while self._right[node]:
            node = self._right[node]
        return node - 1
