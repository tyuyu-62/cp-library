# Library: https://github.com/tyuyu-62/cp-library
class CentroidDecomposition:
    """Centroid decomposition of an unweighted tree.

    Call ``build`` after adding all edges. ``parent`` and ``depth``
    represent the centroid tree. Its root is stored in ``root``.
    After build, the original tree is stored in CSR arrays ``start``
    and ``to``.

    Args:
        n: Number of vertices.

    Constraints:
        1 <= n.
        The supplied edges form a tree.

    Time:
        O(N) construction and O(N) build.

    Space:
        O(N).
    """

    __slots__ = (
        "n",
        "start",
        "to",
        "parent",
        "depth",
        "root",
        "_edges",
        "_shift",
    )

    def __init__(self, n: int) -> None:
        self.n = n
        self.start = None
        self.to = None
        self.parent = [-2] * n
        self.depth = [-1] * n
        self.root = -1
        self._edges = []
        self._shift = n.bit_length()

    def add_edge(self, u: int, v: int) -> None:
        """Add an undirected edge between u and v.

        Constraints:
            0 <= u, v < n, before build.

        Time:
            Amortized O(1).

        Space:
            Amortized O(1).
        """
        self._edges.append((u << self._shift) | v)

    def build(self) -> None:
        """Build the centroid tree.

        Calling build again after completion does nothing.
        Ties favor the centroid closest to the component entry vertex.

        Constraints:
            The supplied edges form a tree.

        Time:
            O(N).

        Space:
            O(N).
        """
        if self.root >= 0:
            return

        n = self.n
        shift = self._shift
        mask = (1 << shift) - 1
        edges = self._edges
        offset = [0] * (n + 1)
        for edge in edges:
            offset[(edge >> shift) + 1] += 1
            offset[(edge & mask) + 1] += 1
        i = 0
        while i < n:
            offset[i + 1] += offset[i]
            i += 1
        cursor = offset[:-1]
        to = [0] * (len(edges) << 1)
        for edge in edges:
            u = edge >> shift
            v = edge & mask
            to[cursor[u]] = v
            cursor[u] += 1
            to[cursor[v]] = u
            cursor[v] += 1
        self.start = offset
        self.to = to
        self._edges = None
        del cursor, edges

        parent = self.parent
        depth = self.depth
        up = [-1] * n
        order = [0]
        for u in order:
            for j in range(offset[u], offset[u + 1]):
                v = to[j]
                if v != up[u]:
                    up[v] = u
                    order.append(v)

        size = [1] * n
        heavy = [-1] * n
        for i in range(n - 1, 0, -1):
            v = order[i]
            u = up[v]
            size[u] += size[v]
            if heavy[u] < 0 or size[v] > size[heavy[u]]:
                heavy[u] = v

        pos = [0] * n
        head = [0] * n
        stack = [0]
        i = 0
        while stack:
            u = stack.pop()
            first = i
            while u >= 0:
                pos[u] = i
                head[u] = first
                order[i] = u
                i += 1
                h = heavy[u]
                if h >= 0 and size[u] > size[h] + 1:
                    for j in range(offset[u], offset[u + 1]):
                        v = to[j]
                        if v != up[u] and v != h:
                            stack.append(v)
                u = h
        del heavy

        tasks = [(0, -1, [])]
        while tasks:
            top, prev, cuts = tasks.pop()
            left = pos[top]
            total = size[top]
            entry = left
            if prev >= 0 and left <= pos[prev] < left + total:
                entry = pos[up[prev]]
            rank = entry - left
            for v in cuts:
                total -= size[v]
                if pos[v] < entry:
                    rank -= size[v]

            half = total >> 1
            mid = left + half
            if total == half * 2 and rank < half:
                mid -= 1
            for v in cuts:
                if pos[v] > mid:
                    break
                mid += size[v]

            hi = mid
            while True:
                lo = max(left, head[order[hi]])
                l = lo
                r = hi + 1
                while l < r:
                    i = (l + r) >> 1
                    count = size[order[i]]
                    end = i + count
                    for v in cuts:
                        if i < pos[v] < end:
                            count -= size[v]
                    if count * 2 > total or (
                        count * 2 == total and i <= entry < end
                    ):
                        l = i + 1
                    else:
                        r = i
                if l > lo:
                    break
                hi = pos[up[order[lo]]]

            c = order[l - 1]
            parent[c] = prev
            if prev < 0:
                self.root = c
                depth[c] = 0
            else:
                depth[c] = depth[prev] + 1

            a = 0
            while a < len(cuts) and pos[cuts[a]] < pos[c]:
                a += 1
            b = a
            j = pos[c] + 1
            end = pos[c] + size[c]
            while j < end:
                v = order[j]
                j += size[v]
                if b < len(cuts) and cuts[b] == v:
                    b += 1
                elif size[v] == 1:
                    parent[v] = c
                    depth[v] = depth[c] + 1
                else:
                    k = b
                    while b < len(cuts) and pos[cuts[b]] < j:
                        b += 1
                    tasks.append((v, c, cuts[k:b]))
            if c != top:
                cuts[a:b] = [c]
                tasks.append((top, c, cuts))

    def size(self) -> int:
        """Return the number of vertices.

        Constraints:
            None.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self.n

    def centroid_parent(self, v: int) -> int:
        """Return v's parent in the centroid tree.

        Return -1 if v is the centroid-tree root.

        Constraints:
            0 <= v < n, after build.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self.parent[v]

    def centroid_depth(self, v: int) -> int:
        """Return v's depth in the centroid tree.

        Constraints:
            0 <= v < n, after build.

        Time:
            O(1).

        Space:
            O(1).
        """
        return self.depth[v]

    def centroid_ancestors(self, v: int) -> list[int]:
        """Return centroid ancestors from v to the root.

        The result includes v itself.

        Constraints:
            0 <= v < n, after build.

        Time:
            O(log N).

        Space:
            O(log N).
        """
        parent = self.parent
        result = []
        while v >= 0:
            result.append(v)
            v = parent[v]
        return result
