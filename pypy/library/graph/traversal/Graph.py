# Library: https://github.com/tyuyu-62/cp-library
class Graph:
    """Weighted directed and undirected graph in CSR format.

    ``add_edge`` adds an undirected edge and ``add_arc`` adds a
    directed edge. Both return an edge ID assigned in insertion order.
    Call ``build`` before reading the CSR arrays.
    After ``build``, ``graph[u]`` returns a generator of destinations from
    vertex ``u``.

    Args:
        N: Number of vertices.

    Attributes:
        start: CSR offsets of length N + 1.
        to: Destination vertices in CSR order.
        weight: Arc weights in CSR order.
        edge_id: Original edge IDs in CSR order.
        edge_from: First endpoint or source by edge ID.
        edge_to: Second endpoint or destination by edge ID.
        edge_weight: Weight by edge ID.

    Constraints:
        0 <= N < 2^32.
        All edges and arcs are added before build.

    Time:
        O(N + M) construction and build.

    Space:
        O(N + M).
    """

    __slots__ = (
        "N",
        "start",
        "to",
        "weight",
        "edge_id",
        "edge_from",
        "edge_to",
        "edge_weight",
        "_undirected",
        "_built",
    )

    def __init__(self, N: int) -> None:
        """Initialize an empty N-vertex graph.

        Constraints:
            0 <= N < 2^32.

        Time:
            O(N).

        Space:
            O(N).
        """
        self.N = N
        self.start = [0] * (N + 1)
        self.to = []
        self.weight = []
        self.edge_id = []
        self.edge_from = []
        self.edge_to = []
        self.edge_weight = []
        self._undirected = []
        self._built = False

    def add_edge(self, u: int, v: int, weight=1) -> int:
        """Add an undirected weighted edge and return its edge ID.

        Constraints:
            Both endpoints are in [0, N). Add all edges before build().

        Time:
            Amortized O(1).

        Space:
            O(1) additional space per edge.
        """
        edge_id = len(self.edge_from)
        self.edge_from.append(u)
        self.edge_to.append(v)
        self.edge_weight.append(weight)
        self._undirected.append(edge_id)
        start = self.start
        start[u + 1] += 1
        start[v + 1] += 1
        return edge_id

    def add_arc(self, from_: int, to: int, weight=1) -> int:
        """Add a directed weighted edge and return its edge ID.

        Constraints:
            Both endpoints are in [0, N). Add all edges before build().

        Time:
            Amortized O(1).

        Space:
            O(1) additional space per edge.
        """
        edge_id = len(self.edge_from)
        self.edge_from.append(from_)
        self.edge_to.append(to)
        self.edge_weight.append(weight)
        self.start[from_ + 1] += 1
        return edge_id

    def build(self) -> None:
        """Build the CSR representation.

        Calling build again after completion does nothing.

        Constraints:
            All edges and arcs have been added.

        Time:
            O(N + M).

        Space:
            O(N + M).
        """
        if self._built:
            return
        N = self.N
        start = self.start
        total = 0
        for v in range(N):
            total += start[v + 1]
            start[v] = total
        start[N] = total
        to = [0] * total
        weight = [0] * total
        edge_id = [0] * total
        sources = self.edge_from
        targets = self.edge_to
        weights = self.edge_weight
        undirected = self._undirected
        k = len(undirected) - 1
        for i in range(len(sources) - 1, -1, -1):
            u = sources[i]
            v = targets[i]
            w = weights[i]
            j = start[u] - 1
            start[u] = j
            to[j] = v
            weight[j] = w
            edge_id[j] = i
            if k >= 0 and undirected[k] == i:
                k -= 1
                j = start[v] - 1
                start[v] = j
                to[j] = u
                weight[j] = w
                edge_id[j] = i
        self.to = to
        self.weight = weight
        self.edge_id = edge_id
        self._undirected = []
        self._built = True

    def __getitem__(self, u: int):
        """Return a generator of destinations from vertex ``u``.

        The graph must be built before iterating over the returned generator.

        Time:
            O(1), excluding iteration.

        Space:
            O(1), excluding the returned generator.
        """
        start = self.start
        to = self.to
        i = start[u]
        end = start[u + 1]
        while i < end:
            yield to[i]
            i += 1

    def size(self) -> int:
        """Return the number of vertices.

        Time:
            O(1).
        """
        return self.N

    def edge_count(self) -> int:
        """Return the number of added edges and arcs.

        Time:
            O(1).
        """
        return len(self.edge_from)

    def arc_count(self) -> int:
        """Return the number of directed arcs in CSR.

        An undirected edge contributes two arcs.

        Constraints:
            Available before and after build().

        Time:
            O(1).

        Space:
            O(1).
        """
        if self._built:
            return len(self.to)
        return len(self.edge_from) + len(self._undirected)

    def __str__(self) -> str:
        """Return the graph size and edge count.

        Time:
            O(1).
        """
        return (
            f"Graph(N={self.N}, "
            f"edges={len(self.edge_from)}, "
            f"arcs={self.arc_count()})"
        )
