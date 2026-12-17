# Library: https://github.com/tyuyu-62/cp-library
def rooted_tree_topological_order(parent, c, d) -> tuple[int, list[int]]:
    """Return the minimum weighted inversion cost and one optimal parent-first order.
    For each pair of vertices u before v in the order, the cost includes d[u] * c[v].
    The root is vertex 0.

    Constraints:
        parent[0] = -1 for nonempty input, and 0 <= parent[v] < v otherwise.
        c and d are nonnegative weights of the same length N as parent.

    Time:
        O(N log N).

    Space:
        O(N).
    """
    n = len(parent)
    if n == 0:
        return 0, []
    for v in range(1, n):
        if parent[v] != v - 1:
            break
    else:
        cost = total = 0
        for i in range(n):
            cost += c[i] * total
            total += d[i]
        return cost, list(range(n))

    size = 1 << (n - 1).bit_length()
    tree = [-1] * (size << 1)
    tree[size + 1:size + n] = range(1, n)
    a = list(c)
    b = list(d)

    def best(left, right):
        if left < 0:
            return right
        if right < 0:
            return left
        if not a[left] and not b[left]:
            return right
        if not a[right] and not b[right]:
            return left
        return left if a[left] * b[right] > b[left] * a[right] else right

    for i in range(size - 1, 0, -1):
        tree[i] = best(tree[i << 1], tree[i << 1 | 1])
    leader = list(range(n))
    tail = list(range(n))
    successor = [-1] * n
    cost = 0
    for _ in range(n - 1):
        v = tree[1]
        p = parent[v]
        while leader[p] != p:
            leader[p] = leader[leader[p]]
            p = leader[p]
        leader[v] = p
        cost += b[p] * a[v]
        a[p] += a[v]
        b[p] += b[v]
        successor[tail[p]] = v
        tail[p] = tail[v]
        i = size + v
        tree[i] = -1
        i >>= 1
        while i:
            tree[i] = best(tree[i << 1], tree[i << 1 | 1])
            i >>= 1
        if p:
            i = (size + p) >> 1
            while i:
                winner = best(tree[i << 1], tree[i << 1 | 1])
                if winner != p and winner == tree[i]:
                    break
                tree[i] = winner
                i >>= 1
    result = [0] * n
    for i in range(1, n):
        result[i] = successor[result[i - 1]]
    return cost, result
