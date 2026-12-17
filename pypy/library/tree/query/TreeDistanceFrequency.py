# Library: https://github.com/tyuyu-62/cp-library
"""Distance-frequency table for an unweighted tree."""


def _square_convolution(values: list[int]) -> list[int]:
    length = len(values)
    if length <= 64:
        result = [0] * (length * 2 - 1)
        for i in range(length):
            value = values[i]
            result[i << 1] += value * value
            for j in range(i):
                result[i + j] += value * values[j] << 1
        return result
    differences = []
    previous = 0
    for i in range(length):
        value = values[i]
        if value != previous:
            differences.append((i, value - previous))
            previous = value
            if len(differences) ** 2 > length:
                break
    else:
        if previous:
            differences.append((length, -previous))
    if len(differences) ** 2 <= length:
        result = [0] * (length * 2 - 1)
        for i in range(len(differences)):
            index, value = differences[i]
            if index * 2 < len(result):
                result[index * 2] += value * value
            for j in range(i):
                other, coefficient = differences[j]
                if index + other < len(result):
                    result[index + other] += value * coefficient * 2
        first = 0
        second = 0
        for i in range(len(result)):
            first += result[i]
            second += first
            result[i] = second
        return result
    byte_width = ((sum(values) * max(values)).bit_length() + 7) >> 3
    encoded = int.from_bytes(
        b"".join(
            value.to_bytes(byte_width, "little")
            for value in values
        ),
        "little",
    )
    size = (length * 2 - 1) * byte_width
    product = (encoded * encoded).to_bytes(size, "little")
    return [
        int.from_bytes(product[i : i + byte_width], "little")
        for i in range(0, size, byte_width)
    ]


def _tree_distance_frequency_fast(
    adjacency: list[list[int]],
) -> list[int]:
    n = len(adjacency)
    result = [0] * n
    if not n:
        return result
    if max(map(len, adjacency)) <= 2:
        for i in range(1, n):
            result[i] = n - i
        return result
    removed = bytearray(n)
    parent = [-1] * n
    sizes = [1] * n
    queue = [0] * n
    end = 1
    for i in range(n):
        u = queue[i]
        for v in adjacency[u]:
            if v != parent[u]:
                parent[v] = u
                queue[end] = v
                end += 1
    tasks = [(0, n)]
    while tasks:
        left, right = tasks.pop()
        half = (right - left + 1) >> 1
        for i in range(right - 1, left - 1, -1):
            u = queue[i]
            if sizes[u] >= half:
                centroid = u
                break
            sizes[parent[u]] += sizes[u]
        removed[centroid] = 1
        total = [0]
        inside = [0]
        end = left
        for start in adjacency[centroid]:
            if removed[start]:
                continue
            if len(adjacency[start]) == 1:
                total[0] += 1
                inside[0] += 1
                continue
            begin = front = end
            queue[end] = start
            end += 1
            parent[start] = centroid
            freq = []
            path = True
            while front < end:
                stop = end
                freq.append(stop - front)
                for i in range(front, stop):
                    u = queue[i]
                    sizes[u] = 1
                    p = parent[u]
                    before = end
                    for v in adjacency[u]:
                        if v != p and not removed[v]:
                            parent[v] = u
                            queue[end] = v
                            end += 1
                    if end - before + (u != start) > 2:
                        path = False
                front = stop
            if path:
                count = end - begin
                for i in range(1, count):
                    result[i] += count - i
            else:
                tasks.append((begin, end))
            if len(total) < len(freq):
                total.extend([0] * (len(freq) - len(total)))
                inside.extend([0] * ((len(freq) << 1) - 1 - len(inside)))
            for i in range(len(freq)):
                total[i] += freq[i]
            pairs = _square_convolution(freq)
            for i in range(len(pairs)):
                inside[i] += pairs[i]
        for i in range(len(total)):
            result[i + 1] += total[i]
        pairs = _square_convolution(total)
        for i in range(min(n - 2, len(pairs))):
            result[i + 2] += (pairs[i] - inside[i]) >> 1
    return result


def tree_distance_frequency(n: int, edges) -> list[int]:
    """Return a length-n list of pair counts by distance in the unweighted tree.
    Each entry d counts pairs u < v at distance d. The iterable edges supplies
    undirected vertex pairs.

    Constraints:
        n >= 0. The vertices are numbered from 0 to n - 1.

    Time:
        O(N^2) for N <= 192. Otherwise the time is
        O(N log N + M(N log N) log N) bit operations, where M(B) is the cost
        of multiplying B-bit integers.

    Space:
        O(N log N) bits in addition to the adjacency list.
    """
    adjacency = [[] for _ in range(n)]
    for first, second in edges:
        adjacency[first].append(second)
        adjacency[second].append(first)
    if n > 192:
        return _tree_distance_frequency_fast(adjacency)
    result = [0] * n
    for start in range(n):
        distance = [-1] * n
        distance[start] = 0
        queue = [start]
        for vertex in queue:
            for neighbor in adjacency[vertex]:
                if distance[neighbor] == -1:
                    distance[neighbor] = distance[vertex] + 1
                    queue.append(neighbor)
        for vertex in range(start + 1, n):
            result[distance[vertex]] += 1
    return result
