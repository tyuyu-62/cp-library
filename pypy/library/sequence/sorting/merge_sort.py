# Library: https://github.com/tyuyu-62/cp-library
def merge_sort(A: list, f):
    """Return a stably sorted copy of A using comparator f(x, y). The comparator returns a
    negative, zero, or positive value when x precedes, equals, or follows y; A is
    unchanged.

    Constraints:
        f defines a consistent total ordering.

    Time:
        O(N log N) comparator calls, where N = len(A).

    Space:
        O(N), excluding comparator workspace.
    """
    A = A[:]
    n = len(A)
    if n < 2:
        return A
    work = [A[0]] * (n >> 1)
    for l in range(0, n, 16):
        for i in range(l + 1, min(n, l + 16)):
            value = A[i]
            while i > l and f(A[i - 1], value) > 0:
                A[i] = A[i - 1]
                i -= 1
            A[i] = value
    width = 16
    while width < n:
        for l in range(0, n - width, width << 1):
            m = l + width
            if f(A[m - 1], A[m]) <= 0:
                continue
            r = min(m + width, n)
            count = r - m
            for j in range(count):
                work[j] = A[m + j]
            i, j, k = m - 1, count - 1, r - 1
            while i >= l and j >= 0:
                if f(A[i], work[j]) > 0:
                    A[k] = A[i]
                    i -= 1
                else:
                    A[k] = work[j]
                    j -= 1
                k -= 1
            while j >= 0:
                A[k] = work[j]
                j -= 1
                k -= 1
        width <<= 1
    return A
