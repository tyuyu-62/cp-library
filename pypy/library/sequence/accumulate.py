# Library: https://github.com/tyuyu-62/cp-library
def acc(seq:list[int]) -> list[int]:
    """Return a new list whose element i is sum(seq[:i + 1]), without a leading zero. The
    input seq is unchanged and an empty input returns [].

    Constraints:
        seq is a list of numbers supporting addition.

    Time:
        O(N), where N = len(seq).

    Space:
        O(N), including the returned list.
    """
    res = seq[:]
    if not res:
        return res
    total = res[0]
    n = len(seq)
    i = 1
    while i + 3 < n:
        total = res[i] + total
        res[i] = total
        total = res[i + 1] + total
        res[i + 1] = total
        total = res[i + 2] + total
        res[i + 2] = total
        total = res[i + 3] + total
        res[i + 3] = total
        i += 4
    while i < n:
        total = res[i] + total
        res[i] = total
        i += 1
    return res
