# Library: https://github.com/tyuyu-62/cp-library
def binary_search(ok: int, ng: int, check):
    """Return the last integer on the true side of the boundary between ok and ng for
    predicate check. The two sentinels may be in either order and are never evaluated.

    Constraints:
        ok and ng are distinct integers; check(ok) is true and check(ng) is false.
        check is monotone between the sentinels.

    Time:
        O(log(abs(ok - ng))) predicate calls.

    Space:
        O(1) auxiliary space, excluding check.
    """
    if ok < ng:
        while ok + 1 < ng:
            mid = (ok + ng) >> 1
            if check(mid):
                ok = mid
            else:
                ng = mid
    else:
        while ng + 1 < ok:
            mid = (ok + ng) >> 1
            if check(mid):
                ok = mid
            else:
                ng = mid
    return ok
