# Library: https://github.com/tyuyu-62/cp-library
from math import gcd, lcm, isqrt
from collections import deque, defaultdict
from itertools import permutations, product
from bisect import bisect_left, bisect_right
from heapq import heappush, heappop
from random import randint, shuffle
from time import perf_counter as pc
def II(): return int(input())
def LI(dec=0): return [int(x) - dec for x in input().split()]
def SI(): return input()
def LS():
    """Return the tokens of the next line.
    Constraints: One line of length n.
    Time: O(n).
    Space: O(n).
    """
    return input().split()
mod = 998244353
inf = 2002002002002002002

import sys
sys.setrecursionlimit(10 ** 6)
input = lambda: sys.stdin.readline().rstrip()
def print(*args, sep=" "):
    """Write one line of arguments separated by sep and flush stdout.
    Constraints: sep is a string.
    Time: O(len(args) + line length), excluding string conversions and I/O.
    Space: O(len(args) + line length).
    """
    if len(args) == 1:
        line = str(args[0])
    elif len(args) == 2:
        line = str(args[0]) + sep + str(args[1])
    elif len(args) == 3:
        line = str(args[0]) + sep + str(args[1]) + sep + str(args[2])
    else:
        line = sep.join(map(str, args))
    sys.stdout.write(line + "\n")
    sys.stdout.flush()
def debug(*args):
    if DEBUG:
        sys.stderr.write(" ".join(map(str, args)) + "\n")
        sys.stderr.flush()
DEBUG = True


def solve():
    return

def judge():
    return


if __name__ == "__main__":
    T = 1
    for _ in range(T):
        solve()
