# Library: https://github.com/tyuyu-62/cp-library
from math import gcd, lcm, isqrt
import io, os, sys
input = io.BytesIO(os.read(0, os.fstat(0).st_size)).readline
def II(): return int(input())
def MI(): return map(int, input().split())
def LI(dec=0): return [int(x) - dec for x in input().split()]
def SI(): return input()
def LS():
    """Return the tokens of the next line.
    Constraints: One line of length n.
    Time: O(n).
    Space: O(n).
    """
    return input().split()
_buf = []
def print(*args, sep=" "):
    """Append one line of arguments separated by sep to the output buffer.
    Constraints: sep is a string.
    Time: O(len(args) + line length), excluding string conversions.
    Space: O(len(args) + line length).
    """
    if len(args) == 1:
        _buf.append(str(args[0]))
    elif len(args) == 2:
        _buf.append(str(args[0]) + sep + str(args[1]))
    elif len(args) == 3:
        _buf.append(str(args[0]) + sep + str(args[1]) + sep + str(args[2]))
    else:
        _buf.append(sep.join(map(str, args)))

def solve():
    return

if __name__ == "__main__":
    solve()
    sys.stdout.write("\n".join(_buf) + "\n")
