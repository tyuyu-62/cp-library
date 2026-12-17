# Library: https://github.com/tyuyu-62/cp-library
from math import cos, pi, sin


class _CooleyTukey:
    __slots__ = ("roots",)

    def __init__(self) -> None:
        self.roots: list[float] = []

    def _set_roots(self, k: int) -> None:
        size = 1 << k
        if len(self.roots) >= size:
            return
        angle = 2 * pi / size
        roots = [0.0] * size
        index = 0
        for i in range(0, size, 4):
            real = cos(index * angle)
            imag = sin(index * angle)
            roots[i] = real
            roots[i + 1] = imag
            roots[i + 2] = -imag
            roots[i + 3] = real
            bit = size >> 3
            while index & bit:
                index ^= bit
                bit >>= 1
            index |= bit
        self.roots = roots

    def _fft(self, a: list[float], k: int) -> None:
        if k & 1:
            v = 1 << k
            for j in range(v):
                x = a[j]
                y = a[j + v]
                a[j] = x + y
                a[j + v] = x - y
        roots = self.roots
        u = 1 << (k & 1)
        v = 1 << (k - 2 - (k & 1))
        while v > 1:
            for jh in range(u):
                j0 = jh * v * 8
                j1 = j0 + 2 * v
                j2 = j0 + 4 * v
                j3 = j0 + 6 * v
                w1r = roots[jh << 1]
                w1i = roots[jh << 1 | 1]
                w2r = roots[jh << 2]
                w2i = roots[jh << 2 | 1]
                w3r = w1r * w2r - w1i * w2i
                w3i = w1r * w2i + w1i * w2r
                for j in range(0, 2 * v, 2):
                    t0r = a[j0 + j]
                    t0i = a[j0 + j + 1]
                    xr = a[j1 + j]
                    xi = a[j1 + j + 1]
                    t1r = xr * w2r - xi * w2i
                    t1i = xr * w2i + xi * w2r
                    xr = a[j2 + j]
                    xi = a[j2 + j + 1]
                    t2r = xr * w1r - xi * w1i
                    t2i = xr * w1i + xi * w1r
                    xr = a[j3 + j]
                    xi = a[j3 + j + 1]
                    t3r = xr * w3r - xi * w3i
                    t3i = xr * w3i + xi * w3r
                    a[j0 + j] = t0r + t2r + t1r + t3r
                    a[j0 + j + 1] = t0i + t2i + t1i + t3i
                    a[j1 + j] = t0r + t2r - t1r - t3r
                    a[j1 + j + 1] = t0i + t2i - t1i - t3i
                    a[j2 + j] = t0r - t2r + t3i - t1i
                    a[j2 + j + 1] = t0i - t2i + t1r - t3r
                    a[j3 + j] = t0r - t2r - t3i + t1i
                    a[j3 + j + 1] = t0i - t2i - t1r + t3r
            u <<= 2
            v >>= 2
        for jh in range(u):
            j0 = jh * 8
            j1 = j0 + 2
            j2 = j0 + 4
            j3 = j0 + 6
            w1r = roots[jh << 1]
            w1i = roots[jh << 1 | 1]
            w2r = roots[jh << 2]
            w2i = roots[jh << 2 | 1]
            w3r = w1r * w2r - w1i * w2i
            w3i = w1r * w2i + w1i * w2r
            t0r = a[j0]
            t0i = a[j0 + 1]
            xr = a[j1]
            xi = a[j1 + 1]
            t1r = xr * w2r - xi * w2i
            t1i = xr * w2i + xi * w2r
            xr = a[j2]
            xi = a[j2 + 1]
            t2r = xr * w1r - xi * w1i
            t2i = xr * w1i + xi * w1r
            xr = a[j3]
            xi = a[j3 + 1]
            t3r = xr * w3r - xi * w3i
            t3i = xr * w3i + xi * w3r
            a[j0] = t0r + t2r + t1r + t3r
            a[j0 + 1] = t0i + t2i + t1i + t3i
            a[j1] = t0r + t2r - t1r - t3r
            a[j1 + 1] = t0i + t2i - t1i - t3i
            a[j2] = t0r - t2r + t3i - t1i
            a[j2 + 1] = t0i - t2i + t1r - t3r
            a[j3] = t0r - t2r - t3i + t1i
            a[j3 + 1] = t0i - t2i - t1r + t3r

    def _ifft(self, a: list[float], k: int) -> None:
        roots = self.roots
        u = 1 << (k - 2)
        for jh in range(u):
            j0 = jh * 8
            j1 = j0 + 2
            j2 = j0 + 4
            j3 = j0 + 6
            w1r = roots[jh << 1]
            w1i = -roots[jh << 1 | 1]
            w2r = roots[jh << 2]
            w2i = -roots[jh << 2 | 1]
            w3r = w1r * w2r - w1i * w2i
            w3i = w1r * w2i + w1i * w2r
            t0r = a[j0]
            t0i = a[j0 + 1]
            t1r = a[j1]
            t1i = a[j1 + 1]
            t2r = a[j2]
            t2i = a[j2 + 1]
            t3r = a[j3]
            t3i = a[j3 + 1]
            a[j0] = t0r + t1r + t2r + t3r
            a[j0 + 1] = t0i + t1i + t2i + t3i
            xr = t0r - t1r + t2i - t3i
            xi = t0i - t1i + t3r - t2r
            a[j1] = xr * w2r - xi * w2i
            a[j1 + 1] = xr * w2i + xi * w2r
            xr = t0r + t1r - t2r - t3r
            xi = t0i + t1i - t2i - t3i
            a[j2] = xr * w1r - xi * w1i
            a[j2 + 1] = xr * w1i + xi * w1r
            xr = t0r - t1r - t2i + t3i
            xi = t0i - t1i - t3r + t2r
            a[j3] = xr * w3r - xi * w3i
            a[j3 + 1] = xr * w3i + xi * w3r
        u >>= 2
        v = 4
        while u:
            for jh in range(u):
                j0 = jh * v * 8
                j1 = j0 + 2 * v
                j2 = j0 + 4 * v
                j3 = j0 + 6 * v
                w1r = roots[jh << 1]
                w1i = -roots[jh << 1 | 1]
                w2r = roots[jh << 2]
                w2i = -roots[jh << 2 | 1]
                w3r = w1r * w2r - w1i * w2i
                w3i = w1r * w2i + w1i * w2r
                for j in range(0, 2 * v, 2):
                    t0r = a[j0 + j]
                    t0i = a[j0 + j + 1]
                    t1r = a[j1 + j]
                    t1i = a[j1 + j + 1]
                    t2r = a[j2 + j]
                    t2i = a[j2 + j + 1]
                    t3r = a[j3 + j]
                    t3i = a[j3 + j + 1]
                    a[j0 + j] = t0r + t1r + t2r + t3r
                    a[j0 + j + 1] = t0i + t1i + t2i + t3i
                    xr = t0r - t1r + t2i - t3i
                    xi = t0i - t1i + t3r - t2r
                    a[j1 + j] = xr * w2r - xi * w2i
                    a[j1 + j + 1] = xr * w2i + xi * w2r
                    xr = t0r + t1r - t2r - t3r
                    xi = t0i + t1i - t2i - t3i
                    a[j2 + j] = xr * w1r - xi * w1i
                    a[j2 + j + 1] = xr * w1i + xi * w1r
                    xr = t0r - t1r - t2i + t3i
                    xi = t0i - t1i - t3r + t2r
                    a[j3 + j] = xr * w3r - xi * w3i
                    a[j3 + j + 1] = xr * w3i + xi * w3r
            u >>= 2
            v <<= 2
        if k & 1:
            u = 1 << k
            for j in range(u):
                x = a[j]
                y = a[j + u]
                a[j] = x + y
                a[j + u] = x - y

    def _pack(self, a, start, count, mod, k):
        packed = [0.0] * (2 << k)
        half = mod >> 1
        for i in range(count):
            v = a[start + i]
            v -= (v > half) * mod
            high = (v + 16384) >> 15
            packed[2 * i] = float(v - (high << 15))
            packed[2 * i + 1] = float(high)
        self._fft(packed, k)
        return packed

    def _multiply(self, x, y, z, k):
        for i in (0, 2):
            a, b = x[i] * 4.0, x[i + 1] * 4.0
            c, d = y[i], y[i + 1]
            y[i] = a * c
            y[i + 1] = b * d
            z[i] = a * d
            z[i + 1] = b * c
        width = 4
        while width < 2 << k:
            for i in range(width, width + (width >> 1), 2):
                j = 3 * width - i - 2
                alr = x[i] + x[j]
                ali = x[i + 1] - x[j + 1]
                ahr = x[i + 1] + x[j + 1]
                ahi = x[j] - x[i]
                blr = y[i] + y[j]
                bli = y[i + 1] - y[j + 1]
                bhr = y[i + 1] + y[j + 1]
                bhi = y[j] - y[i]
                x1r = alr * blr - ali * bli
                x1i = alr * bli + ali * blr
                x2r = ahr * bhr - ahi * bhi
                x2i = ahr * bhi + ahi * bhr
                x3r = alr * bhr - ali * bhi
                x3i = alr * bhi + ali * bhr
                x4r = ahr * blr - ahi * bli
                x4i = ahr * bli + ahi * blr
                y[i] = x1r - x2i
                y[i + 1] = x1i + x2r
                y[j] = x1r + x2i
                y[j + 1] = x2r - x1i
                z[i] = x3r - x4i
                z[i + 1] = x3i + x4r
                z[j] = x3r + x4i
                z[j + 1] = x4r - x3i
            width <<= 1
        self._ifft(y, k)
        self._ifft(z, k)

    def convolution(
        self,
        a: list[int],
        b: list[int],
        mod: int,
    ) -> list[int]:
        n = len(a)
        m = len(b)
        if not n or not m:
            return []
        if n > m:
            a, b = b, a
            n, m = m, n
        if mod == 1:
            return [0] * (n + m - 1)
        if n == 1:
            return [a[0] * v % mod for v in b]
        result_size = n + m - 1
        if n <= 40:
            result = [0] * result_size
            chunk = 7 if mod <= 1 << 30 else 1
            for i in range(n):
                x = a[i]
                if i & chunk:
                    for j in range(m):
                        result[i + j] += x * b[j]
                else:
                    for j in range(m):
                        result[i + j] = (result[i + j] + x * b[j]) % mod
            for i in range(result_size):
                result[i] %= mod
            return result
        k = (result_size - 1).bit_length()
        if m >= max(4096, n << 4):
            k = (n - 1).bit_length() + 3
        elif result_size == (1 << (k - 1)) + 1:
            k -= 1
        size = 1 << k
        self._set_roots(k)
        x = self._pack(a, 0, n, mod, k)
        step = size - n + 1
        wrapped = result_size == size + 1
        if wrapped:
            step = m
        bias = 3 << 51
        rounding = float(bias)
        inverse = 0.25 / size
        result = [0] * result_size
        for start in range(0, m, step):
            count = min(m - start, step)
            y = x if a is b else self._pack(b, start, count, mod, k)
            z = x if step >= m and x is not y else [0.0] * (size << 1)
            self._multiply(x, y, z, k)
            for i in range(min(size, n + count - 1)):
                j = i << 1
                lo = int(y[j] * inverse + rounding) - bias
                mid = int(z[j] * inverse + rounding) - bias
                mid += int(z[j + 1] * inverse + rounding) - bias
                hi = int(y[j + 1] * inverse + rounding) - bias
                result[start + i] = (result[start + i] + lo + (mid << 15) + (hi % mod << 30)) % mod
        if wrapped:
            result[-1] = a[-1] * b[-1] % mod
            result[0] = (result[0] - result[-1]) % mod
        return result


_COOLEY_TUKEY = _CooleyTukey()


def convolution(
    a: list[int],
    b: list[int],
    mod: int,
) -> list[int]:
    """a and b are coefficient lists in increasing degree order, and mod is the coefficient
    modulus. Return a new list of length len(a)+len(b)-1 with c[k]=sum(a[i]*b[k-i]) over
    valid indices modulo mod. If either input is empty, return [].

    Constraints: N=len(a), M=len(b); 1<=mod<=1.1*10^9; coefficients in [0,mod); max(N,M)<=500000.
    Time: O(N*M) if min(N,M)<=40; otherwise O((N+M) log(N+M)).
    Space: O(N+M).
    """
    return _COOLEY_TUKEY.convolution(a, b, mod)
