# Library: https://github.com/tyuyu-62/cp-library
MOD = 998244353
IMAG = 911660635
IIMAG = 86583718
RATE2 = (
    0, 911660635, 509520358, 369330050, 332049552,
    983190778, 123842337, 238493703, 975955924,
    603855026, 856644456, 131300601, 842657263,
    730768835, 942482514, 806263778, 151565301,
    510815449, 503497456, 743006876, 741047443,
    56250497, 867605899, 0,
)
IRATE2 = (
    0, 86583718, 372528824, 373294451, 645684063,
    112220581, 692852209, 155456985, 797128860,
    90816748, 860285882, 927414960, 354738543,
    109331171, 293255632, 535113200, 308540755,
    121186627, 608385704, 438932459, 359477183,
    824071951, 103369235, 0,
)
RATE3 = (
    0, 372528824, 337190230, 454590761, 816400692,
    578227951, 180142363, 83780245, 6597683,
    70046822, 623238099, 183021267, 402682409,
    631680428, 344509872, 689220186, 365017329,
    774342554, 729444058, 102986190, 128751033,
    395565204, 0,
)
IRATE3 = (
    0, 509520358, 929031873, 170256584, 839780419,
    282974284, 395914482, 444904435, 72135471,
    638914820, 66769500, 771127074, 985925487,
    262319669, 262341272, 625870173, 768022760,
    859816005, 914661783, 430819711, 272774365,
    530924681, 0,
)


_PRODUCT_RATE = (
    0, 998244352, 86583718, 488723995, 628914303, 666194801,
    15053575, 874402016, 759750650, 22288429, 394389327,
    141599897, 866943752, 155587090, 267475518, 55761839,
    191980575, 846679052, 487428904, 494746897, 255237477,
    257196910, 0,
)


def _butterfly(values: list[int]) -> None:
    n = len(values)
    height = (n - 1).bit_length()
    level = 0
    while level < height - 2:
        if height - level == 3:
            width = 1 << (height - level - 1)
            rotation = 1
            block = 0
            while block < 1 << level:
                offset = block << (height - level)
                i = 0
                while i < width:
                    left = values[offset + i]
                    right = (
                        values[offset + i + width] * rotation
                    )
                    values[offset + i] = (
                        left + right
                    ) % MOD
                    values[offset + i + width] = (
                        left - right
                    ) % MOD
                    i += 1
                rotation = (
                    rotation
                    * RATE2[(~block & -~block).bit_length()]
                    % MOD
                )
                block += 1
            level += 1
        else:
            width = 1 << (height - level - 2)
            rotation = 1
            block = 0
            while block < 1 << level:
                rotation2 = rotation * rotation % MOD
                rotation3 = rotation2 * rotation % MOD
                offset = block << (height - level)
                i = 0
                while i < width:
                    value0 = values[offset + i]
                    value1 = (
                        values[offset + i + width] * rotation
                    )
                    value2 = (
                        values[offset + i + width * 2]
                        * rotation2
                    )
                    value3 = (
                        values[offset + i + width * 3]
                        * rotation3
                    )
                    middle = (value1 - value3) % MOD * IMAG
                    values[offset + i] = (
                        value0 + value2 + value1 + value3
                    ) % MOD
                    values[offset + i + width] = (
                        value0 + value2 - value1 - value3
                    ) % MOD
                    values[offset + i + width * 2] = (
                        value0 - value2 + middle
                    ) % MOD
                    values[offset + i + width * 3] = (
                        value0 - value2 - middle
                    ) % MOD
                    i += 1
                rotation = (
                    rotation
                    * RATE3[(~block & -~block).bit_length()]
                    % MOD
                )
                block += 1
            level += 2


def _butterfly_inv(values: list[int]) -> None:
    n = len(values)
    height = (n - 1).bit_length()
    level = height - 2
    while level:
        if level == 1:
            width = 1 << (height - level)
            rotation = 1
            block = 0
            while block < 1 << (level - 1):
                offset = block << (height - level + 1)
                i = 0
                while i < width:
                    left = values[offset + i]
                    right = values[offset + i + width]
                    values[offset + i] = (
                        left + right
                    ) % MOD
                    values[offset + i + width] = (
                        (left - right) * rotation
                    ) % MOD
                    i += 1
                rotation = (
                    rotation
                    * IRATE2[(~block & -~block).bit_length()]
                    % MOD
                )
                block += 1
            level -= 1
        else:
            width = 1 << (height - level)
            rotation = 1
            block = 0
            while block < 1 << (level - 2):
                rotation2 = rotation * rotation % MOD
                rotation3 = rotation2 * rotation % MOD
                offset = block << (height - level + 2)
                i = 0
                while i < width:
                    value0 = values[offset + i]
                    value1 = values[offset + i + width]
                    value2 = values[offset + i + width * 2]
                    value3 = values[offset + i + width * 3]
                    middle = (
                        (value2 - value3) * IIMAG % MOD
                    )
                    values[offset + i] = (
                        value0 + value1 + value2 + value3
                    ) % MOD
                    values[offset + i + width] = (
                        (value0 - value1 + middle)
                        * rotation
                    ) % MOD
                    values[offset + i + width * 2] = (
                        (value0 + value1 - value2 - value3)
                        * rotation2
                    ) % MOD
                    values[offset + i + width * 3] = (
                        (value0 - value1 - middle)
                        * rotation3
                    ) % MOD
                    i += 1
                rotation = (
                    rotation
                    * IRATE3[(~block & -~block).bit_length()]
                    % MOD
                )
                block += 1
            level -= 2


def _multiply_blocks(x, y):
    root = 1
    for block, i in enumerate(range(0, len(x), 4)):
        a0 = x[i]
        a1 = x[i + 1]
        a2 = x[i + 2]
        a3 = x[i + 3]
        b0 = y[i]
        b1 = y[i + 1]
        b2 = y[i + 2]
        b3 = y[i + 3]
        x[i] = (a0 * b0 + root * ((a1 * b3 + a2 * b2 + a3 * b1) % MOD)) % MOD
        x[i + 1] = (a0 * b1 + a1 * b0 + root * ((a2 * b3 + a3 * b2) % MOD)) % MOD
        x[i + 2] = (a0 * b2 + a1 * b1 + a2 * b0 + root * (a3 * b3 % MOD)) % MOD
        x[i + 3] = (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) % MOD
        root = root * _PRODUCT_RATE[(~block & -~block).bit_length()] % MOD


def _product(x, y, size):
    x.extend([0] * (size - len(x)))
    y.extend([0] * (size - len(y)))
    _butterfly(x)
    _butterfly(y)
    _multiply_blocks(x, y)
    return x


def wildcard_matching(text: str, pattern: str) -> list[int]:
    """Return 1 at each matching start in text and 0 elsewhere.
    A star in either string matches one character. An empty pattern matches all
    len(text) + 1 boundaries, and a longer pattern gives an empty list.

    Constraints:
        text and pattern are strings. A star is written as "*".
        The required power-of-two convolution length is at most 2^23.

    Time:
        O((N + M) log(N + M + 2)) for strings of lengths N and M.

    Space:
        O(N + M).
    """
    n, m = len(text), len(pattern)
    count = n - m + 1
    if count <= 0:
        return []
    if not m or pattern.count("*") == m or text.count("*") == n:
        return [1] * count
    if count <= 8 or m <= 8 or count * m <= 4096:
        answer = [1] * count
        for start in range(count):
            for j in range(m):
                a = text[start + j]
                b = pattern[j]
                if a != b and a != "*" and b != "*":
                    answer[start] = 0
                    break
        return answer

    candidates = range(count)
    budget = 8 * n
    for j, b in enumerate(pattern):
        if b == "*":
            continue
        budget -= len(candidates)
        if budget < 0:
            break
        candidates = [
            i for i in candidates
            if text[i + j] == b or text[i + j] == "*"
        ]
        if not candidates:
            return [0] * count
    else:
        answer = [0] * count
        for i in candidates:
            answer[i] = 1
        return answer
    del candidates

    size = 1 << (n - 1).bit_length()
    code = {"*": -1}
    for c in pattern:
        if c not in code:
            code[c] = len(code)
    if len(code) == 2:
        x = _product(
            [int(c not in code) for c in text],
            [int(c != "*") for c in reversed(pattern)],
            size,
        )
        _butterfly_inv(x)
        return [int(x[i] == 0) for i in range(m - 1, n)]
    a = [code.get(c, 0) for c in text]
    b = [code[c] for c in reversed(pattern)]
    bits = (((MOD - 1) // m).bit_length() - 1) >> 1
    mask = (1 << bits) - 1
    answer = [1] * count
    for shift in range(0, (len(code) - 1).bit_length(), bits):
        result = _product(
            [(v >> shift & mask) ** 2 if v >= 0 else 0 for v in a],
            [int(v >= 0) for v in b],
            size,
        )
        other = _product(
            [int(v >= 0) for v in a],
            [(v >> shift & mask) ** 2 if v >= 0 else 0 for v in b],
            size,
        )
        for i in range(size):
            result[i] += other[i]
        del other
        other = _product(
            [(v >> shift & mask) if v >= 0 else 0 for v in a],
            [(v >> shift & mask) if v >= 0 else 0 for v in b],
            size,
        )
        for i in range(size):
            result[i] = (result[i] - 2 * other[i]) % MOD
        del other
        _butterfly_inv(result)
        for i in range(count):
            if result[i + m - 1]:
                answer[i] = 0
        del result
    return answer
