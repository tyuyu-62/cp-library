# Library: https://github.com/tyuyu-62/cp-library
def acc_2d(seq: list[list[int]]) -> list[list[int]]:
    """Return a padded prefix-sum table for the H by W matrix seq. The result has shape (H
    + 1, W + 1), with result[i][j] = sum(seq[r][c] for r < i and c < j) and a zero first
    row and column.

    Constraints:
        H = len(seq) >= 1; every row has the same length W.
        Entries support addition.

    Time:
        O(H W + H + W).

    Space:
        O((H + 1)(W + 1)), including the result.
    """
    w = len(seq[0])
    if not w:
        return [[0] for _ in range(len(seq) + 1)]
    previous_row = [0] * (w + 1)
    res = [previous_row] * (len(seq) + 1)
    for i in range(1, len(seq) + 1):
        source_row = seq[i - 1]
        current_row = [0] * (w + 1)
        row_sum = 0
        j = 1
        while j + 3 <= w:
            row_sum += source_row[j - 1]
            current_row[j] = previous_row[j] + row_sum
            row_sum += source_row[j]
            current_row[j + 1] = previous_row[j + 1] + row_sum
            row_sum += source_row[j + 1]
            current_row[j + 2] = previous_row[j + 2] + row_sum
            row_sum += source_row[j + 2]
            current_row[j + 3] = previous_row[j + 3] + row_sum
            j += 4
        while j <= w:
            row_sum += source_row[j - 1]
            current_row[j] = previous_row[j] + row_sum
            j += 1
        res[i] = current_row
        previous_row = current_row
    return res

def sum_2d(seq: list[list[int]], i: int, j: int, h: int, w: int) -> int:
    """Return the sum of the h by w rectangle starting at row i and column j, using the
    padded prefix-sum table seq produced by acc_2d.

    Constraints:
        0 <= i <= i + h < len(seq); 0 <= j <= j + w < len(seq[0]).

    Time:
        O(1).

    Space:
        O(1).
    """
    return seq[i + h][j + w] - seq[i + h][j] - seq[i][j + w] + seq[i][j]
