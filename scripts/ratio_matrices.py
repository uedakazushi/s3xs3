#!/usr/bin/env python3
"""Exact examples for papers/ratio-matrices.tex. Standard library, Python 3.8+."""

from fractions import Fraction as Q
from itertools import combinations
from random import Random


def ratios(rows, strict=False):
    result = []
    for i, v in enumerate(rows):
        line = []
        for j, w in enumerate(rows):
            rr = [Q(b, a) for a, b in zip(v, w)]
            if i != j:
                assert min(rr) < max(rr)
                if strict:
                    assert len(set(rr)) == len(rr)
            line.append(max(rr))
        result.append(line)
    return result


def eliminate(matrix):
    """Return rank and determinant of a square matrix over Q."""
    a = [list(map(Q, row)) for row in matrix]
    k, r, det = len(a), 0, Q(1)
    assert all(len(row) == k for row in a)
    for j in range(k):
        h = next((i for i in range(r, k) if a[i][j]), None)
        if h is None:
            det = Q(0)
            continue
        if h != r:
            a[h], a[r] = a[r], a[h]
            det = -det
        det *= a[r][j]
        for i in range(r + 1, k):
            if a[i][j]:
                c = a[i][j] / a[r][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[r])]
        r += 1
    return r, det


def vanishes(matrix, z):
    return all(sum(x * y for x, y in zip(row, z)) == 0 for row in matrix)


def seed(n):
    a = Q(101, 100)
    if n == 3:
        b = (1 + 2 * a) / (4 - a)
        v = [[a if i == j else Q(1) for j in range(3)] for i in range(3)]
        v += [[Q(1) if i == j else b for j in range(3)] for i in range(3)]
        z = [-3 * b] * 3 + [1 + 2 * a] * 3
    else:
        b = 2 * a - 1
        v = [
            [Q(1) if j == i else b if j == (i ^ 1) else a for j in range(4)]
            + [Q(1)] * (n - 4)
            for i in range(4)
        ]
        z = [1, 1, -1, -1]
    assert vanishes(ratios(v), z) and vanishes(zip(*v), z)
    return v, z


def blocks(n, r, extra, strict):
    v, z = seed(n)
    if strict:
        v = no_ties(n, extra)
    s = len(z)
    base = Q(21, 20)
    assert (max(map(max, v)) / min(map(min, v))) ** 2 < base
    exponent = [1, n - 1, 0] + list(range(2, n - 1))
    rows = []
    for i in range(r + extra):
        for row in v if i < r else [[Q(1)] * n]:
            rows.append([a * base ** (i * b) for a, b in zip(row, exponent)])
    lmat = ratios(rows, strict)
    k = s * r + extra
    assert eliminate(lmat) == (k - r, 0)
    if not strict:
        for i in range(r):
            assert vanishes(lmat, [0] * (s * i) + z + [0] * (k - s * (i + 1)))
        return
    t = v[0][0] if n == 3 else 1 / v[0][0]

    def move(factors):
        for j, c in enumerate(factors):
            u = t + c * Q(1, 10**7)
            rows[s * j][0] = (u if n == 3 else 1 / u) * base**j
        return eliminate(ratios(rows, True))

    pos = move([1] * r)[1]
    assert pos and move([-2] + [1] * (r - 1))[1] == -2 * pos
    assert move([2] * r)[1] == 2**r * pos
    for j in range(r):
        assert move([1] * j + [0] * (r - j)) == (k - r + j, 0)


def no_ties(n, extra):
    rows, _ = seed(n)
    rng = Random(1729 + 10 * n + extra)
    step = Q(1, 10**15)
    for i, row in enumerate(rows):
        for j in range(n):
            if i or j:
                row[j] += rng.randrange(10**5) * step

    def calc(t):
        rows[0][0] = t if n == 3 else 1 / t
        return eliminate(ratios(rows, strict=True))

    t0 = rows[0][0]
    h = Q(1, 10**6)
    left, right = calc(t0 - h)[1], calc(t0 + h)[1]
    assert left * right < 0
    root = t0 - h * (left + right) / (right - left)
    assert calc(root) == (len(rows) - 1, 0)
    return rows


def prescribed(k, r):
    m = [
        [1 + 4 * (i - j) ** 2 + Q(int(i == j and 3 <= i < r), 10000) for j in range(k)]
        for i in range(k)
    ]
    assert eliminate(ratios(m))[0] == r


def main():
    first = [[2, 1, 2], [3, 3, 1], [1, 3, 3], [3, 2, 1], [1, 1, 2], [1, 3, 1]]
    lmat = ratios(first)
    assert vanishes(lmat, [-1, -1, -1, 1, 2, 1])
    assert eliminate(lmat) == (5, 0)
    assert all(
        eliminate(ratios(list(sub)))[1] * (-1) ** (k - 1) > 0
        for k in range(1, 6)
        for sub in combinations(first, k)
    )
    for n in [3, 4, 5, 8]:
        for r in [1, 2, 3]:
            for extra in [0, 1, 3]:
                blocks(n, r, extra, False)
                blocks(n, r, extra, True)
    for k in range(4, 16):
        for r in range(3, k + 1):
            prescribed(k, r)
    print(
        "Exact checks passed: 62 proper nonempty principal minors, "
        "36 block examples, 36 factorizations with distinct ratios, 90 prescribed ranks."
    )


if __name__ == "__main__":
    main()
