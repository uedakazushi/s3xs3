#!/usr/bin/env python3
"""Check the integral jet calculation in translation-ranks.tex, using Python >= 3.8."""

from fractions import Fraction
from math import comb

# z=1/t. Ascending powers of z in z^8 F(1/z), 2 z^12 G(1/z).
F = [1, 6, 21, 50, 86, 114, 109, 74, 28]
G2 = [2, 18, 90, 312, 816, 1692, 2832, 3864, 4272, 3746, 2517, 1167, 299]


def product(f, g):
    result = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            result[i + j] += x * y
    return result


def det(a):
    """Fraction-free elimination with row pivoting, without modifying the input."""
    rows = [row[:] for row in a]
    sign = last = 1
    n = len(rows)
    for j in range(n - 1):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            sign *= -1
        d = rows[j][j]
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                value = rows[i][k] * d - rows[i][j] * rows[j][k]
                assert value % last == 0
                rows[i][k] = value // last
        last = d
    return sign * rows[-1][-1]


def shifts(f, n):
    return [([0] * i + f + [0] * 19)[:19] for i in range(n)]


def translated_coefficient(index):
    c = Fraction(-F[1], 8)
    return sum(
        F[j] * comb(8 - j, index - j) * c ** (index - j) for j in range(index + 1)
    )


def main():
    f2 = product(F, F)
    disc = [x - 4 * y for x, y in zip(product(G2, G2), product(f2, F))]
    assert disc == [0] * 19 + [27 * x for x in (4, 15, 38, 61, 62, 59)]
    columns = shifts([-3 * x for x in f2], 9) + shifts(G2, 10)
    d = det(columns)
    print("19-jet minor:", d, "mod 5:", d % 5)
    assert d % 5 != 0
    print("centred F:", [translated_coefficient(i) for i in (1, 2, 3)])
    assert [translated_coefficient(i) for i in (1, 2, 3)] == [
        0,
        Fraction(21, 4),
        Fraction(11, 4),
    ]
    print("rank N singular_values rank_L b2 b3")
    for r in range(19):
        n = 19 - r
        number = 25 - n
        rank_l = number - 4
        assert rank_l == 2 + r
        b2 = rank_l - 2
        b3 = 2 + 2 * b2
        assert -12 + 2 + number * 2 == b3
        print(r, n, number, rank_l, b2, b3)


if __name__ == "__main__":
    main()
