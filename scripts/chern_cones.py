"""Check the phase averages, exponents and rank bounds of chern-cones.tex.

No numerical quadrature.  A frequency contributes to the phase average if
each coordinate is divisible by the grid size.  We use Cauchy--Binet on
the actual Fourier coefficients of the Hessian, without the rank-one
expansion of the determinant used in the paper.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb


def determinant(rows):
    """Fraction-free elimination with row interchanges."""
    m = [list(row) for row in rows]
    n = len(m)
    sign, prev = 1, 1
    for j in range(n - 1):
        pivot = next((i for i in range(j, n) if m[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            m[pivot], m[j] = m[j], m[pivot]
            sign = -sign
        t = m[j][j]
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                v = m[i][k] * t - m[i][j] * m[j][k]
                assert v % prev == 0
                m[i][k] = v // prev
        prev = t
    return sign * m[-1][-1]


def average(p, sign, grid):
    modes = {}
    for s in (1, -1):
        for j in range(p):
            modes[tuple(s if i == j else 0 for i in range(p))] = 1
        if p >= 2:
            modes[(s,) * p] = sign
    value = 0
    for rows in combinations(modes, p):
        det = determinant(rows)
        if not det:
            continue
        weight = det**2
        for v in rows:
            weight *= modes[v]
        freq = tuple(map(sum, zip(*rows)))
        for v, x in modes.items():
            if all((a + b) % grid == 0 for a, b in zip(freq, v)):
                value += weight * x
    return Fraction(value, 2 ** (p + 1))


def ambient(n):
    free = (2 * n + 1) * (comb(2 * n, n) - 1) + 2

    def terms(p):
        if p == 1:
            return n + 4 * comb(n, 2)
        return 2 * comb(n, p) ** 2

    def phase(p, compressed):
        m = (n + 2) ** p
        if compressed:
            m = min(m, (n + 1) * comb(2 * p + n + 3, n + 1) + 1)
        return m

    def bound(compressed):
        parts = sum(terms(p) * phase(p, compressed) for p in range(1, n + 1))
        return free + (2 * n + 1) * parts

    return bound(False), bound(True)


def exterior_rank(n):
    """Multiply the scaled coefficients 2 c_i a_j - delta_ij I.

    A matrix column is a pair (input, output) of bit sets of equal
    cardinality. The exterior variables index the different rows.
    """

    def parity(mask, bit):
        return (-1) ** bin(mask & (bit - 1)).count("1")

    def multiply(mask, i, j):
        if i == j:
            return mask, (1 if mask & i else -1)
        if not mask & j or mask & i:
            return mask, 0
        return (mask ^ j) | i, 2 * parity(mask, j) * parity(mask ^ j, i)

    pivots = {}

    def reduce_row(row):
        row = {k: Fraction(t) for k, t in row.items() if t}
        while row:
            k = min(row)
            if k not in pivots:
                pivots[k] = {j: t / row[k] for j, t in row.items()}
                return
            a = row[k]
            for j, t in pivots[k].items():
                v = row.get(j, 0) - a * t
                if v:
                    row[j] = v
                else:
                    row.pop(j, None)

    identity = {(k, k): 1 for k in range(1 << n)}
    reduce_row(identity)
    powers = {(0, 0): identity}
    bits = [1 << i for i in range(n)]
    for p in range(1, n + 1):
        rows = {}
        for (s, t), matrix in powers.items():
            for i, j in product(bits, repeat=2):
                if s & i or t & j:
                    continue
                sign = (-1) ** (p - 1) * parity(s, i) * parity(t, j)
                row = rows.setdefault((s | i, t | j), {})
                for (source, target), coef in matrix.items():
                    m, w = multiply(target, i, j)
                    if w:
                        pos = source, m
                        row[pos] = row.get(pos, 0) + coef * w * sign
        assert len(rows) == comb(n, p) ** 2
        powers = rows
        for row in rows.values():
            reduce_row(row)
    assert len(pivots) == comb(2 * n, n)
    return len(pivots)


def check():
    print(
        "Ranks including identity, n=2,...,6:", [exterior_rank(n) for n in range(2, 7)]
    )
    print("p  means of f det(-Hess f)    R(p) grid / compressed")
    for p in range(1, 9):
        vals = [average(p, s, p + 2) for s in (1, -1)]
        if p == 1:
            assert vals == [Fraction(1, 2)] * 2
        else:
            assert vals == [s * Fraction(p + 1, 2**p) for s in (1, -1)]
        print(p, *(str(v) for v in vals), *(ambient(p) if p >= 2 else ()))
    for n in range(2, 61):
        for p, q in product(range(1, n + 1), range(n + 1)):
            exp = 2 * min(p, q) - Fraction(2 * p * (q + 1), p + 1)
            assert exp == 0 if p == q else exp < 0
        a, b = ambient(n)
        assert b <= a
    print("Exponents and bounds checked through dimension 60.")


if __name__ == "__main__":
    check()
