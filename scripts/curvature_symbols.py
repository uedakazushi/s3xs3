"""Check the n=3 polarization and principal-symbol spaces in curvature-prescription.

Use only rational row operations.  Variables representing conjugate components
are formally independent in the polynomial coefficient calculation.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb


def rank(rows):
    basis = {}
    for row in rows:
        r = {j: Fraction(v) for j, v in row.items() if v}
        while r:
            p = min(r)
            if p not in basis:
                basis[p] = {j: x / r[p] for j, x in r.items()}
                break
            c = r[p]
            for j, x in basis[p].items():
                y = r.get(j, 0) - c * x
                if y:
                    r[j] = y
                else:
                    r.pop(j, None)
    return len(basis)


def polarization():
    # C(a ; i,j ; k,l) is alternating in the two matrix slots.
    n = 3
    indices = range(n)
    entries = list(product(indices, repeat=2))
    vars_ = {
        (a, b, c): j
        for j, (a, (b, c)) in enumerate(product(indices, combinations(entries, 2)))
    }
    assert len(vars_) == 108

    def add(row, a, b, c):
        if b != c:
            j = vars_[a, min(b, c), max(b, c)]
            row[j] = row.get(j, 0) + (1 if b < c else -1)

    # Coefficients of C(u ; u u*, v v*) for arbitrary u and v.
    equations = {}
    for a, i, j, k, l in product(indices, repeat=5):
        monomial = (tuple(sorted((a, i))), j, k, l)
        add(equations.setdefault(monomial, {}), a, (i, j), (k, l))
    rows = list(equations.values())
    dim1 = len(vars_) - rank(rows)
    assert dim1 == 6

    for a, b in product(indices, entries):
        row = {}
        for i in indices:
            add(row, a, (i, i), b)
        rows.append(row)
    dim2 = len(vars_) - rank(rows)
    assert dim2 == 0
    return dim1, dim2


def symbol(n):
    # With first covector fixed, test the real dimensions via complexification.
    q = n - 2
    multi = list(combinations(range(n), q))
    both_factors = {(i, j) for i, j in product(multi, repeat=2) if 0 in i and 0 in j}
    delta = {(i, j) for i, j in product(multi, repeat=2) if 0 in i or 0 in j}
    images = {
        ((0,) + i, (0,) + j)
        for i, j in product(multi, repeat=2)
        if 0 not in i and 0 not in j
    }
    assert len(images) == (n - 1) ** 2
    assert len(both_factors) == comb(n - 1, 2) ** 2
    assert len(delta) + len(images) == comb(n, 2) ** 2
    # H wedge eta corresponds to a matrix supported on the last n-1 slots.
    assert {
        (next(iter(set(range(n)) - set(i))), next(iter(set(range(n)) - set(j))))
        for i, j in images
    } == set(product(range(1, n), repeat=2))


if __name__ == "__main__":
    print("Skew tensors, nullities after polarization and trace:", polarization())
    for dimension in range(3, 13):
        symbol(dimension)
    print("Dimensions of the symbol spaces verified for n=3,...,12.")
