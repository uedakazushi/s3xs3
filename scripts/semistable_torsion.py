"""Independent check of the order in Theorem 4.1 using the six exterior squares.

The enumeration includes every primitive direction mod h (up to sign) at
every admissible cusp. It tests the integral quotient before the gcd formula.
For the angle j we take representatives 0 and 1. No analytic input.
"""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import gcd

from cusp_graphs import maps
from semistable_symbols import (
    add,
    egcd,
    gquot,
    kernel,
    parabolic,
    peripherals,
    quotients,
    relation,
    scale,
    unit,
)


def wedge(x, y):
    return tuple(x[i] * y[j] - x[j] * y[i] for i, j in combinations(range(4), 2))


def size(rows):
    # Project onto the successive coordinates and take integral kernels.
    ans = 1
    for j in range(6):
        vec, rows = kernel([r[j] for r in rows], rows)
        ans *= abs(vec[j])
    return ans


def characters(seq, j, h):
    for a, b in product(range(h), repeat=2):
        c = [a * v[0] + b * v[1] for v, _, _ in seq]
        if (c[j] - 1) % h == 0 and all(y * n % h == 0 for y, (_, n, _) in zip(c, seq)):
            yield c


def directions(h):
    seen = set()
    for a, b in product(range(h * h + 1), repeat=2):
        if gcd(a, b) != 1 or (a % h, b % h) in seen:
            continue
        seen.update({(a % h, b % h), ((-a) % h, (-b) % h)})
        d, x, y = egcd(a, b)
        assert d == 1 and a * x + b * y == 1
        yield (a, b), (-y, x)
    assert seen == {
        (a, b) for a, b in product(range(h), repeat=2) if gcd(gcd(a, b), h) == 1
    }


def check(seq, j, h):
    cols = relation(seq)
    M = parabolic(cols, [int(i != j) for i in range(6)])
    _, (x, y) = gquot(seq, cols, M)
    k = seq[j][0] + (0, 0)
    (c,) = characters(seq, j, h)
    W = [unit(i, 4) for i in range(4)]
    base = []
    for ((r, s), n, _), p, q in zip(seq, x, y):
        mat = [add(w, t, (r, s, 0, 0)) for w, t in zip(W, (-n * s, n * r, p, q))]
        for l, m in combinations(range(4), 2):
            base.append(add(wedge(mat[l], mat[m]), -1, wedge(W[l], W[m])))
    for u, v in directions(h):
        val = reduce(gcd, (ci * (a * u[0] + b * u[1]) for ci, a, b in zip(c, x, y)), h)
        for angle in (0, 1):
            first = scale(angle, k[:2]) + u
            second = (0, 0) + v
            got = size(base + [wedge(first, k), wedge(first, second)])
            assert val == got
            yield val


if __name__ == "__main__":
    cnt = Counter()
    for s in maps():
        seq = peripherals(s)
        for _, h, _, _, _, _, num in quotients(s):
            (j,) = [i for i, t in enumerate(seq) if t[2] == num]
            cnt.update(check(seq, j, h))
    assert cnt == {1: 2462, 2: 142, 3: 48, 5: 24, 6: 6, 7: 18}
    print("Orders in the integral exterior-square quotient:", sorted(cnt.items()))
    print("Number of checked presentations:", sum(cnt.values()))
