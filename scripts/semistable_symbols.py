"""The same fixed quotients by peripheral matrices and the relative cup product.

The input consists of the two permutations of a cubic map. All calculations
are over Z or Q. Python 3.8+. The absolute sign of the cup product is dropped.
"""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations
from math import gcd, prod

from cm_orders import lcm_of, reduced
from cusp_graphs import cusps, maps, rooted


def det(v, w):
    return v[0] * w[1] - v[1] * w[0]


def add(v, t, w):
    return tuple(a + t * b for a, b in zip(v, w))


def scale(t, v):
    return tuple(t * x for x in v)


def turn(v, n, x):
    return add(x, n * det(v, x), v)


def peripherals(s, root=0):
    cs = cusps(s)
    data = {}

    def visit(d, a, b):
        (i,) = [i for i, c in enumerate(cs) if d in c]
        if i in data:
            return
        c = cs[i]
        data[i] = (a, len(c), i)
        for j in range(len(c)):
            e = c[(c.index(d) + j) % len(c)]
            visit(s[e], add(b, j, a), scale(-1, a))

    visit(root, (1, 0), (0, 1))
    z = [(1, 0), (0, 1)]
    for t in permutations(range(1, 6)):
        cols = z
        seq = [data[i] for i in (0,) + t]
        for v, n, _ in reversed(seq):
            cols = [turn(v, n, x) for x in cols]
        if cols == z:
            return seq
    raise ValueError(s)


def egcd(a, b):
    r, u, v = a, 1, 0
    s, w, z = b, 0, 1
    while s:
        q = r // s
        r, s = s, r - q * s
        u, w = w, u - q * w
        v, z = z, v - q * z
    if r >= 0:
        return r, u, v
    return -r, -u, -v


def unit(i, n):
    return tuple(int(j == i) for j in range(n))


def kernel(col, basis):
    a = list(col)
    B = list(basis)
    for j in range(1, len(a)):
        if a[j] == 0:
            continue
        d, u, v = egcd(a[0], a[j])
        x, y = B[0], B[j]
        B[0], B[j] = add(scale(u, x), v, y), add(scale(-a[j] // d, x), a[0] // d, y)
        a[0], a[j] = d, 0
    assert a[0]
    return B[0], B[1:]


def relation(seq):
    cols = []
    for i, (v, n, _) in enumerate(seq):
        for w, m, _ in reversed(seq[:i]):
            v = turn(w, m, v)
        cols.append(v)
    return cols


def parabolic(cols, factors):
    basis = [scale(t, unit(i, 6)) for i, t in enumerate(factors) if t]
    for a in (0, 1):
        _, basis = kernel(
            [sum(c[a] * x for c, x in zip(cols, b)) for b in basis], basis
        )
    assert all(
        t == 0
        for b in basis
        for t in [sum(c[a] * x for c, x in zip(cols, b)) for a in (0, 1)]
    )
    return basis


def cup(seq, cols, b, c):
    # Relative bar cycle. (M_i-1)a_i=b_i v_i, <a_i,v_i>=-b_i/n_i.
    prev = (0, 0)
    val = 0
    for (_, n, _), w, x, y in zip(seq, cols, b, c):
        val += det(prev, w) * y + F(x * y, n)
        prev = add(prev, x, w)
    return val


def index(vectors):
    return reduce(gcd, (det(u, v) for u, v in combinations(vectors, 2)), 0)


def gquot(seq, cols, basis):
    # Integral Gram of the image modulo the radical, up to scale.
    k = lcm_of(n for v, n, i in seq)
    T = [[int(k * cup(seq, cols, b, c)) for c in basis] for b in basis]
    assert T == list(map(list, zip(*T)))
    # Diagonalize the radical via elementary unimodular changes to the basis.
    B = list(basis)
    pivots = []
    rows = iter(basis)
    while B:
        w = next((b for b in rows if any(cup(seq, cols, b, x) for x in B)), None)
        if w is None:
            break
        a = [int(k * cup(seq, cols, w, x)) for x in B]
        x, B = kernel(a, B)
        pivots.append(x)
    assert len(pivots) == 2
    a, b = pivots
    x, y, z = [cup(seq, cols, c, d) for c, d in ((a, a), (a, b), (b, b))]
    assert x * z > y * y
    if x < 0:
        x, y, z = -x, -y, -z
    return (x, y, z), pivots


def deck(s):
    cs = cusps(s)
    return [sum(rooted(s, d) == rooted(s, c[0]) for d in c) for c in cs]


def quotients(s):
    seq = peripherals(s)
    cols = relation(seq)
    ns = [n for v, n, i in seq]
    vecs = [scale(n, v) for v, n, i in seq]
    h = index(vecs)
    L = parabolic(cols, ns)
    (a, b, c), _ = gquot(seq, cols, L)
    assert prod(ns) == (a * c - b * b) * h * h
    assert all(t.denominator == 1 for t in (a, b, c)) and not (a % 2 or c % 2)
    A, B, C = reduced(int(a), int(2 * b), int(c))
    r = reduce(gcd, map(int, (a, 2 * b, c)))
    gram = (A * r, abs(B) * r // 2, C * r)
    dd = deck(s)
    for j, (w, m, num) in enumerate(seq):
        g = [n * det(v, w) for v, n, i in seq]
        if reduce(gcd, g) != 1:
            continue
        if index([scale(n if i == num else 1, v) for v, n, i in seq]) != 1:
            continue
        M = parabolic(cols, [int(i != j) for i in range(6)])
        if any(
            i != j and reduce(gcd, (b[i] for b in M), n) > 1 for i, n in enumerate(ns)
        ):
            continue
        (a, b, c), _ = gquot(seq, cols, M)
        assert (a * c - b * b) * prod(ns) == m * m
        t = lcm_of([x.denominator for x in (a, b, c)])
        forms = [
            reduced(int(t * a), int(sign * 2 * t * b), int(t * c)) for sign in (1, -1)
        ]
        yield tuple(sorted(ns)), h, gram, m, tuple(forms), dd[num], num


def records():
    for no, s in enumerate(maps()):
        group = sum(rooted(s, d) == s for d in range(24))
        for ns, h, gram, m, forms, d, num in quotients(s):
            yield no, ns, h, gram, m, forms, d, num, group


if __name__ == "__main__":
    from semistable import enumerate_data

    rows = set()
    ids = set()
    counts = Counter()
    stabilizers = Counter()
    for no, ns, h, gram, m, forms, d, num, group in records():
        ids.add(no)
        for f in forms:
            rows.add((ns, h, gram, m, f))
        counts[m] += F(d, group)
        stabilizers[d] += F(d, group)
    ref = {t[:5] for t in enumerate_data()}
    assert rows == ref and len(ref) == 528
    print("Gluing and cup products agree on all", len(rows), "tuples.")
    assert len(ids) == 161 and sum(counts.values()) == 800
    assert stabilizers == {1: 797, 2: 3}
    print("Unmarked", len(ids), "marked", sum(counts.values()))
    print("Stabilizers modulo inversion:", stabilizers)
    print("Marked counts by width:", *[counts[i] for i in range(1, 20)])
