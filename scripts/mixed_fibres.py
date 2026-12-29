"""A reducible I_N with a nodal double, smooth triple, or both.
Python 3.8+, standard library.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path

from elliptic_dessins import ONE, act, cols, coverings, minus, star_loops
from folded_cycles import basis
from period_lattices import cochains, coinvariants, local_order, local_orders
from semigroups import redbasis, symmetries
from semistable_symbols import add, det, index, scale
from semistable_torsion import size, wedge
from star_doubles import cup, form, local, stats

DATA = Path(__file__).parent / "data" / "mixed_angles.tsv"


def diagrams():
    for d, deg, tr in [(2, 18, 0), (3, 16, 1), (6, 10, 1)]:
        for r, s, c, aut in coverings(deg, tr):
            if d % 2 == 0:
                stars = [
                    i
                    for i, a in enumerate(c)
                    if len(a) == 1 and min(p[a[0]] for p in aut) == a[0]
                ]
            else:
                stars = [None]
            for star in stars:
                assert (
                    len(aut) == 1
                    or star is not None
                    and sum(p[c[star][0]] == c[star][0] for p in aut) == 1
                )
                z, N = local(star_loops(r, s, c, star))
                assert N == int(d % 2 == 0)
                yield d, z, (r, s, tuple(map(tuple, c)), star)


def order(kind):
    return 4 if kind == "I*" else 3 if kind == "IV*" else kind


def bases(seq, marks):
    return [
        ((scale(kind, k),) if j in marks else (k,))
        if isinstance(kind, int)
        else (cols(minus(M, ONE)) if j in marks else cols(ONE))
        for j, (kind, M, k, _) in enumerate(seq)
    ]


def surfaces():
    for d, z, graph in diagrams():
        (B, C), t = cochains(z, bases(z, range(len(z))))
        assert t == 1
        G, _ = form(z, B, C)
        a, b, c = G
        h = index([v for _, M, _, _ in z for v in cols(minus(M, ONE))])
        det0 = prod(order(n) for n, *_ in z)
        assert (a * c - b * b) * h * h == det0
        ns = tuple(sorted(n for n, *_ in z if isinstance(n, int)))
        yield (d, ns, h, G), z, graph


def records():
    for (d, ns, h, G), z, graph in surfaces():
        for y, (N, A, k, _) in enumerate(z):
            if not isinstance(N, int):
                continue
            data = d, N, ns, h, G
            (B, C), t = cochains(z, bases(z, {y}))
            if t != 1:
                yield data, y, "torsion", (), None
                continue
            if local_orders(z, B, C) != tuple(
                1 if j == y else order(n) for j, (n, *_) in enumerate(z)
            ):
                yield data, y, "local", (), None
                continue
            if coinvariants(z, B, C) != 1:
                yield data, y, "global", (), None
                continue
            (a, b, c), forms = form(z, B, C)
            assert (a * c - b * b) * prod(order(n) for n, *_ in z) == N * N
            assert N % h == 0
            yield data, y, "ok", forms, (z, B, C, graph)


def reduced(z, B, C):
    a, b, c = cup(z, B, B), cup(z, B, C), cup(z, C, C)
    if a < 0:
        a, b, c = -a, -b, -c
    g, x, y = redbasis((a, b, c), (1, 0), (0, 1))
    return g, x, y


def plus(a, b, v, w):
    return [add(scale(a, u), b, t) for u, t in zip(v, w)]


def mod(z, X):
    d = 1
    for (n, M, k, _), x in zip(z, X):
        if n == "I*" and local_order(n, M, k, x, (0, 0)) < 4:
            d *= 2
        elif n == "IV*" and local_order(n, M, k, x, (0, 0)) == 1:
            d *= 3
    return d


def representatives(seq, y, B, C, forms):
    g, x, yb = reduced(seq, B, C)
    f0 = tuple(int(t * forms[0][0] / g[0]) for t in g)
    assert all(f0[i] * g[0] == g[i] * forms[0][0] for i in range(3))
    N, _, k, _ = seq[y]
    b = basis(k)

    def norm(X):
        m = det(X[y], b)
        assert m % N == 0 and X[y] == scale(m, k)
        w = scale(-m // N, b)
        U = [add(t, 1, act(minus(M, ONE), w)) for (_, M, _, _), t in zip(seq, X)]
        assert U[y] == (0, 0)
        return U

    return f0, norm(plus(*x, B, C)), norm(plus(*yb, B, C))


def marked():
    nums = {}
    for data, y, tag, forms, stuff in records():
        if tag != "ok":
            continue
        seq, B, C, graph = stuff
        i = nums.setdefault(graph, len(nums))
        f0, X, Y = representatives(seq, y, B, C, forms)
        yield (i, y), data, seq, graph, f0, X, Y, set(forms)


def exterior_checks(seq, y, X, Y, d):
    from itertools import combinations

    from semistable_symbols import unit
    from semistable_torsion import directions

    base = [unit(i, 4) for i in range(4)]
    rows = []
    for (_, M, _, _), x, v in zip(seq, X, Y):
        p, q = cols(M)
        mat = [p + (0, 0), q + (0, 0), x + (1, 0), v + (0, 1)]
        rows.extend(
            minus(wedge(mat[i], mat[j]), wedge(base[i], base[j]))
            for i, j in combinations(range(4), 2)
        )
    k = seq[y][2]
    for u, v in directions(d):
        if mod(seq, plus(*u, X, Y)) != 1:
            continue
        assert sum(mod(seq, plus(*add(v, a, u), X, Y)) == d for a in range(d)) == 1
        for j in range(seq[y][0]):
            n = scale(j, k) + u
            assert size(rows + [wedge(n, k + (0, 0)), wedge(n, (0, 0) + v)]) == 1
            yield 1


def second_columns(d):
    return [
        (a, b)
        for a, b in product(range(d), repeat=2)
        if gcd(gcd(a, b), d) == 1 and (b, a) <= (-b % d, -a % d)
    ]


def tables(items):
    from collections import defaultdict

    table = defaultdict(list)
    for key, (d, N, *_), seq, _, f0, X, Y, forms in items:
        for f in forms:
            for l, m in symmetries(f0, f):
                good = []
                for a, b in second_columns(d):
                    w = add(scale(a, l), b, m)
                    if mod(seq, plus(*w, X, Y)) == d:
                        good.append((a, b))
                assert len(good) == 1
                table[d, f, good[0]].append((key, l, m, N))
    return table


def maximums(tab):
    return {k: F(sum(N for _, _, _, N in v), 2) for k, v in tab.items()}


def union(R):
    from folded_cycles import records as tri
    from semistable import enumerate_data
    from star_doubles import records as stars

    ss = {x[4] for x in enumerate_data()}
    old = ss | {f for x in tri() for f in x[3]} | {f for x in stars() for f in x[3]}
    fs = {f for t in R for f in t[3]}
    assert len(old) == 420 and len(old | fs) == 479
    for n, S in ((459, ss | fs), (479, old | fs)):
        assert stats([(0, 0, 0, (f,)) for f in S]) == (n, n, 133, 35)
    return old | fs


def expected():
    from cm_orders import component, strata

    for roots, h, G in strata():
        ds = [r for r in roots if r[0] == "D"]
        es = [r for r in roots if r[0] == "E"]
        if ds not in ([], ["D5"]) or es not in ([], ["E6"]) or not (ds or es):
            continue
        d = (2 if ds else 1) * (3 if es else 1)
        ns = [component(r) for r in roots if r[0] == "A"]
        m = 6 - 2 * (len(ds) + len(es))
        if len(ns) > m:
            continue
        yield d, tuple(sorted(ns + [1] * (m - len(ns)))), h, G


if __name__ == "__main__":
    R = list(records())
    print("Marks", Counter((t[0][0], t[2]) for t in R))
    U = list(surfaces())
    print("Surfaces", Counter(t[0][0] for t in U))
    print("Check", len({t[0] for t in U}), len(set(expected())))
    assert {t[0] for t in U} == set(expected())
    ok = [t for t in R if t[2] == "ok"]
    assert len(R) == 264 and stats(ok) == (233, 128, 60, 19)
    print("Total", stats(ok))
    items = list(marked())
    tab = tables(items)
    weights = maximums(tab)
    assert all(w.denominator == 1 for w in weights.values())
    for d, mx in ((2, 14), (3, 24), (6, 8)):
        selected = [t for t in ok if t[0][0] == d]
        print(
            d,
            stats(selected),
            Counter(t[0][1] for t in selected),
            Counter(t[0][3] for t in selected),
        )
        assert max(w for (d0, *_), w in weights.items() if d0 == d) == mx
        print(
            "Maximizers",
            [(f, u) for (d0, f, u), w in weights.items() if d0 == d and w == mx],
        )
    print(
        "Integral presentations",
        sum(
            sum(exterior_checks(z, y, X, Y, d))
            for (_, y), (d, *_), z, _, _, X, Y, _ in items
        ),
    )
    print("Union", len(union(R)))
