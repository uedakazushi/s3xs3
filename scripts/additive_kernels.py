"""Nonisotrivial E6, E7 and E8 stars over the reducible value.

The E8 case includes non-modular Belyi maps with a two-cycle over zero.
All loops are ordered so their product is 1. Python 3.8+, standard library.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod

from cm_orders import component, strata
from elliptic_dessins import ONE, based_loops, cols, coverings, minus, product_of
from mixed_fibres import bases, plus, reduced, second_columns
from period_lattices import cochains, coinvariants, local_order, local_orders
from semigroups import symmetries
from semistable_symbols import add, det, index, scale
from star_doubles import form, local, stats


def kernels(n):
    for d in (1, 2, 3, 6):
        w = int(d % 2 == 0)
        z = int(d % 3 == 0)
        deg = 22 - n - 6 * w - 8 * z
        if deg <= 0:
            continue
        for r, s, c, aut in coverings(deg, int(n == 6) + z, int(n == 7), int(n == 8)):
            assert len(c) == 4 - w - 2 * z
            marks = [i for i, a in enumerate(c) if len(a) == 1] if w else [None]
            for star in marks:
                for a in range(deg):
                    if (
                        r[a] == a
                        if n == 6
                        else s[a] == a
                        if n == 7
                        else r[r[a]] == a < r[a]
                    ):
                        ymark = {a, r[a]} if n == 8 else {a}
                    else:
                        continue
                    sub = [
                        p for p in aut if star is None or p[c[star][0]] == c[star][0]
                    ]
                    if (
                        star is not None
                        and min(p[c[star][0]] for p in aut) != c[star][0]
                    ):
                        continue
                    if min(p[a] for p in sub) != a:
                        continue
                    h = sum(p[a] in ymark for p in sub)
                    assert h == 1 or (h == 2 and n == 8 and d == 1)
                    loops = based_loops(r, s, c)
                    seq = []
                    y = None
                    for i, A in loops:
                        if isinstance(i, tuple):
                            if i[1] in ymark and i[0] == {6: "R", 7: "S", 8: "R2"}[n]:
                                assert y is None
                                y = len(seq)
                                b = "E" + str(n)
                                if n != 7:
                                    A = scale(-1, A)
                                assert det(*cols(minus(A, ONE))) == 9 - n
                            else:
                                assert i[0] == "R" and z
                                b = "IV*"
                                A = scale(-1, A)
                            seq.append((b, A, None, cols(ONE)))
                        else:
                            b, A = ("I*", scale(-1, A)) if i == star else (len(c[i]), A)
                            seq.extend(local([(b, A)])[0])
                    assert y is not None and product_of(A for _, A, *_ in seq) == ONE
                    yield d, h, seq, y


def size(a):
    return {"I*": 4, "IV*": 3, "E6": 3, "E7": 2, "E8": 1}.get(a, a)


def surfaces(n):
    for d, h, seq, y in kernels(n):
        (B, C), t = cochains(seq, bases(seq, range(len(seq))))
        assert t == 1
        G, _ = form(seq, B, C)
        a, b, c = G
        r = index([v for _, M, _, _ in seq for v in cols(minus(M, ONE))])
        assert (a * c - b * b) * r * r == prod(size(t) for t, *_ in seq)
        ns = tuple(sorted(t for t, *_ in seq if isinstance(t, int)))
        yield (d, ns, r, G), h, seq, y


def expected(n):
    for roots, r, G in strata():
        if "E" + str(n) not in roots:
            continue
        rest = roots.copy()
        rest.remove("E" + str(n))
        stars = [t for t in rest if t[0] != "A"]
        if sorted(stars) not in ([], ["D5"], ["E6"], ["D5", "E6"]):
            continue
        d = (2 if "D5" in rest else 1) * (3 if "E6" in rest else 1)
        ns = [component(t) for t in rest if t[0] == "A"]
        m = 4 - 2 * len(stars)
        if len(ns) > m:
            continue
        yield d, tuple(sorted(ns + [1] * (m - len(ns)))), r, G


def records(n, split):
    for data, h, seq, y in surfaces(n):
        (B, C), t = cochains(seq, bases(seq, {y} if split else {}))
        if t != 1:
            yield data, h, "torsion", (), None
            continue
        orders = tuple(
            1 if split and j == y else size(x) for j, (x, *_) in enumerate(seq)
        )
        if local_orders(seq, B, C) != orders:
            yield data, h, "local", (), None
            continue
        if coinvariants(seq, B, C) != 1:
            yield data, h, "global", (), None
            continue
        (a, b, c), fs = form(seq, B, C)
        assert (a * c - b * b) * prod(size(t) for t, *_ in seq) == (
            (9 - n) if split else 1
        ) ** 2
        g, x, yy = reduced(seq, B, C)
        f0 = tuple(int(t * fs[0][0] / g[0]) for t in g)
        assert all(f0[i] * g[0] == g[i] * fs[0][0] for i in range(3))
        yield data, h, "ok", set(fs), (seq, y, f0, plus(*x, B, C), plus(*yy, B, C))


def test(seq, x):
    for (a, M, k, _), v in zip(seq, x):
        if a == "I*" and local_order(a, M, k, v, (0, 0)) == 4:
            return False
        if a == "IV*" and local_order(a, M, k, v, (0, 0)) > 1:
            return False
    return True


def e8_counts(records):
    tab = defaultdict(F)
    for (d, *_), h, tag, fs, (seq, y, f0, X, Y) in records:
        assert tag == "ok"
        for f in fs:
            for l, m in symmetries(f0, f):
                w = [
                    (a, b)
                    for a, b in second_columns(d)
                    if test(seq, plus(*add(scale(a, l), b, m), X, Y))
                ]
                assert len(w) == 1
                tab[d, f, w[0]] += F(1, 2 * h)
    assert all(t.denominator == 1 for t in tab.values())
    return tab


if __name__ == "__main__":
    from math import gcd

    from additive_diagrams import e8

    pairs = list(e8())
    assert len(pairs) == 19
    assert [(g, m, n, r) for g, i, j, m, n, l, k, r in pairs if g > 1] == [
        (2, 6, 4, (2, 3, 3)),
        (2, 6, 2, (2, 3, 3)),
        (3, 6, 3, (2, 2, 2)),
    ]
    for n in (6, 7, 8):
        S = list(surfaces(n))
        cd = {a for a, *_ in S}
        print(n, len(S), len(cd), len(set(expected(n))))
        assert cd == set(expected(n))
        for split in [True, False] if n < 8 else [True]:
            R = list(records(n, split))
            print(
                n,
                split,
                Counter((a[0], h, tag) for a, h, tag, *_ in R),
                stats([t for t in R if t[2] == "ok"]),
            )
    tab = e8_counts(R)
    assert stats(R) == (22, 17, 16, 13)
    assert Counter(w for (d, *_), w in tab.items() if d == 1) == {
        1: 11,
        2: 1,
        3: 1,
        4: 1,
    }
    assert tab[1, (1, 0, 1), (0, 0)] == 4
    assert len(pairs) * 2 * 4 == 152
    assert all(w == 1 for (d, *_), w in tab.items() if d != 1)
    assert [sum(gcd(t[0], d) == 1 for t in pairs) for d in (1, 2, 3)] == [19, 17, 18]
    for d in (1, 2, 3):
        print(
            d,
            stats([t for t in R if t[0][0] == d]),
            Counter(w for (t, *_), w in tab.items() if t == d),
        )
        print(
            [
                (k, v)
                for k, v in tab.items()
                if k[0] == d and v == max(w for (t, *_), w in tab.items() if t == d)
            ]
        )
