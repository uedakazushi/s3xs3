"""A reducible doubled NC fibre with a self-intersection. Python 3.8+."""

from collections import Counter
from fractions import Fraction as F
from math import prod

from elliptic_dessins import ONE, act, minus
from period_lattices import cochains, coinvariants, local_orders
from semistable_symbols import add, det, egcd, scale
from star_doubles import examples, exterior, form, stats
from star_doubles import records as star_records


def basis(k):
    d, x, y = egcd(*k)
    assert d == 1
    return (-y, x)


def lifted(seq, X):
    # Change representative so that the peripheral at I* takes value 0 or k.
    (i,) = [j for j, (kind, *_) in enumerate(seq) if kind == "I*"]
    _, A, k, _ = seq[i]
    t = det(k, X[i])
    assert t % 2 == 0
    b = basis(k)
    w = scale(t // 2, b)
    h = det(add(X[i], 1, act(minus(A, ONE), w)), b)
    w = add(w, h // 2, k)
    ans = [add(x, 1, act(minus(M, ONE), w)) for x, (_, M, _, _) in zip(X, seq)]
    assert ans[i] in ((0, 0), k)
    return ans


def records(*, with_cycles=False):
    for data, h, seq in examples():
        tr, _, ns, _, _ = data
        bases = [
            (k, scale(2, basis(k))) if kind == "I*" else vs for kind, _, k, vs in seq
        ]
        (B, C), torsion = cochains(seq, bases)
        required = tuple(2 if n == "I*" else 3 if n == "IV*" else n for n, *_ in seq)
        if torsion != 1:
            yield data, h, "torsion", (), None
            continue
        if local_orders(seq, B, C) != required:
            yield data, h, "local", (), None
            continue
        if coinvariants(seq, B, C) != 1:
            yield data, h, "global", (), None
            continue
        B, C = lifted(seq, B), lifted(seq, C)
        assert exterior(seq, B, C) == 1
        (a, b, c), forms = form(seq, B, C)
        assert (a * c - b * b) * 3**tr * prod(ns) == 1
        yield data, h, "ok", forms, (seq, B, C) if with_cycles else None


def weights(rows):
    result = Counter()
    for (tr, N, ns, mw, G), h, status, forms, _ in rows:
        if status != "ok":
            continue
        for f in forms:
            units = {(1, 0, 1): 4, (1, 1, 1): 6}.get(f, 2)
            assert units % (2 * h) == 0
            result[tr, f] += F(units, 4 * h)
    assert all(x.denominator == 1 for x in result.values())
    return result


if __name__ == "__main__":
    R = list(records())
    print(Counter((t[0][0], t[2]) for t in R))
    good = [t for t in R if t[2] == "ok"]
    for n in range(1, 15):
        print(n, stats([t for t in good if t[0][1] == n]))
    print("All", stats(good))
    for tr in (0, 1):
        s = [t for t in good if t[0][0] == tr]
        print(tr, stats(s))
    print(Counter((t[0][3], t[1]) for t in good))
    from semistable import enumerate_data

    assert stats(good) == (92, 48, 31, 20)
    assert Counter((t[0][0], t[2]) for t in R) == {
        (0, "ok"): 80,
        (0, "local"): 2,
        (0, "torsion"): 28,
        (1, "ok"): 12,
    }
    square = (1, 0, 1)
    assert all(t[0][0] == 0 and t[1] == 2 for t in good if square in t[3])
    plain = list(star_records())
    tri = weights(good)
    total = tri + weights(plain)
    for w in (tri, total):
        for tr in (0, 1):
            print("weights", tr, Counter(int(u) for (a, f), u in w.items() if a == tr))
    assert max(tri.values()) == tri[0, square] == 9
    assert max(total.values()) == total[0, square] == 19
    assert max(w for (a, f), w in total.items() if a == 0 and f != square) <= 9
    assert max(w for (a, f), w in total.items() if a == 1) <= 5
    st = {f for t in plain for f in t[3]}
    prev = {t[4] for t in enumerate_data()} | st
    fs = {f for t in good for f in t[3]}
    assert len(prev) == 414 and len(prev | fs) == 420
    print(len(prev | fs), sorted(fs - prev))
