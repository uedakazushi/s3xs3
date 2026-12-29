"""Semigroups of the remaining additive fibres, and the joint maximum.
Python 3.8+, standard library.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F

from additive_kernels import e8_counts, records
from exceptional_fibres import matrices, weights1
from semigroups import symmetries
from semistable_symbols import add, scale
from star_doubles import stats
from star_primitives import valid


def red(t, n):
    return tuple(x % n for x in t)


def w_star(items):
    W = defaultdict(Counter)
    for ((i, tag, (d, N, *_), aut), sz, t, forms, (z, y, f0, X, Y)), P in items:
        if d != 1:
            continue
        for f in forms:
            for l, m in symmetries(f0, f):
                for A, B in matrices(4):
                    x, y = (add(scale(a, l), b, m) for a, b in (A, B))
                    for r, s, two in ((y, x, False), (y, x, True), (x, y, True)):
                        U = red(add(scale(1 + two, r), 1, s), 4)
                        V = red(r, 4)
                        no = P.get((U, V), (0, 0))[int(two)]
                        W[f][A, B] += F(no, 2 * aut)
    assert all(v.denominator == 1 for T in W.values() for v in T.values())
    return W


def old_union():
    from mixed_fibres import records as mix
    from mixed_fibres import union

    fs = union(list(mix()))
    for n in (6, 7):
        for j in (True, False):
            fs |= {f for t in records(n, j) for f in t[3]}
    assert len(fs) == 494 and (1, 0, 3) in fs
    return fs


def moving_involutions():
    from semigroups import allowed, load, residue
    from semigroups import records as marked

    boxes = load()
    result = {}
    for key, (N, h, e, _), f, _, tests, _ in marked():
        if e == 1:
            continue
        assert e == 2
        a, b = residue(boxes[key], 2)
        assert (a, b) in ((0, 1), (1, 1))
        assert all(
            allowed(h, tests, x, y) == (x % 5 != 0 if h == 5 else x % 6 in (1, 5))
            for x in range(h)
            for y in range(h)
        )
        result[f] = (N, h, a, b)
    assert result == {
        (4, 0, 5): (10, 5, 1, 1),
        (1, 0, 20): (10, 5, 0, 1),
        (2, 0, 3): (12, 6, 1, 1),
    }
    print("Moving involutions", result)


def show():
    moving_involutions()
    I = valid()
    V = w_star(I)
    print(
        "maxD", sorted(((max(t.values()), f) for f, t in V.items()), reverse=True)[:10]
    )
    W6 = weights1(6)
    W7 = weights1(7)
    W8 = {
        f: 38 * w
        for (d, f, t), w in e8_counts(list(records(8, True))).items()
        if d == 1
    }
    A = {}
    for f in set(W6) | set(W7) | set(W8) | set(V):
        j = W8.get(f, 0) + max(W6[f].values(), default=0)
        A[f] = [j + W7[f][red(X, 2), red(Y, 2)] + V[f][X, Y] for X, Y in matrices(4)]
    print("joint", sorted(((max(t), f) for f, t in A.items()), reverse=True)[:10])
    sq = (1, 0, 1)
    print("square", Counter(V[sq].values()), "test", V[sq][(0, 3), (1, 3)])
    print(
        "square even",
        Counter(V[sq][X, Y] for X, Y in matrices(4) if sum(X + Y) % 2 == 0),
    )
    print(
        "square odd",
        Counter(V[sq][X, Y] for X, Y in matrices(4) if sum(X + Y) % 2 == 1),
    )
    assert sorted([max(t) for t in A.values()], reverse=True)[:5] == [
        230,
        142,
        113,
        113,
        97,
    ]
    assert V[sq][(0, 3), (1, 3)] == max(t for T in V.values() for t in T.values()) == 62
    assert Counter(V[sq].values()) == {62: 16, 61: 16, 44: 4, 43: 8, 42: 4}
    assert (
        W6[sq][(0, 2), (1, 0)]
        + W7[sq][(0, 1), (1, 1)]
        + W8[sq]
        + V[sq][(0, 3), (1, 3)]
        + 63
        == 293
    )
    for d, M in ((2, 6), (3, 4), (6, 1)):
        other = Counter()
        for ((i, tag, (d0, *_), aut), sz, t, forms, _), P in I:
            if d0 == d:
                for f in forms:
                    other[f] += {(1, 0, 1): 2, (1, 1, 1): 3}.get(f, 1)
        assert max(other.values()) == M
    G = old_union()
    H = {f for t, p in I for f in t[3]}
    assert stats([(0, 0, 0, G | H)]) == (1, 503, 133, 35)
    print("union", stats([(0, 0, 0, G | H)]), sorted(H - G))


if __name__ == "__main__":
    show()
