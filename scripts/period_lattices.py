"""Integral parabolic cochains with local residue conditions.

In each slot supply a basis of the allowed sublattice of W (containing
(M-1)W). At least one M-1 must have rank two. Return cocycles representing
a basis modulo torsion, together with the order of the torsion subgroup.
Python 3.8+, standard library.
"""

from math import gcd

from elliptic_dessins import ONE, act, cols, minus, mul
from semistable_symbols import add, det, index, kernel, scale, unit


def adj(A):
    a, b, c, d = A
    return d, -b, -c, a


def pairs(row):
    return list(zip(row[::2], row[1::2]))


def cochains(seq, bases):
    assert len(bases) == len(seq)
    columns = []
    prefix = ONE
    Dlist = []
    for (_, M, _, _), vectors in zip(seq, bases):
        D = minus(M, ONE)
        Dlist.append(D)
        if det(*cols(D)):
            assert len(vectors) == 2 and abs(det(*vectors)) == index(
                [*cols(D), *vectors]
            )
        else:
            (v,) = vectors
            assert all(det(v, w) == 0 for w in cols(D))
            assert all(gcd(*w) % gcd(*v) == 0 for w in cols(D))
        for v in vectors:
            columns.append((v, act(prefix, v)))
        prefix = mul(prefix, M)
    assert len(columns) == 6 and prefix == ONE
    rows = [unit(i, 6) for i in range(6)]
    for a in range(2):
        _, rows = kernel(
            [sum(col[a] * x for (_, col), x in zip(columns, r)) for r in rows], rows
        )
    B = []
    for r in rows:
        values = []
        it = iter(zip(r, columns))
        for vectors in bases:
            x = (0, 0)
            for _ in vectors:
                t, (v, _) = next(it)
                x = add(x, t, v)
            values.extend(x)
        B.append(tuple(values))

    # Clear denominators, subtract a rational coboundary to vanish at pivot.
    i = next(j for j, D in enumerate(Dlist) if det(*cols(D)))
    d = det(*cols(Dlist[i]))

    def normalize(r):
        v = act(adj(Dlist[i]), pairs(r)[i])
        return tuple(
            t for x, D in zip(pairs(r), Dlist) for t in add(scale(d, x), -1, act(D, v))
        )

    lifts = []
    for _ in range(2):
        cols0 = list(zip(*(normalize(r) for r in B)))
        t = next(col for col in cols0 if any(col))
        x, B = kernel(t, B)
        lifts.append(pairs(x))
    assert len(B) == 2 and all(not any(normalize(r)) for r in B)
    m = abs(det(*(pairs(r)[i] for r in B)))
    assert abs(d) % m == 0
    return tuple(lifts), abs(d) // m


def local_order(kind, M, k, x, y):
    if isinstance(kind, int):
        u = x[0] if k[0] else x[1]
        v = y[0] if k[0] else y[1]
        t = k[0] or k[1]
        assert scale(u // t, k) == x and scale(v // t, k) == y
        return kind // gcd(gcd(u // t, v // t), kind)
    D = cols(minus(M, ONE))
    return abs(det(*D)) // index([*D, x, y])


def local_orders(seq, B, C):
    return tuple(
        local_order(kind, M, k, x, y) for (kind, M, k, _), x, y in zip(seq, B, C)
    )


def coinvariants(seq, B, C):
    return index(
        [
            v
            for (_, M, _, _), x, y in zip(seq, B, C)
            for v in (*cols(minus(M, ONE)), x, y)
        ]
    )
