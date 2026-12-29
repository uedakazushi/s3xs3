"""The remaining starred poles: cochains, fillings and semigroups.
A primitive pair is ordered as (1,1) with positive orientation, or (2,1).
Python 3.8+ standard library.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod

from cm_orders import component, strata
from elliptic_dessins import (
    ONE,
    based_loops,
    cols,
    coverings,
    minus,
    orbits,
    product_of,
)
from folded_cycles import basis
from mixed_fibres import bases, plus, reduced
from period_lattices import cochains, coinvariants, local_order, local_orders
from semistable_symbols import add, det, index, scale
from star_doubles import form, local, stats
from star_pairs import explicit, types


def kernels():
    for d in (1, 2, 3, 6):
        w = int(d % 2 == 0)
        z = int(d % 3 == 0)
        for r, s, t, aut in coverings(18 - 6 * w - 8 * z, z):
            assert len(t) == 5 - w - 2 * z
            for j, h in orbits(t, aut):
                marks = (
                    [
                        x
                        for x, c in enumerate(t)
                        if len(c) == 1
                        and x != j
                        and min(f[c[0]] for f in aut if f[t[j][0]] in t[j]) == c[0]
                    ]
                    if w
                    else [None]
                )
                for star in marks:
                    seq = []
                    y = None
                    for i, M in based_loops(r, s, t):
                        if isinstance(i, tuple):
                            assert i[0] == "R" and z
                            seq.extend(local([("IV*", scale(-1, M))])[0])
                        elif i == j or i == star:
                            if i == j:
                                y = len(seq)
                            seq.extend(local([("I*", scale(-1, M))])[0])
                        else:
                            seq.extend(local([(len(t[i]), M)])[0])
                    assert y is not None and product_of(M for _, M, *_ in seq) == ONE
                    yield d, len(t[j]), 1 if w else h, seq, y


def order(x):
    return 4 if x == "I*" else 3 if x == "IV*" else x


def expected():
    for roots, r, G in strata():
        ds = [int(x[1:]) - 4 for x in roots if x[0] == "D"]
        es = [x for x in roots if x[0] == "E"]
        if es not in ([], ["E6"]) or not ds or 0 in ds or len(ds) > 2:
            continue
        if len(ds) == 2:
            if 1 not in ds:
                continue
            ds.remove(1)
            d = 2
        else:
            d = 1
        if es:
            d *= 3
        m = 4 - 2 * (int(d % 2 == 0) + len(es))
        ns = [component(t) for t in roots if t[0] == "A"]
        if len(ns) > m:
            continue
        yield d, ds[0], tuple(sorted(ns + [1] * (m - len(ns)))), r, G


def surfaces():
    for d, N, h, seq, y in kernels():
        (B, C), torsion = cochains(seq, bases(seq, range(len(seq))))
        assert torsion == 1
        gram, _ = form(seq, B, C)
        a, b, c = gram
        r = index([v for _, A, *_ in seq for v in cols(minus(A, ONE))])
        assert (a * c - b * b) * r * r == prod(order(kind) for kind, *_ in seq)
        ns = tuple(sorted(t for t, *_ in seq if isinstance(t, int)))
        yield (d, N, ns, r, gram), h, seq, y


def choices(seq, y, N):
    _, M, a, _ = seq[y]
    b = basis(a)
    yield "0", cols(minus(M, ONE)), 1
    yield "a", (a, scale(2, b)), 2
    if N % 2 == 0:
        yield "b", (scale(2, a), b), 2
        yield "ab", (scale(2, a), add(a, 1, b)), 2
    yield "D", cols(ONE), 4


def generate_records():
    for i, (data, h, seq, y) in enumerate(surfaces()):
        _d, N, _ns, _r, _gram = data
        for tag, base, sz in choices(seq, y, N):
            bb = bases(seq, [])
            bb[y] = base
            (B, C), torsion = cochains(seq, bb)
            info = i, tag, data, h
            if torsion != 1:
                yield info, sz, "torsion", (), None
                continue
            if local_orders(seq, B, C) != tuple(
                sz if j == y else order(t) for j, (t, *_) in enumerate(seq)
            ):
                yield info, sz, "local", (), None
                continue
            if coinvariants(seq, B, C) != 1:
                yield info, sz, "global", (), None
                continue
            (a, b, c), fs = form(seq, B, C)
            assert (a * c - b * b) * prod(order(t) for t, *_ in seq) == (4 // sz) ** 2
            g, x, yy = reduced(seq, B, C)
            f0 = tuple(int(t * fs[0][0] / g[0]) for t in g)
            assert all(f0[j] * g[0] == g[j] * fs[0][0] for j in range(3))
            yield info, sz, "ok", set(fs), (seq, y, f0, plus(*x, B, C), plus(*yy, B, C))


@lru_cache(None)
def records():
    return list(generate_records())


def val(a, N, v):
    x = det(v, basis(a))
    y = det(a, v)
    return 2 * ((x - N * (y // 2)) % 2) + y % 2


def onset(z, V, y, even_only=False):
    for j, ((n, M, k, _), v) in enumerate(zip(z, V)):
        if j == y:
            continue
        if n == "I*" and local_order(n, M, k, v, (0, 0)) == 4:
            return False
        if not even_only and n == "IV*" and local_order(n, M, k, v, (0, 0)) != 1:
            return False
    return True


def verify(z, U):
    return (
        index([v for (_, M, *_), x in zip(z, U) for v in (*cols(minus(M, ONE)), x)])
        == 1
    )


def permitted(record):
    (_i, _tag, (d, N, _, h, _), _aut), _sz, t, _forms, stuff = record
    if t != "ok":
        return {}
    z, y, _f, X, Y = stuff
    a = z[y][2]
    # Cusp group has exponent dividing 4, the second column is constrained mod d.
    ans = {}
    for u, v in (
        (u, v)
        for u in product(range(4), repeat=2)
        for v in product(range(4), repeat=2)
        if det(u, v) % 2
    ):
        U = plus(*u, X, Y)
        V = plus(*v, X, Y)
        c, q = (val(a, N, w[y]) for w in (U, V))
        if h > 1 and not verify(z, U):
            continue
        if d % 2 == 0 and not onset(z, V, y, True):
            continue
        # Any constraint modulo 3 is independent, by CRT.
        no = types(N, c, q)
        assert no == explicit(N, c, q)
        if sum(no) > 0:
            ans[u, v] = no
    return ans


@lru_cache(None)
def valid():
    return [(r, p) for r in records() if (p := permitted(r))]


def first():
    S = list(surfaces())
    print("S", len(S), Counter(data[0] for data, *_ in S))
    observed = {a for a, *_ in S}
    print("expected", len(set(expected())), len(observed), observed ^ set(expected()))
    assert observed == set(expected()) and len(observed) == 111
    assert Counter(data[0] for data, *_ in S) == {1: 110, 2: 14, 3: 12, 6: 1}
    R = records()
    print(Counter((t[0][2][0], t[2]) for t in R))
    print(
        "lost",
        Counter((r[0][2][0], r[0][1]) for r in R if r[2] == "ok" and not permitted(r)),
    )
    for d in (1, 2, 3, 6, 0):
        A = [r for r, p in valid() if not d or r[0][2][0] == d]
        print("d", d, stats(A), len({r[0][0] for r in A}), Counter(r[0][1] for r in A))
    print(Counter((r[0][2][0], r[0][1], r[0][3]) for r, p in valid()))
    ok = valid()
    assert len(ok) == 352 and sum(len(p) for r, p in ok) == 28856
    assert stats([r for r, p in ok]) == (352, 136, 59, 20)
    assert Counter(r[0][2][0] for r, p in ok) == {1: 272, 2: 37, 3: 40, 6: 3}
    assert all(
        r[0][1] == "D" and r[0][2][1] % 2 == 0
        for r in R
        if r[2] == "ok" and not permitted(r)
    )
    for (i, tag, (d, N, ns, h, G), l), sz, status, fs, _ in R:
        if tag in ("b", "ab") and l == 2 and (N // 2) % 2:
            (twin,) = [
                r
                for r in R
                if r[0][0] == i and r[0][1] in ("b", "ab") and r[0][1] != tag
            ]
            assert twin[2] == status and twin[3] == fs
    return R


if __name__ == "__main__":
    first()
