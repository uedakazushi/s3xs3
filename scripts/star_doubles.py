"""Two components of multiplicity two above I_N^*. Integer verification.

Python 3.8+, standard library. A local split at the marked star permits
the unique cocycle representative that vanishes on its peripheral word.
"""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import gcd, prod

from cm_orders import component, lcm_of, reduced, strata
from elliptic_cm import squarefree_part
from elliptic_dessins import (
    ONE,
    act,
    cols,
    coverings,
    minus,
    mul,
    orbits,
    star_loops,
)
from semistable_symbols import add, det, index, kernel, scale
from semistable_torsion import size, wedge


def primitive(A):
    for v in cols(A):
        g = gcd(*v)
        if g:
            return tuple(t // g for t in v)
    raise ValueError(A)


def local(seq):
    z = []
    N = 0
    for kind, M in seq:
        D = minus(M, ONE)
        if kind == "I*":
            diff = add(M, 1, ONE)
            k = primitive(diff)
            N = reduce(gcd, diff)
            assert all(
                add(scale(-1, v), -N * det(k, v), k) == w
                for v, w in zip(cols(ONE), cols(M))
            )
            vectors = ()
        elif kind == "IV*":
            assert det(*cols(D)) == 3
            vectors = cols(ONE)
            k = None
        else:
            k = primitive(D)
            assert all(
                add(v, kind * det(k, v), k) == w for v, w in zip(cols(ONE), cols(M))
            )
            vectors = (k,)
        z.append((kind, M, k, vectors))
    return z, N


def integral(z, root):
    columns = []
    prefix = ONE
    for kind, M, k, vectors in z:
        local_basis = cols(minus(M, ONE)) if root and kind == "IV*" else vectors
        for v in local_basis:
            v = scale(kind, v) if root and isinstance(kind, int) else v
            columns.append((v, act(prefix, v)))
        prefix = mul(prefix, M)
    assert len(columns) == 4 and prefix == ONE
    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    for j in (0, 1):
        _, basis = kernel(
            [sum(a * w[j] for a, (_, w) in zip(b, columns)) for b in basis], basis
        )
    result = []
    for b in basis:
        vals = []
        it = iter(zip(b, columns))
        for _, _, _, vectors in z:
            x = (0, 0)
            for _ in vectors:
                a, (v, _) = next(it)
                x = add(x, a, v)
            vals.append(x)
        result.append(vals)
    return result


def local_primitive(kind, M, k, x):
    if isinstance(kind, int):
        i = 0 if k[0] else 1
        assert x == scale(x[i] // k[i], k)
        return F(x[i], kind * k[i])
    a, b = cols(minus(M, ONE))
    d = det(a, b)
    return F(det(x, b), d), F(det(a, x), d)


def cup(z, B, C):
    prev = (0, 0)
    prefix = ONE
    q = F(0)
    for (kind, M, k, _), x, y in zip(z, B, C):
        w = act(prefix, y)
        q += det(prev, w)
        a = local_primitive(kind, M, k, x)
        if isinstance(kind, int):
            q += kind * a * local_primitive(kind, M, k, y)
        else:
            q -= det(a, y)
        prev = add(prev, 1, act(prefix, x))
        prefix = mul(prefix, M)
    assert prev == (0, 0)
    return q


def form(z, B, C):
    a, b, c = cup(z, B, B), cup(z, B, C), cup(z, C, C)
    assert b == cup(z, C, B)
    if a < 0:
        a, b, c = -a, -b, -c
    assert a * c > b * b
    t = lcm_of(x.denominator for x in (a, b, c))
    A, D, E = int(t * a), int(2 * t * b), int(t * c)
    r = F(reduce(gcd, (A, D, E)), t)
    g = reduced(A, D, E)
    return (r * g[0], abs(r * g[1]) / 2, r * g[2]), (g, reduced(A, -D, E))


def preconditions(z, B, C):
    vecs = []
    onto = True
    for (kind, M, k, vectors), x, y in zip(z, B, C):
        D = cols(minus(M, ONE))
        if kind == "I*":
            assert x == y == (0, 0)
            vecs.extend(D)
        elif kind == "IV*":
            onto &= index([*D, x, y]) == 1
            vecs.extend(vectors)
        else:
            onto &= reduce(gcd, (*x, *y), kind) == 1
            vecs.append(k)
    return index(vecs) == 1 and onto


def exterior(z, B, C):
    base = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    rows = []
    for (kind, M, k, _), x, y in zip(z, B, C):
        p, q = cols(M)
        w = [p + (0, 0), q + (0, 0), x + (1, 0), y + (0, 1)]
        rows.extend(
            minus(wedge(w[i], w[j]), wedge(base[i], base[j]))
            for i, j in combinations(range(4), 2)
        )
        if kind == "I*":
            rows.extend(wedge(e, k + (0, 0)) for e in base[2:])
            rows.append(wedge(*base[2:]))
    return size(rows)


def obstruction(z, B, C):
    (k,) = (k for kind, _, k, _ in z if kind == "I*")
    if any(det(k, w) % 2 for _, M, _, _ in z for w in cols(minus(M, ONE))):
        return None
    v = {(det(k, x) % 2, det(k, y) % 2) for x, y in zip(B, C)}
    v.discard((0, 0))
    return len(v)


def examples():
    for triple in (0, 1):
        for r, s, c, aut in coverings(18 - 8 * triple, triple):
            for j, h in orbits(c, aut):
                z, N = local(star_loops(r, s, c, j))
                assert N == len(c[j])
                ns = tuple(sorted(n for n, *_ in z if isinstance(n, int)))
                mw = index([v for _, M, _, _ in z for v in cols(minus(M, ONE))])
                gram, _ = form(z, *integral(z, True))
                a, b, d = gram
                assert (a * d - b * b) * mw**2 == 4 * prod(ns) * 3**triple
                yield (triple, N, ns, mw, gram), h, z


def expected():
    for roots, h, G in strata():
        ds = [int(r[1:]) - 4 for r in roots if r[0] == "D"]
        if len(ds) != 1 or ds[0] == 0 or any(r[0] == "E" and r != "E6" for r in roots):
            continue
        tr = roots.count("E6")
        if tr > 1:
            continue
        ns = [component(r) for r in roots if r[0] == "A"]
        if len(ns) > 4 - 2 * tr:
            continue
        ns = tuple(sorted(ns + [1] * (4 - 2 * tr - len(ns))))
        yield tr, ds[0], ns, h, G


def records(*, with_cycles=False):
    for data, h, z in examples():
        tr, _, ns, _, _ = data
        B, C = integral(z, False)
        if not preconditions(z, B, C):
            yield data, h, "local", (), None
            continue
        o = obstruction(z, B, C)
        t = exterior(z, B, C)
        assert t == (2 if o is not None and o < 2 else 1), (data, o, t)
        if t > 1:
            yield data, h, "torsion", (), o
            continue
        (a, b, c), fs = form(z, B, C)
        assert (a * c - b * b) * prod(ns) * 3**tr == 4
        yield data, h, "ok", fs, (z, B, C) if with_cycles else o


def stats(rows):
    fs = {f for t in rows for f in t[3]}
    discs = {4 * a * c - b * b for a, b, c in fs}
    fields = {squarefree_part(d) for d in discs}
    return len(rows), len(fs), len(discs), len(fields)


def test_fibre_actions():
    # a,b specify the image of the involution in E[2].  Check phases on
    # component i: 2h = 1-aN + ... modulo 4N at the nodes, and h mod 2 on
    # C* x C*.  A power of the rotation changes the product by an even step.
    for N, a, b in product(range(1, 15), range(2), range(2)):
        node = b == 0 and any((1 + a * N - 2 * h) % (4 * N) == 0 for h in range(2 * N))
        assert node == (b == 0 and N * a % 2 == 1)
        fixed = []
        for i in range(2):
            if b == 1 and (a - i) % 2 == 0:
                # Products in units of exp(2 pi i/(4N)).
                ps = {(2 * h - 1 - a * N) % (4 * N) for h in range(2 * N)}
                assert len({p % 4 for p in ps}) == 2
                assert {(2 * N * i - p) % (4 * N) for p in ps} == ps
                assert all((2 * N * i - 2 * p) % 4 == 2 for p in ps)
                fixed.append(i)
        assert fixed == ([a] if b else [])


if __name__ == "__main__":
    rows = list(records())
    actual = {t[0] for t in rows}
    assert actual == set(expected()) and len(actual) == 100
    weights = Counter()
    for (tr, N, ns, mw, gram), h, status, forms, obs in rows:
        if status != "ok":
            continue
        for f in forms:
            units = {(1, 0, 1): 4, (1, 1, 1): 6}.get(f, 2)
            assert units % (2 * h) == 0
            if tr and units != 2:
                assert N == 8 and ns == (1, 1) and units == 6
            # Conjugate diagrams occur in pairs (or are isomorphic).
            weights[tr, f] += F(units, 4 * h)
    assert all(w.denominator == 1 for w in weights.values())
    print("triple N total local torsion good E disc fields half-cycle")
    for tr in (0, 1):
        for N in range(1, 15):
            a = [t for t in rows if t[0][:2] == (tr, N)]
            if not a:
                continue
            good = [t for t in a if t[2] == "ok"]
            print(
                tr,
                N,
                len(a),
                *(sum(t[2] == s for t in a) for s in ("local", "torsion")),
                *stats(good),
                sum(t[4] is not None for t in good),
            )
        print(
            "Subtotal", tr, stats([t for t in rows if t[0][0] == tr and t[2] == "ok"])
        )
        print(
            "Semigroup counts before the triple-fibre condition",
            Counter(int(k) for (i, f), k in weights.items() if i == tr),
        )
    good = [t for t in rows if t[2] == "ok"]
    assert len(rows) == 122 and stats(good) == (94, 62, 35, 20)
    assert Counter(t[1] for t in good) == {1: 83, 2: 10, 3: 1}
    assert weights[0, (1, 0, 1)] == max(weights.values()) == 10
    fixed = Counter()
    for (tr, N, ns, mw, G), h, z in examples():
        B, C = integral(z, False)
        if not preconditions(z, B, C) or exterior(z, B, C) > 1:
            continue
        if obstruction(z, B, C) is not None:
            k = next(k for kind, _, k, _ in z if kind == "I*")
            n_id = sum(det(k, w) % 2 == 0 for n, _, w, _ in z if isinstance(n, int))
            assert n_id <= 1
            fixed["other" if n_id else "empty"] += 1
        elif N % 2:
            fixed["star"] += 1
        else:
            fixed["variable"] += 1
    assert fixed == {"other": 9, "empty": 1, "star": 56, "variable": 28}
    print("Fixed sets", fixed)
    test_fibre_actions()
    print("Total", stats(good))
    from semistable import enumerate_data

    old = {t[4] for t in enumerate_data()}
    new = {f for t in good for f in t[3]}
    assert len(new - old) == 28
    print("New relative to the semistable list:", len(new - old))
