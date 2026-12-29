"""Arb computation of the angles at marked multiplicative cusps.

Python 3.12, python-flint 0.9.0. Signs allow an antiperiodic Fourier
expansion at an I_1* cusp, and a fixed R dart with lift of order three.
Run from the repository root with --check to verify distributed intervals.
"""

from functools import lru_cache
from itertools import combinations, groupby

from cusp_graphs import cycles
from elliptic_dessins import ONE, act, based_loops, minus
from flint import acb, acb_mat, arb, ctx
from mixed_fibres import DATA, marked
from modular_angles import ball, box
from semigroups import load
from semistable_symbols import add, det, scale

ctx.prec = 312
K = 28
J = 2 * K + 2
I = acb(0, 1)
TWO_PI_I = 2 * arb.pi() * I


def signs(graph):
    r, s, cs, star = graph
    neg = set() if star is None else set(cs[star])
    assert len(neg) <= 1
    eqs = [((1 << i) + (1 << j), 1) for i, j in enumerate(s) if i < j]
    eqs.extend(
        (sum(1 << i for i in a), 1 ^ (sum(s[i] in neg for i in a) % 2))
        for a in cycles(r)
    )
    basis = {}
    for u, rhs in eqs:
        while u:
            i = u.bit_length() - 1
            if i not in basis:
                basis[i] = u, rhs
                break
            a, b = basis[i]
            u ^= a
            rhs ^= b
        else:
            assert not rhs
    assert len(basis) == len(s) - len(cs) + 1
    x = 0
    for i in sorted(basis):
        u, rhs = basis[i]
        x |= (((u & x).bit_count() ^ rhs) & 1) << i
    assert all(((u & x).bit_count() & 1) == rhs for u, rhs in eqs)
    return tuple(1 - 2 * ((x >> i) & 1) for i in range(len(s)))


def mode_data(graph):
    _, _, cs, star = graph
    data = {}
    lo = 0
    for i, c in enumerate(cs):
        w = len(c)
        for j, d in enumerate(c):
            data[d] = (lo, (w, j, i == star))
        lo += K * w
    return data


@lru_cache(None)
def grids(w, j, neg):
    x = [arb(2 * i + 1 - J) / (2 * J) for i in range(J)]
    z = [v + I / 2 for v in x]
    left = acb_mat(K * w, J)
    right = acb_mat(J, K * w)
    for t in range(J):
        v0 = acb(-(x[t] + j) / w).exp_pi_i()
        u0 = ((-1 / z[t] + j - I / 2) / w).exp_pi_i()
        v, u = v0**2, u0**2
        a = (v0 if neg else v) / (J * arb(w))
        b = (u0 if neg else u) / z[t] ** 3
        for m in range(K * w):
            left[m, t] = a
            right[t, m] = b
            a *= v
            b *= u
    return left, right


def solve(graph):
    eps = signs(graph)
    s = graph[1]
    data = mode_data(graph)
    n = len(s) * K
    A = acb_mat(n, n)
    for m in range(n):
        A[m, m] = 1
    for d, e in enumerate(s):
        l, p = data[d]
        l1, q = data[e]
        v = grids(*p)[0] * grids(*q)[1]
        for a in range(K * p[0]):
            for b in range(K * q[0]):
                A[l + a, l1 + b] = A[l + a, l1 + b] + eps[d] * v[a, b]
    rhs = acb_mat(n, 2)
    rhs[0, 0] = 1
    for i in range(1, n):
        A[0, i] = 0
        rhs[i, 1] = ball(arb("1e-70"))
    A[0, 0] = 1
    X = A.solve(rhs, algorithm="precond")
    x = max(X[i, 0].abs_upper() for i in range(n))
    y = max(X[i, 1].abs_upper() for i in range(n))
    assert x < 100 and y < arb("1e-8"), (x, y)
    return [X[i, 0] + 10**6 * X[i, 1] for i in range(n)]


def integrals(graph, B):
    s = graph[1]
    eps = signs(graph)
    data = mode_data(graph)
    fi = []
    for d in range(len(s)):
        l, (w, j, neg) = data[d]
        root = ((2 * j + I) / (2 * w)).exp_pi_i()
        g = root if neg else root**2
        t0 = t1 = acb(0)
        for m in range(1, K * w + 1):
            a = 2 * w / (TWO_PI_I * (2 * m - neg))
            v = B[l + m - 1] * g * a
            t0 += v * (I - a)
            t1 += v
            g *= root**2
        error = ball(arb("1e-64"))
        fi.append((t0 + error, t1 + error))
    return [
        (fi[d][0] + eps[d] * fi[e][1], fi[d][1] - eps[d] * fi[e][0])
        for d, e in enumerate(s)
    ]


def vertices(graph, P):
    r, s, cs, _ = graph
    eps = signs(graph)
    data = {}

    def visit(d, a, b, sign, y):
        (i,) = [i for i, c in enumerate(cs) if d in c]
        if i in data:
            return
        data[i] = (a, y)
        c = cs[i]
        for j in range(len(c)):
            e = c[(c.index(d) + j) % len(c)]
            r = add(b, j, a)
            new = add(add(y, sign * P[e][0], a), sign * P[e][1], r)
            visit(s[e], r, scale(-1, a), sign * eps[e], new)

    visit(0, (1, 0), (0, 1), 1, (acb(0), acb(0)))
    return [data[i] if isinstance(i, int) else None for i, A in based_loops(r, s, cs)]


def relative(seq, y, f0, X, Y, T):
    vals = []
    for (kind, M, k, _), V in zip(seq, T):
        if V is None:
            assert kind == "IV*"
            continue
        assert not det(V[0], k)
        vals.extend(act(minus(ONE, M), add(V[1], -1, T[y][1])))
    # The elliptic loop, if present, is determined by the relation.
    z = [act(minus(M, ONE), seq[y][2]) for _, M, _, _ in seq]
    Q = [
        (*x,)
        for x in zip(
            *[
                [a for (_, _, k, _), q in zip(seq, L) if k is not None for a in q]
                for L in (X, Y, z)
            ]
        )
    ]
    assert len(Q) == len(vals)
    for rows in combinations(range(len(vals)), 3):
        A = acb_mat([list(Q[i]) for i in rows])
        if 0 not in A.det():
            a, b, c = A.solve(acb_mat([[vals[i]] for i in rows])).entries()
            break
    else:
        raise ValueError("rank")
    assert all(0 in x * a + v * b + t * c - w for (x, v, t), w in zip(Q, vals))
    r = b / a
    assert 0 not in a and 0 not in r.imag
    assert 0 in f0[0] + f0[1] * r + f0[2] * r**2
    s2 = (c / a).imag / r.imag
    s1 = (c / a).real - s2 * r.real
    return s1, s2


def compute(items):
    graph = items[0][3]
    T = vertices(graph, integrals(graph, solve(graph)))
    for (idx, y), _, seq, _, f0, X, Y, _ in items:
        a, b = relative(seq, y, f0, X, Y, T)
        yield idx, y, box(a, 192), box(b, 192)


if __name__ == "__main__":
    import json
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--part", metavar=("I", "N"), type=int, nargs=2, default=(0, 1))
    args = parser.parse_args()
    i, n = args.part
    assert 0 <= i < n
    if args.check:
        ref = {key: region for key, region in load(DATA).items() if key[0] % n == i}
    for no, group in groupby(marked(), lambda t: t[0][0]):
        if no % n != i:
            continue
        entries = list(compute(list(group)))
        if args.check:
            for idx, num, (x, X), (y, Y) in entries:
                a, b, c, d = ref.pop((idx, num))
                assert a <= x <= X <= b and c <= y <= Y <= d, (idx, num)
            print("Verified", no, len(entries), flush=True)
        else:
            print(json.dumps(entries), flush=True)
    if args.check:
        assert not ref, ref
