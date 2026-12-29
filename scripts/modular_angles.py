"""Certified relative periods of semistable extremal elliptic K3 surfaces.

Python 3.12 and python-flint 0.9.0 (Arb). Use --check to compare with the saved certificate. Run without -O.
Fourier series over all cusps are solved simultaneously. Truncation errors
are included *before* solving, and the normalization is checked a posteriori.
"""

from functools import lru_cache
from itertools import combinations

from cusp_graphs import cusps, maps, signs
from flint import acb, acb_mat, arb, ctx
from semigroups import ORDER, load, redbasis
from semistable_symbols import (
    add,
    det,
    gquot,
    parabolic,
    peripherals,
    quotients,
    relation,
    scale,
)
from semistable_torsion import characters

# A wider range is used only when required by the target arithmetic bounds.
REFINE = {3, 8, 15, 38, 53, 62, 97, 120}
I = acb(0, 1)


def ball(radius):
    x = arb(0, radius)
    return acb(x, x)


def mode_data(s, K):
    data = {}
    lo = 0
    for c in cusps(s):
        w = len(c)
        for j, d in enumerate(c):
            data[d] = (lo, w, j)
        lo += K * w
    return data


@lru_cache(None)
def grids(w, j, K):
    """DFT and modular transformation matrices for one dart."""
    J = 2 * K + 2
    x = [arb(2 * i + 1 - J) / (2 * J) for i in range(J)]
    z = [v + I / 2 for v in x]
    left = acb_mat(K * w, J)
    right = acb_mat(J, K * w)
    for t in range(J):
        v = (acb(-2 * (x[t] + j) / w)).exp_pi_i()
        a = 1 / (J * arb(w))
        u = ((-1 / z[t] + j - I / 2) * 2 / w).exp_pi_i()
        b = 1 / z[t] ** 3
        for m in range(K * w):
            a *= v
            b *= u
            left[m, t] = a
            right[t, m] = b
    return left, right


def solve(s, K):
    eps = signs(s)
    data = mode_data(s, K)
    A = acb_mat(24 * K, 24 * K)
    for m in range(24 * K):
        A[m, m] = 1
    for d, e in enumerate(s):
        l, w, j = data[d]
        l1, w1, j1 = data[e]
        v = grids(w, j, K)[0] * grids(w1, j1, K)[1]
        for a in range(K * w):
            for b in range(K * w1):
                A[l + a, l1 + b] = A[l + a, l1 + b] + eps[d] * v[a, b]
    # Fix the first Fourier mode at the first cusp. Estimate all omitted
    # modes and aliases in units of M = max y^(3/2)|F|.
    RHS = acb_mat(24 * K, 2)
    RHS[0, 0] = 1
    for i in range(1, 24 * K):
        A[0, i] = 0
        RHS[i, 1] = ball(arb("1e-70" if K == 28 else "1e-86"))
    A[0, 0] = 1
    X = A.solve(RHS, algorithm="precond")
    x = max(X[i, 0].abs_upper() for i in range(24 * K))
    y = max(X[i, 1].abs_upper() for i in range(24 * K))
    assert x < 100 and y < arb("1e-8"), (x, y)
    # M < 8000*max |b_m| <= 8000*(x+y*M). Hence M < 10^6.
    return [X[i, 0] + 10**6 * X[i, 1] for i in range(24 * K)]


def integrals(s, B, K):
    """Integral of (z,1)^t F_d(z) dz from i infinity to 0."""
    eps = signs(s)
    data = mode_data(s, K)
    two_pi_i = 2 * arb.pi() * I
    fi = []
    for d in range(24):
        l, w, j = data[d]
        u = ((2 * j + I) / w).exp_pi_i()
        g = 1
        t0 = t1 = acb(0)
        for m in range(1, K * w + 1):
            g *= u
            a = w / (two_pi_i * m)
            v = B[l + m - 1] * g * a
            t0 += v * (I - a)
            t1 += v
        error = ball(arb("1e-64" if K == 28 else "1e-80"))
        fi.append((t0 + error, t1 + error))
    return [
        (fi[d][0] + eps[d] * fi[e][1], fi[d][1] - eps[d] * fi[e][0])
        for d, e in enumerate(s)
    ]


def vertices(s, P):
    """Integrals from infinity to the six based cusps used by peripherals()."""
    cs = cusps(s)
    eps = signs(s)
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
    return data


def relative(s, D, num, h):
    seq = peripherals(s)
    cols = relation(seq)
    (j,) = [i for i, (_, _, n) in enumerate(seq) if n == num]
    w = seq[j][0]
    vals = []
    for v, n, i in seq:
        assert v == D[i][0]
        vals.append(-n * det(v, add(D[i][1], -1, D[num][1])))
    assert all(0 in sum(c[m] * z for c, z in zip(cols, vals)) for m in range(2))
    M = parabolic(cols, [int(i != j) for i in range(6)])
    gram, piv = gquot(seq, cols, M)
    g, x, y = redbasis(gram, *piv)
    z = [n * det(v, w) for v, n, i in seq]
    # Decompose the integral cocycle in (x,y,coboundary).
    for rows in combinations(range(6), 3):
        L = acb_mat([[x[i], y[i], z[i]] for i in rows])
        if 0 not in L.det():
            a, b, c = L.solve(acb_mat([[vals[i]] for i in rows])).entries()
            break
    else:
        raise ValueError("rank")
    assert all(0 in a * x[i] + b * y[i] + c * z[i] - vals[i] for i in range(6))
    assert 0 not in a
    r = b / a
    assert 0 not in r.imag
    s2 = (c / a).imag / r.imag
    s1 = (c / a).real - s2 * r.real
    (ch,) = characters(seq, j, h)

    def allowed(A, B):
        from functools import reduce
        from math import gcd

        return reduce(gcd, (ci * (p * A + q * B) for ci, p, q in zip(ch, x, y)), h) == 1

    return g, r, s1, s2, allowed


def rational_exclusion(x, den):
    """Exact closest fraction to the dyadic centre, compared with the radius."""
    from fractions import Fraction

    z, e = x.mid().man_exp()
    r = Fraction(int(z)) * Fraction(2) ** int(e)
    a = abs(r - r.limit_denominator(den))
    return x.rad() * a.denominator < a.numerator


def box(x, bits):
    """A dyadic enclosure allowing subsequent arithmetic checks without Arb."""
    return [
        int((x.lower() * 2**bits).floor().unique_fmpz()),
        int((x.upper() * 2**bits).ceil().unique_fmpz()),
    ]


def certify(no, s):
    use = list(quotients(s))
    if not use:
        return []
    ctx.prec, K = (384, 34) if no in REFINE else (312, 28)
    P = integrals(s, solve(s, K), K)
    D = vertices(s, P)
    out = []
    for _, h, _, m, (f, _), d, num in use:
        g, r, t1, t2, ok = relative(s, D, num, h)
        if f == (1, 0, 1):
            assert g[0] == g[2] and g[1] == 0 and (I in r or -I in r)
            assert ok(1, 1) and ok(1, -1)
            for x in (t1 + t2, t1 - t2):
                a = x.floor().unique_fmpz()
                assert (
                    a is not None and x - a > arb("0.014") and x - a < arb("0.986")
                ), x
        if (
            d == 1
            and h != 7
            and not any(rational_exclusion(t, ORDER) for t in (t1, t2))
        ):
            raise AssertionError((no, num, t1, t2))
        out.append([no, num, box(t1, 192), box(t2, 192)])
    return out


if __name__ == "__main__":
    import json
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="test containment in the distributed intervals",
    )
    parser.add_argument(
        "--part",
        metavar=("I", "N"),
        type=int,
        nargs=2,
        default=(0, 1),
        help="only graphs with index I modulo N",
    )
    args = parser.parse_args()
    i, n = args.part
    assert 0 <= i < n
    if args.check:
        ref = {key: box for key, box in load().items() if key[0] % n == i}
    for no, s in enumerate(maps()):
        if no % n != i:
            continue
        entries = certify(no, s)
        if args.check:
            for idx, num, (x, X), (y, Y) in entries:
                a, b, c, d = ref.pop((idx, num))
                assert a <= x <= X <= b and c <= y <= Y <= d, (idx, num)
            print("Verified", no, len(entries), flush=True)
        else:
            print(json.dumps(entries), flush=True)
    if args.check:
        assert not ref, ref
