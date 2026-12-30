"""Symbolic checks of the vertical equation and determinant in harmonic-currents.tex.

Usage: python3 scripts/harmonic_currents.py.  Requires SymPy.
Barred coordinates and matrix entries are algebraically independent here.
Only the indicated jets of the real coordinate change are used.
"""

from itertools import permutations, product

import sympy as s


def matrix(prefix, d, k=None):
    return s.Matrix(d, d if k is None else k, lambda i, j: s.Symbol(f"{prefix}_{i}{j}"))


def verify(m):
    for p in m:
        if s.expand(p) != 0:
            raise ArithmeticError(s.expand(p))


def vertical(d):
    t, u = s.symbols("t u")
    y, z = matrix("y", d, 1), matrix("z", d, 1)
    q, r, h, hmix = [matrix(name, d) for name in ("Q", "R", "H", "G")]
    ht, hu = matrix("Ht", d), matrix("Hu", d)
    # y=w+A bar(w), z=bar(w)+bar(A) w.  To first order:
    w, wb = y - t * q * z, z - u * r * y
    g = (q + t * matrix("Qt", d)) * wb
    gb = (r + u * matrix("Ru", d)) * w

    def lift(v):
        return s.eye(d).row_join(-v).col_join(s.zeros(1, d).row_join(s.eye(1)))

    # The last row/column contains base and mixed terms, with arbitrary jets.
    a = matrix("a", d + 1) + t * matrix("b", d + 1) + u * matrix("c", d + 1)
    a[:d, :d] = h + t * ht + u * hu + t * u * hmix
    b = lift(gb).T * a * lift(g)
    origin = {v: 0 for v in [*y, *z, t, u]}

    # Alternation of the Hessian in both index pairs in holomorphic coordinates.
    dd = s.zeros(d)
    for i, j in product(range(d), repeat=2):
        dd[j, i] = (
            b[j, i].diff(t, u)
            - b[j, d].diff(y[i], u)
            - b[d, i].diff(t, z[j])
            + b[d, d].diff(y[i], z[j])
        ).xreplace(origin)
    verify(dd - (hmix - h * q * r - (r * q).T * h + q.T * h.T * r))
    print(f"d={d}: all {d * d} coefficients of ddbar verified")


def determinant(d):
    t, u = s.symbols("t u")
    q, r, h, hb = [matrix(name, d) for name in ("Q", "R", "H", "B")]
    # Qbar=R, H_t=H, H_ubar=B^t.  Put H(0)=I.
    delta_h = q * r + (r * q).T - q.T * r
    hess = s.eye(d) + t * h + u * hb.T + t * u * delta_h
    jac = s.eye(d).row_join(t * q).col_join((u * r).row_join(s.eye(d)))
    origin = {t: 0, u: 0}

    def log_hessian(a):
        # det(a) has constant term one.  Differentiate before expanding.
        n = a.rows
        det = 0
        for p in permutations(range(n)):
            inv = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
            det += (-1) ** inv * s.prod(a[i, p[i]] for i in range(n))
        return (det.diff(t, u) - det.diff(t) * det.diff(u)).xreplace(origin)

    val = log_hessian(hess) + log_hessian(jac)
    skew = s.trace((q - q.T) * (r - r.T).T)
    verify([val + skew / 2 + s.trace(h * hb.T)])
    print(f"d={d}: volume Hessian verified")


if __name__ == "__main__":
    for dimension in (1, 2, 3):
        vertical(dimension)
        determinant(dimension)
