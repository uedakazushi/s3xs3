"""Trace three in six-cusps.tex. Run with Python 3.8+ and SymPy.

Reconstruct the reduced triples, primitive directions, upper/lower matrices
and Smith tests over every field. The period and index arguments are analytic.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

from sympy import ZZ, Matrix, eye, zeros
from sympy.matrices.normalforms import smith_normal_form


def roots():
    """A=x^2, B=y^2, C=z^2 in the reduced region of (8.1)."""
    for a in range(5, 10):
        b = a
        while a * b * b <= (2 * b + 1 + a) ** 2:
            for c in range(b, a * b // 4 + 1):
                if (a + b + c + 1) ** 2 == a * b * c:
                    yield a, b, c
            b += 1


def directions(a, b, c):
    """det(u1,u2)=x, det(u2,u3)=y, det(u3,u1)=z, all positive."""
    for i, j, k in product(
        range(1, gcd(a, c) + 1), range(1, gcd(b, a) + 1), range(1, gcd(c, b) + 1)
    ):
        x, y, z = isqrt(a // (i * j)), isqrt(b // (j * k)), isqrt(c // (k * i))
        if (i * j * x * x, j * k * y * y, k * i * z * z) != (a, b, c):
            continue
        for t in range(1 - x, 1):
            if (y + t * z) % x:
                continue
            q = -(y + t * z) // x
            if gcd(t, x) == gcd(q, z) == 1:
                yield (i, j, k), (x, y, z), [(1, 0), (t, x), (q, -z)]


# Left and right distances to the second and third cusp in real coordinates.
SIDES = {
    (5, 1, 6): (F(5, 2), F(5, 3), F(5, 18), F(5, 12)),
    (3, 2, 7): (F(3, 2), F(3, 4), F(3, 14), F(3, 7)),
    (2, 1, 9): (F(1), F(1, 3), F(4, 27), F(4, 9)),
    (1, 1, 10): (F(1, 3), F(1, 6), F(3, 20), F(3, 10)),
}


def factors(matrix):
    form = smith_normal_form(matrix, domain=ZZ)
    return tuple(abs(v) for v in form.diagonal() if v)


def square_action(matrix):
    pairs = list(combinations(range(4), 2))
    return Matrix([[matrix.extract(a, b).det() for b in pairs] for a in pairs])


def verify(w, ds, vs):
    x, y, z = ds
    l, r, s, t = SIDES[w]
    gap = F(y, x * z)
    assert 1 / l + 1 / r == w[1] * x * x and 1 / s + 1 / t == w[2] * z * z
    assert r + s < gap and l + t < w[0] - gap
    assert 2 * z == w[1] * x * y or (w[0] == w[1] and y == z)
    J = Matrix([[0, 1], [-1, 0]])
    A = eye(2)
    paths = []
    for v, width in zip(vs, w):
        u = Matrix(v)
        paths.append(A * u)
        A *= eye(2) + width * u * u.T * J
    assert A.trace() == 3 and (A - eye(2)).det() == -1
    m = (y, z - w[1] * x * y, x)
    assert Matrix.hstack(*paths) * Matrix(m) == zeros(2, 1)
    # width p*h and h|p, since the form on W is unimodular
    for hs in product(
        *[[i for i in range(1, isqrt(a) + 1) if a % (i * i) == 0] for a in w]
    ):
        ps = tuple(a // h for a, h in zip(w, hs))
        H, P = prod(hs), prod(ps)
        ratios = tuple(p // h for p, h in zip(ps, hs))
        d = prod(ratios)
        assert all(gcd(a, b) == 1 for a, b in combinations(ratios, 2))
        # H and P are the respective minimal integral multipliers.
        assert all(gcd(n, p) == 1 for n, p in zip(m, ps))
        assert P == H * d
        e, u1, u2, v = eye(4).columnspace()
        Q = d * (v * e.T - e * v.T) + u1 * u2.T - u2 * u1.T
        mats = []
        for sign in [1, -1]:
            block = eye(4)
            rows = []
            cols = []
            for (a, b), p, h, n in zip(vs, ps, hs, m):
                u = a * u1 + b * u2
                col = p * u + sign * (H * n // h) * v
                row = h * u.T * Q + sign * (P * n // p) * e.T
                rows.append(row)
                cols.append(col)
                M = eye(4) + col * row
                assert M.T * Q * M == Q
                assert factors(M - eye(4)) == (1,)
                block *= M
                mats.append(M)
            assert abs(Matrix.hstack(*cols)[1:, :].det()) == 1
            assert abs(Matrix.vstack(*rows)[:, :3].det()) == 1
            assert block == Matrix.diag(1, A, 1) - v * e.T
        test = Matrix.vstack(*(square_action(M) - eye(6) for M in mats))
        # e wedge v - d*(u1 wedge u2) up to signs. Its ell contraction is primitive.
        assert test * Matrix([0, 0, 1, -d, 0, 0]) == zeros(test.rows, 1)
        smith = factors(test)
        print(
            "widths",
            w,
            "directions",
            vs,
            "p",
            ps,
            "h",
            hs,
            "d",
            d,
            "central",
            -1,
            "exterior",
            smith,
        )
        if H != 1:
            assert (w, H) == ((2, 1, 9), 3) and sum(
                v % 3 != 0 for v in map(int, smith)
            ) < 5
        else:
            assert smith == (1,) * 5


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    seen = []
    for root in roots():
        print("squared determinants", root)
        [(w, ds, vs)] = list(directions(*root))
        seen.append(w)
        verify(w, ds, vs)
    assert sorted(seen) == sorted(SIDES)
    print("Trace three: four accepted triples, one rejected lift.")
