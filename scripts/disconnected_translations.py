"""Integral certificates in disconnected-translations, sections 3, 4 and 6.

Python 3.8+, SymPy. Run without -O to enable the assertions.
"""

from itertools import combinations
from math import prod

from six_cusps import factors, square_action
from sympy import Matrix, eye
from sympy import Rational as F

J = Matrix([[0, 1], [-1, 0]])
X = Matrix([1, 0])
Y = Matrix([0, 1])
V = eye(4)[:, 3]


def wedge(a, b):
    return Matrix([a[i] * b[j] - a[j] * b[i] for i, j in combinations(range(4), 2)])


def cusp(w, u):
    return eye(2) + w * u * u.T * J


def lift(A, t, g):
    vectors = A - eye(2)
    if vectors.det():
        b = vectors.inv() * t
    else:
        i, j = next(
            (i, j) for i, j in ((k // 2, k % 2) for k in range(4)) if vectors[i, j]
        )
        b = eye(2)[:, j] * t[i] / vectors[i, j]
    assert vectors * b == t
    D = Matrix.diag(1, A, 1)
    D[1:3, 0] = g * t
    D[3, 1:3] = t.T * J * A
    D[3, 0] = g * (t.T * J * b)[0]
    Q = Matrix.diag(0, J, 0)
    Q[0, 3], Q[3, 0] = -g, g
    assert all(x.is_Integer for x in D)
    assert D.T * Q * D == Q
    return D


def two(w, E):
    return [(cusp(w, X), X), (E, -X)]


def three():
    widths = [2, 4, 4]
    dirs = [X, Y, -X - 2 * Y]
    a, b, c = ((u.T * J * v)[0] for u, v in zip(dirs, dirs[1:] + dirs[:1]))
    assert (a, b, c) == (1, 1, 2)
    l, r, s, t = map(F, [1, F(1, 3), F(1, 8), F(1, 8)])
    gap = F(b, a * c)
    assert 1 / l + 1 / r == widths[1] * a**2 and 1 / s + 1 / t == widths[2] * c**2
    assert r + s < gap and l + t < widths[0] - gap
    return [
        (cusp(w, u), m * u)
        for w, u, m in zip(widths, dirs, [b, c - widths[1] * a * b, a])
    ]


def test(T, plus, minus, H, g, q, kp, km, order, sign):
    assert H.det() == 1

    def boundary(side):
        return prod((A for A, _ in side), start=eye(2))

    def weight(side):
        if len(side) == 2:
            return side[0][0][0, 1] * (2 - side[1][0].trace())
        return 32

    G = boundary(plus)
    assert G.trace() == T and H * boundary(minus) == G * H
    assert kp**2 * weight(minus) == km**2 * weight(plus)
    data = [(A, kp * y) for A, y in plus] + [
        (H * A * H.inv(), km * H * y) for A, y in minus
    ]
    t = [y + (A - eye(2)) * q for A, y in data]
    mats = [lift(A, p, g) for (A, _), p in zip(data, t)]
    assert mats[0] * mats[1] == prod(mats[2:], start=eye(4))
    for (A, _), D in zip(data, mats):
        F0 = factors(D - eye(4))
        if A.trace() == 2:
            assert F0 == (1,)
        elif D == mats[1] and order > 1:
            assert F0 == (1, order) and D == Matrix.diag(1, A, 1)
        else:
            assert F0 == (1, 1)
    if order > 1:
        ell, x_dual, y_dual = (eye(4)[:, i] for i in range(3))
        inv = y_dual if order == 2 else x_dual + y_dual
        for D in mats:
            assert all(a % order == 0 for a in (D - eye(4)).T * inv)
        if order == 2:
            for i, k in zip([0, 2, 3, 4], [y_dual, x_dual, ell + y_dual, ell + x_dual]):
                rows = {
                    tuple(a % 2 for a in row) for row in (mats[i] - eye(4)).tolist()
                }
                assert rows == {(0, 0, 0, 0), tuple(k)}
    # Local meridian generators of K_0.
    if order > 1:
        extra = [wedge(V, x) for x in eye(4)[:, 1:3].columnspace()]
    else:
        assert T == 14 and factors(plus[1][0] + eye(2)) == (1,)
        M = mats[1].inv().T
        u, up, b = map(
            Matrix,
            [[0, -2, 1, 0], [1, 2, 0, 0], [0, 0, 0, -1]]
            if sign < 0
            else [[-3, -2, 1, 0], [5, 2, 0, 0], [0, 1, -2, -1]],
        )
        assert factors(Matrix.hstack(u, up)) == (1, 1)
        assert M * u == -u and M * up == -up + 2 * u
        assert (M - eye(4)) * b == -u and b[3] % 2 == 1
        # I=2 Pi follows from h=4 and 2 pr_I being integral.
        P = (M + eye(4)) ** 2 / 4
        assert P**2 == P and (M - eye(4)) * P == Matrix.zeros(4)
        assert all(x.is_Integer for x in 2 * P)
        extra = [wedge(b, u)]
    co_v = Matrix.hstack(*(D - eye(4) for D in mats))
    co_b = Matrix.hstack(*(D.T - eye(4) for D in mats))
    assert factors(co_v) == (1, 1, order)
    if order > 1:
        assert factors(co_v.row_join(eye(4)[:, 1:3])) == (1, 1, 1)
    assert factors(co_b) == (1, 1, 1)
    K = Matrix.hstack(*(square_action(D.T) - eye(6) for D in mats))
    assert factors(K) == (1, 1, 1, 1, max(order, 2))
    assert factors(Matrix.hstack(K, *extra)) == (1,) * 5
    print(
        f"T={T} sign={sign:+d} g={g} t={[tuple(p) for p in t]} "
        f"|Tor V|={order} |Tor K|={max(order, 2)}"
    )


def main():
    for r in (1, 2, 3, 4, 12):
        h = 3 * r
        w = 3 * h
        j = 1 if h % 2 else 2
        side = two(w, Matrix([[0, -1], [1, -1]]))
        test(
            w - 1,
            side,
            side,
            eye(2),
            w,
            Matrix([-F(j, 3), -F(j, 6)]),
            F(j, 2),
            -F(j, 2),
            3,
            -1,
        )
    for sign in (-1, 1):
        test(
            10,
            two(1, Matrix([[3, -1], [10, -3]])),
            three(),
            Matrix([[2, -1], [1, 0]]),
            4,
            Matrix([-F(1, 2), -F(5, 4)]),
            F(1, 4),
            sign,
            2,
            sign,
        )
        kp, km, q = (
            (F(2, 3), -F(1, 6), Matrix([-F(1, 6), F(1, 3)]))
            if sign < 0
            else (F(2), F(1, 2), Matrix([F(1, 2), 0]))
        )
        test(
            14,
            two(4, Matrix([[1, -1], [4, -3]])),
            two(1, Matrix([[10, -7], [13, -9]])),
            Matrix([[0, -1], [1, -2]]),
            1,
            q,
            kp,
            km,
            1,
            sign,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
