"""Integral extension and loop parity in rank-three-periods (Python 3.8+, SymPy).

The loop test counts rank drops on a two-frame cone. Only integer arithmetic
and signs of real quadratic numbers are needed. This is a necessary test,
not an existence certificate for the holomorphic periods.
"""

from functools import reduce
from itertools import combinations
from math import gcd

from sympy import Matrix, eye, zeros


def content(v):
    return reduce(gcd, map(int, v), 0)


def bezout(v):
    """Return g >= 0 and coefficients x with v*x=g."""
    x = []
    g = 0
    for a in map(int, v):
        h, b, d, c, e = a, 0, 1, 1, 0
        while h:
            q = g // h
            g, h = h, g - q * h
            c, b = b, c - q * b
            e, d = d, e - q * d
        x = [c * w for w in x] + [e]
        if g < 0:
            g, x = -g, [-w for w in x]
    assert sum(u * w for u, w in zip(x, v)) == g == content(v)
    return g, Matrix(x)


def right_inverse(W):
    r, n = W.shape
    parts = []
    for I in combinations(range(n), r):
        A = W[:, list(I)]
        d = A.det()
        if d:
            parts.append((d, eye(n)[:, list(I)] * A.adjugate()))
    g, x = bezout([d for d, _ in parts])
    assert g == 1
    J = sum((m * A for m, (_, A) in zip(x, parts)), zeros(n, r))
    assert W * J == eye(r)
    return J


def lift(data):
    assert len(data) == 7
    P = eye(3)
    columns = []
    rows = []
    weighted = []
    for k, l in data:
        assert content(k) == 1 and l.dot(k) == 0
        columns.append(P * k)
        weighted.append(content(l) * k)
        rows.append(l)
        P = P * (eye(3) + k * l.T)
    U = Matrix.hstack(*columns)
    D = Matrix.hstack(*rows).T
    assert P == eye(3) and U * D == zeros(3)
    right_inverse(Matrix.hstack(*weighted))
    right_inverse(D.T)
    Q = eye(7) - right_inverse(U) * U
    assert Q * D == D
    for I in combinations(range(7), 4):
        g, x = bezout([D.row_join(Q[:, j])[list(I), :].det() for j in range(7)])
        if g:
            a = Q * x
            break
    N = D.row_join(a)
    right_inverse(N.T)
    P = eye(4)
    for i, (k, _) in enumerate(data):
        assert content(N[i, :]) == 1
        P = P * (eye(4) + k.col_join(zeros(1, 1)) * N[i, :])
    assert P == eye(4)
    return tuple(a)


def sign(a, b, d):
    """Sign of a + b * sqrt(d), for d > 0."""
    if a == 0 or b == 0 or (a > 0) == (b > 0):
        t = a + b
    else:
        t = a * (a * a - d * b * b)
    return 0 if not t else (1 if t > 0 else -1)


def count_edge(C, D, v, w):
    """Rank drops between C and D + t*v*w, 0<t<1. None if nongeneric."""
    A = C.row_join(v)
    if not A.det():
        return None
    # Clear denominators by a positive integer. The first two rows X
    # act on the direction q=(z,1) of the line of dependence.
    M = (A.adjugate() * D) * (1 if A.det() > 0 else -1)
    a, b, c = M[1, 0], M[1, 1] - M[0, 0], -M[0, 1]
    d = b * b - 4 * a * c
    if not a or not d:
        return None
    if d < 0:
        return 0
    count = 0
    for s in (-1, 1):
        # z=(-b+s*sqrt(d))/(2a)
        def at(row, s=s):
            x, y = row
            return sign(a * (2 * a * y - b * x), s * a * x, d)

        alpha = at(M[1, :])
        beta = at(M[2, :])
        right = at(M[2, :] + abs(A.det()) * w)
        if not alpha or not beta or not right:
            return None
        count += int(alpha < 0 and beta != right)
    return count


def parity(data):
    """Cone apex C, initial frame Q. Count all transverse rank drops mod 2."""
    for m in range(1, 51):
        C = Matrix([[2, -3 * m], [1 + m, 1], [5, m + 3]])
        Q = Matrix([[1, 0], [0, 1], [m + 1, 1 - 2 * m]])
        P = eye(3)
        count = 0
        for k, l in data:
            if content(l):
                value = count_edge(C, P * Q, P * k, l.T * Q)
                if value is None:
                    break
                count += value
            P = P * (eye(3) + k * l.T)
        else:
            assert P == eye(3)
            return count % 2
    raise ValueError("Choose more generic frames")


def examples():
    e = [eye(3)[:, i] for i in range(3)]
    triple = [(e[i], e[(i + 1) % 3]) for i in range(3)]
    double = triple + [(k, -l) for k, l in reversed(triple)]
    yield "six", double + [(sum(e, zeros(3, 1)), zeros(3, 1))], 0
    k, l = double[-1]
    yield "seven", double[:-1] + [(k, 3 * l), (k, -2 * l)], 0
    block = [
        (Matrix([a, b, 0]), Matrix([-w * b, w * a, 0]))
        for a, b, w in [(1, 0, 1), (1, 3, 1), (-2, -3, 1), (1, 1, 4), (1, 1, 5)]
    ]
    k, l = e[0] + e[2], e[2] - e[0]
    yield "excluded", block + [(k, l), (k, -l)], 1


if __name__ == "__main__":
    for label, data, expected in examples():
        a = lift(data)
        assert parity(data) == expected
        for j in range(1, 7):
            assert parity(data[j:] + data[:j]) == expected
        print(label, "extension", a, "loop parity", expected)
