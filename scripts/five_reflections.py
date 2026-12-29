"""Symbolic and finite checks for five-reflections.tex (Python 3.8+, SymPy).

No numerical estimate for the density or lower bound for j is used.
The integer tests apply even when the analytic hypotheses are not known.
"""

from argparse import ArgumentParser
from itertools import combinations, product

from rank_three_periods import bezout, content, right_inverse
from sympy import Matrix, eye, simplify, symbols, zeros
from sympy.matrices.normalforms import hermite_normal_form


def columns(c, r, d):
    return tuple(map(Matrix, ((2, -d, -1), (0, 2, -c), (-1, 2, 2), (-1, -r, 2))))


# (column, row) in the cyclic order along the real axis
ARCS = ((0, 0), (1, 1), (2, 1), (2, 2), (3, 2))


def monodromy(cols):
    J = [cols[i] * eye(3)[k, :] - eye(3) for i, k in ARCS]
    assert all(M**2 == eye(3) and M.det() == 1 for M in J)
    return [J[i] * J[(i + 1) % 5] for i in range(5)]


def symbolic():
    c, r, d = symbols("c r d")
    D, A, B, C = cols = columns(c, r, d)
    assert D.cross(A) == Matrix([2 + c * d, 2 * c, 4])
    assert C.cross(D) == Matrix([r + 2 * d, 3, d + 2 * r])
    dets = [
        Matrix.hstack(*triple).det().expand()
        for triple in combinations([A, B, C, D], 3)
    ]
    assert dets == [
        (-c * (r + 2)).expand(),
        4 * c - c * d + 6,
        -2 * c * r - c * d + 6,
        3 * r + 6,
    ]
    M, X, O, Y, T = monodromy(cols)
    assert simplify(M * A + A) == zeros(3, 1)
    assert simplify(M * D + D - d * A) == zeros(3, 1)
    assert simplify((T**2 + T + eye(3)) * Matrix.hstack(C, D)) == zeros(3, 2)
    assert X == eye(3) + (A - B) * eye(3)[1, :]
    assert O == eye(3) + B * (eye(3)[2, :] - eye(3)[1, :])
    assert Y == eye(3) + (B - C) * eye(3)[2, :]
    assert simplify(M * X * O * Y * T) == eye(3)
    h = eye(3)[0, 0] / 2
    pairs = [
        ((-d * h - r, 3 * h), (-2, c)),
        ((2, -1 - c * d * h), (1, -c - 2)),
        ((1, -c - 2), (1 + r * h, -r - 2)),
        ((-c * h, c + 2), (0, r + 2)),
        ((0, r + 2), (-3 * h, d + r * h)),
    ]
    for (i, k), (left, right) in zip(ARCS, pairs):
        pr = eye(3) - cols[i] * eye(3)[k, :] / 2
        use = [j for j in range(3) if j != k]
        assert (pr * cols[i - 1])[use, :] == Matrix(left)
        assert (-pr * cols[(i + 1) % 4])[use, :] == Matrix(right)
    # Wronskian identity of Section 6
    variables = symbols("x:12")
    p, q, a, b = (Matrix(variables[3 * i : 3 * i + 3]) for i in range(4))
    assert (
        Matrix.hstack(p.cross(q), p.cross(a), q.cross(a) + p.cross(b)).det()
        - Matrix.hstack(p, q, a).det() ** 2
    ).expand() == 0


def wedge(M):
    pairs = list(combinations(range(4), 2))
    return Matrix(
        [[M[i, k] * M[j, l] - M[i, l] * M[j, k] for k, l in pairs] for i, j in pairs]
    )


def integral(j, d):
    c, r = (6 * j - 1, 6 * j) if d else (6 * j + 1, 6 * j + 1)
    D, A, B, C = cols = columns(c, r, d)
    data = monodromy(cols)
    assert content(D.cross(A)) == 2 - d and content(C.cross(D)) == 1
    assert [content(M - eye(3)) for M in data[1:-1]] == [1, 1, r + 2]
    assert hermite_normal_form(Matrix.hstack(*(M - eye(3) for M in data))) == eye(3)
    moving = (D.row_join(A), A - B, B, eye(3)[:, 1], C.row_join(D))
    prefix = eye(3)
    cols_t = []
    rows = []
    for M, N in zip(data, moving):
        cols_t.append(prefix * N)
        W, k = N.gauss_jordan_solve(M - eye(3))
        assert k.rows == 0 and all(v.is_Integer for v in W)
        rows.append(W)
        prefix = prefix * M
    T = Matrix.hstack(*cols_t)
    U = Matrix.vstack(*rows)
    assert T * U == zeros(3)
    assert hermite_normal_form(U.T) == eye(3)
    projection = eye(7) - right_inverse(T) * T
    # Obtain a primitive lift in ker(T)/im(U) of rank one.
    for indices in combinations(range(7), 4):
        minors = [
            U.row_join(projection[:, i])[list(indices), :].det() for i in range(7)
        ]
        if any(minors):
            _, coeff = bezout(minors)
            z = projection * coeff
            break
    else:
        raise AssertionError("no nonzero minor")
    assert hermite_normal_form(U.row_join(z).T) == eye(4)
    lifts = []
    k = 0
    prefix = eye(4)
    for M, N, W in zip(data, moving, rows):
        block = z[k : k + N.cols, :]
        k += N.cols
        assert hermite_normal_form(W.row_join(block)) == eye(N.cols)
        A4 = eye(4)
        A4[:3, :3] = M
        A4[:3, 3] = N * block
        lifts.append(A4)
        prefix = prefix * A4
    assert prefix == eye(4)
    defects = [(M - eye(4)).T for M in lifts]
    H = hermite_normal_form(Matrix.hstack(*defects))
    assert abs(H.det()) == 2 - d
    for defect, expected in zip(defects, [2 - d, 1, 1, 1, 1]):
        k = defect.rank()
        assert (
            content(
                defect.extract(I, J).det()
                for I in combinations(range(4), k)
                for J in combinations(range(4), k)
            )
            == expected
        )
    assert hermite_normal_form(
        Matrix.hstack(*(wedge(M) - eye(6) for M in lifts))
    ) == eye(6)
    fixed = [
        v
        for v in product(range(2), repeat=4)
        if any(v) and not any(q % 2 for q in H.T * Matrix(v))
    ]
    if d:
        assert fixed == []
    else:
        assert len(fixed) == 1 and fixed[0][-1] == 1


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=100)
    parser.add_argument("--start", type=int, default=1)
    args = parser.parse_args()
    a, n = args.start, args.through
    assert n >= a >= 1
    symbolic()
    for j in range(a, n + 1):
        for d in [0, 1]:
            integral(j, d)
    print(
        f"Symbolic identities and {2 * (n - a + 1)} integral extensions verified ({a} <= j <= {n})."
    )


if __name__ == "__main__":
    main()
