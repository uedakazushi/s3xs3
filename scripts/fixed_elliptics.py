"""楕円曲線稿 §§4–5 の交代形式、七反射、固有格子の記号検算。

Python 3.8 以上と SymPy。リポジトリ直下で
    python3 scripts/fixed_elliptics.py
を実行する。解析的な存在と漸近評価、変形の証明は本文による。
"""

from sympy import Matrix, Symbol, diag, eye, simplify, symbols, zeros


def check(matrix):
    assert matrix.applyfunc(simplify) == zeros(*matrix.shape)


def reflection_lattice(d):
    basis = eye(3)
    a, b, c, f = map(Matrix, [(2, 2, 1), (-9, 2, 2), (2, 1, 2), (2, -d, -d)])
    columns = [a, a, b, b, c, c, f]
    rows = [basis[i, :] for i in (0, 1, 1, 2, 2, 0, 0)]
    shifts = (
        [(0, -26 * d - 4, -17 * d - 8), (26 * d + 4, 0, -4 * d - 6)]
        + [(-18 * d - 62, 0, 0)] * 3
        + [(0, 9 * d + 31, 18 * d + 62), (0, -26 * d - 4, -17 * d - 8)]
    )

    def affine(linear, shift):
        return linear.row_join(Matrix(shift)).col_join(eye(4)[3, :])

    J = [
        affine(col * row - basis, shift)
        for col, row, shift in zip(columns, rows, shifts)
    ]
    U = affine(-basis[[0, 2, 1], :], (-35, -4 * d - 6, -4 * d - 6))
    check(U**2 - eye(4))
    constants = [13 * d + 2, 4 * d + 6, 0, 0, 9 * d + 31, 35, 0]
    product = eye(4)
    for i in range(7):
        j = (i + 1) % 7
        check(J[i] ** 2 - eye(4))
        check(U * J[i] * U - J[(5 - i) % 7])
        if rows[i] == rows[j]:
            q, ell = columns[i] - columns[j], rows[i]
        else:
            q, ell = columns[i], rows[j] - rows[i]
        M = eye(4) + q.col_join(zeros(1, 1)) * ell.row_join(Matrix([constants[i]]))
        check(M - J[i] * J[j])
        product = (product * M).applyfunc(simplify)
    check(product - eye(4))
    T = U * J[6]
    check(
        T
        - Matrix(
            [
                [-1, 0, 0, -35],
                [d, 0, 1, 13 * d + 2],
                [d, 1, 0, 22 * d - 2],
                [0, 0, 0, 1],
            ]
        )
    )
    D = Matrix([[0, 1, 1, 0], [-35, 4 - 9 * d, 0, 2], [0, 1, -1, 0], [1, 0, -d, 0]]).T
    check(T * D - D * diag(1, 1, -1, -1))
    assert D.det() == -4
    dual = Matrix(
        [[d, 1, 1, 22 * d - 2], [0, 0, 0, 1], [-d, 1, -1, -13 * d - 2], [2, 0, 0, 35]]
    )
    check(dual * D - 2 * eye(4))
    for i in (0, 2):
        assert abs(dual[i : i + 2, [1, 3]].det()) in (1, 35)
    # 下二行の小行列式には 35 と 2 がある。
    assert abs(dual[2:4, [1, 0]].det()) == 2
    return D


def theta_and_jets(d, D):
    area = Matrix([[0, 1], [-1, 0]])
    # 対角積の反対符号は周期核 b_++τu_+, b_-−σu_- の向きによる。
    omega = D.inv().T * diag(-2 * area, 2 * area) * D.inv()
    omega = omega.applyfunc(simplify)
    assert all(x.as_poly(d).domain.is_ZZ for x in omega)
    assert simplify(omega.det()) == 1
    a0, a1, a2, a3 = symbols("a0:4")
    p = symbols("p")
    e, f, u, w = [D[:, i] for i in range(4)]
    jets = [(f + a0 * e) / 2, w - a1 * u, a2 * e, a3 * u]
    W = Matrix.hstack(*jets).det()
    assert simplify(W / (a2 * a3)) in (-2, 2)
    z = sum(
        (
            p**k * v / factorial
            for k, (v, factorial) in enumerate(zip(jets, [1, 1, 2, 6]))
        ),
        zeros(4, 1),
    )
    for k, pair in ((3, (e, f)), (1, (u, w))):
        period = Matrix.hstack(*pair, z, z.diff(p)).det().expand().as_poly(p)
        assert period.nth(k) != 0 and all(period.nth(j) == 0 for j in range(k))
    value = (z.T * omega * z.diff(p))[0].expand()
    assert value.subs(p, 0) == 0 and simplify(value.diff(p).subs(p, 0) / a2) in (1, -1)


if __name__ == "__main__":
    parameter = Symbol("d", integer=True)
    frames = reflection_lattice(parameter)
    theta_and_jets(parameter, frames)
    print("seven products, symmetry, eigensublattices, principal form, orders 3/1/1 OK")
