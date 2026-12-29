"""実点集合稿。Python 3.8 以上と SymPy。

python3 scripts/real_loci.py
境界の整数表示の行列式と有理数上の移送の式を別に計算する。
"""

from math import gcd

from sympy import Matrix, Symbol, cancel, eye, factor, zeros


def mod_two_rank(matrix, d):
    matrix = matrix.subs(d, 1)
    image = {
        tuple(
            (matrix * Matrix([(i >> j) & 1 for j in range(4)])).applyfunc(
                lambda x: x % 2
            )
        )
        for i in range(16)
    }
    return len(image).bit_length() - 1


def representations(d):
    I = eye(3)
    a, b, c, f = map(Matrix, [(2, 2, 1), (-9, 2, 2), (2, 1, 2), (2, -d, -d)])
    shifts = (
        [(0, -26 * d - 4, -17 * d - 8), (26 * d + 4, 0, -4 * d - 6)]
        + [(-18 * d - 62, 0, 0)] * 3
        + [(0, 9 * d + 31, 18 * d + 62), (0, -26 * d - 4, -17 * d - 8)]
    )
    J = []
    for k, i, r in zip((a, a, b, b, c, c, f), (0, 1, 1, 2, 2, 0, 0), shifts):
        J.append((k * I[i, :] - I).row_join(Matrix(r)).col_join(eye(4)[3, :]))
    U = (
        (-I[[0, 2, 1], :])
        .row_join(Matrix([-35, -4 * d - 6, -4 * d - 6]))
        .col_join(eye(4)[3, :])
    )
    assert [mod_two_rank(eye(4) + j, d) for j in J + [U]] == [1] * 6 + [2, 2]
    for j, m, vanishing in [(1, 4 * d + 6, a - b), (3, 0, b - c)]:
        u = (J[j][:3, 3] - m * (a if j == 1 else b)) / 2
        assert all(x.as_poly(d).domain.is_ZZ for x in u)
        r = u.col_join(Matrix([1]))
        assert ((J[j] - eye(4)) * r).expand() == zeros(4, 1)
        assert ((J[j + 1] - eye(4)) * r).expand() == zeros(4, 1)
        assert (
            (J[j] * J[j + 1] - eye(4))[:, 3] - m * vanishing.col_join(Matrix([0]))
        ).expand() == zeros(4, 1)
    lens = Matrix.hstack(b, J[6][:3, :3] * b)
    assert lens[1, :] == lens[2, :]
    assert lens[:2, :].det().expand() == -9 * (9 * d - 4)
    T = U * J[6]
    tau = Symbol("tau")
    plus = Matrix([-35, 4 - 9 * d + tau, tau, 2]) / 2
    assert ((T - eye(4)) * plus).expand() == zeros(4, 1)
    assert 2 * (plus[1] - plus[2]) == 4 - 9 * d
    assert J[2] * J[3] - eye(4) == b.col_join(Matrix([0])) * Matrix([[0, -1, 1, 0]])
    return a, b, c, f


def chain(d, a, b, c, f):
    I = eye(3)
    Q = ((I - c * I[0, :] / 2) * (I - b * I[2, :] / 2) * (I - a * I[1, :] / 2))[1:, 1:]
    assert Q * 8 == Matrix([[17, -26], [26, -36]]) and Q.det() == 1
    rational = 64 * Matrix.hstack(Q**2 * (a - f)[1:, :], (c - f)[1:, :]).det()
    rows = []

    def vector(j, v):
        row = zeros(1, 18)
        row[:, 3 * j : 3 * j + 3] = v.T
        return row

    for j, k in enumerate((a, b, c) * 2):
        rows.append(vector(j, k))
        if j < 5:
            for l in range(3):
                if l != (j + 1) % 3:
                    rows.append(vector(j, I[:, l]) - vector(j + 1, I[:, l]))
    rows += [vector(0, a - f), vector(5, c - f)]
    integral = Matrix.vstack(*rows).det(method="domain-ge")
    assert rational.expand() == (-(d - 8) * (19 * d - 24)).expand()
    assert factor(integral / rational) in (-1, 1)
    assert integral.subs(d, 1) % 2 == 1
    return factor(rational)


if __name__ == "__main__":
    d = Symbol("d", integer=True)
    value = chain(d, *representations(d))
    mass = 35 / (22 * d + 33)
    assert cancel((22 * d + 33) * (2 - mass)) == 44 * d + 31
    assert (9 * (44 * d + 31) - 44 * (9 * d - 4)).expand() == 455
    assert 910 % 70 == 0 and gcd(9 * 3 - 4, 455) == 1
    print("real tori, meridians, transfer and integral chain, primitive multiples OK")
    print("signed determinants:", value, -9 * (9 * d - 4))
