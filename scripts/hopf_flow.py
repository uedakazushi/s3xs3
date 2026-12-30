"""Check local identities in hopf-flow.tex.  Python 3 and SymPy.

We compute the heat operator on du by differentiating the inverse matrix
at a unitary point, before using any covariant derivatives. The holomorphic
first derivatives of the metric are unrestricted. The second mixed jets
are arbitrary symbols (the third derivatives of u cancel identically).
The frame checks use formal exponentials with their derivation law.
"""

from itertools import product

import sympy as s


def check(x):
    if isinstance(x, s.MatrixBase):
        for entry in x:
            check(entry)
    elif s.expand(x) != 0:
        raise AssertionError(s.factor(x))


def matrix(name, n, k=None):
    return s.Matrix(n, n if k is None else k, lambda i, j: s.Symbol(f"{name}_{i}_{j}"))


def norm(v):
    return (v.H * v)[0, 0]


def gradient(n):
    # B[j,i] = g_{i bar j}; B=1, d_i B=d[i], d_i d_bar_i B=e[i].
    r = range(n)
    d = [matrix(f"d{i}", n) for i in r]
    e = [matrix(f"e{i}", n) for i in r]
    v = matrix("v", n, 1)
    x, y = matrix("x", n), matrix("y", n)
    x, y = x + x.H, y + y.T  # u_{i bar j}, u_{ij}
    tau = [s.Matrix(n, n, lambda p, k, i=i: d[i][p, k] - d[k][p, i]) for i in r]
    q = s.Matrix(n, n, lambda j, i: s.trace(tau[j].H * tau[i]))
    dt_b = q + sum((e[i] - d[i].H * d[i] for i in r), s.zeros(n))
    dt_v = s.Matrix(
        [-sum(d[i][p, j] * x[p, j] for p, j in product(r, repeat=2)) for i in r]
    )
    dt = (dt_v.T * v.conjugate() + v.T * dt_v.conjugate() - v.T * dt_b * v.conjugate())[
        0
    ]
    lap = 0
    rhs = 0
    for k in r:
        inv_mix = d[k].H * d[k] + d[k] * d[k].H - e[k]
        # Use a formal pair of variables so that d_k and d_bar_k can be
        # taken before expanding the matrix products.
        z, w = s.symbols("z w")
        f = v + z * y[:, k] + w * x[:, k]
        fb = v.conjugate() + w * y[:, k].conjugate() + z * x[:, k].conjugate()
        b_inv = s.eye(n) - z * d[k] - w * d[k].H + z * w * inv_mix
        lap += (f.T * b_inv * fb)[0].diff(z, w).xreplace({z: 0, w: 0})
        correction = sum((v[i] * tau[i][:, k].conjugate() for i in r), s.zeros(n, 1))
        rhs -= norm(y[:, k] - d[k].T * v) + norm(x[:, k] + correction)
    check(dt - lap - rhs)
    print(f"dim {n}: torsion square")


def frames(m):
    t, r, u, b, nu, z, w = s.symbols("t r u b nu z w")
    n = s.Matrix([[0, 1], [0, 0]])
    diag = s.diag(m * b, b)
    a = matrix("A", 2)
    xi = matrix("X", 1, 2)
    point = s.Matrix([z, w])

    def c(t, r, w):
        return s.diag(r**m, r) * (s.eye(2) + t * nu * w ** (m - 1) * n)

    def j(x, covector):
        x0, x1 = x
        p, q = covector
        return s.Matrix([[q * x1, -q * x0], [-p * x1, p * x0]])

    c_t = c(t, r, w)
    moved = c_t * point
    derivative = moved.jacobian(point)
    h = s.Symbol("h")
    check(c(t + u, r * h, w) - c(u, h, moved[1]) * c_t)
    check(derivative.det() - c_t.det())
    check(j(moved, xi * derivative.inv()) - derivative * j(point, xi) * c_t.inv())
    check(j(point, xi) * point)
    check((a + j(point, xi)).det() - a.det() - (xi * a * point)[0])

    # Parameter -t, r=exp(bt). The derivative is with respect to +t.
    back = c(-t, 1 / r, w)
    d_back = (back * point).jacobian(point)
    frame = d_back.inv() * a * back
    slope = nu * (w / r) ** (m - 1) * n
    gen = (diag + m * slope) * a - a * (diag + slope)
    check(frame.diff(t) + b * r * frame.diff(r) - d_back.inv() * gen * back)
    print(f"resonance {m}: equivariance, polarization, moving frame")


if __name__ == "__main__":
    for size in (1, 2, 3):
        gradient(size)
    for power in (1, 2, 3, 4, 5, 8, 13, 21):
        frames(power)
