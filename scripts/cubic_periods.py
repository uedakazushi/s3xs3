"""Local identities for papers/cubic-periods.tex (Python 3.8+, SymPy)."""

from sympy import I, Matrix, Rational, expand, simplify, symbols


def vector(name):
    return Matrix(symbols(f"{name}0:3"))


def zero(v):
    return all(simplify(t) == 0 for t in v)


def dual():
    # Use the moving frame p,p',p'' as coordinates. Its volume is j.
    F, Q, G, j = symbols("F Q G j", nonzero=True)
    p, d, dd = Matrix.eye(3).columnspace()
    ddd = F * dd + Q * d - G * j * p
    normal = j * p.cross(d)
    q = j * d.cross(dd) / j
    dq = j * d.cross(ddd) / j - F * q
    assert zero(dq - G * normal)
    assert zero(d + q.cross(normal) / j)
    normal_1 = j * p.cross(dd)
    normal_2 = j * (d.cross(dd) + p.cross(ddd))
    assert zero(normal_2 - j * q - F * normal_1 - Q * normal)
    v, w = vector("v"), vector("w")
    # Contract the conjugate copy of the equations, with G=1.
    assert (
        expand(p.dot(w) * d.dot(v) - p.dot(v) * d.dot(w) - normal.dot(w.cross(v)) / j)
        == 0
    )


def change_of_coordinate():
    a, b, c, F, Q, R, Ft = symbols("a b c F Q R F_t", nonzero=True)
    Fw = a * F + 3 * b / a
    Qw = a**2 * Q + c / a - b * Fw / a
    Rw = a**3 * R
    y, u, v = symbols("y u v")
    third = a**3 * (F * v + Q * u + R * y) + 3 * a * b * v + c * u
    assert simplify(third - Fw * (a**2 * v + b * u) - Qw * a * u - Rw * y) == 0
    Fww = a**2 * Ft + b * F + 3 * (c / a - b**2 / a**2)
    assert (
        simplify(Qw - Fww / 3 + 2 * Fw**2 / 9 - a**2 * (Q - Ft / 3 + 2 * F**2 / 9)) == 0
    )


def frobenius():
    z, f, b, c, d, e = symbols("z f b c d e")
    x, y, u, v = symbols("x y u v")
    Y = x + y * z + u * z**2 + v * z**3
    equation = expand(
        Y.diff(z, 3)
        - (1 / z + f) * Y.diff(z, 2)
        - (b / z + c) * Y.diff(z)
        - (d / z + e) * Y
    )
    assert equation.coeff(z, -1) == -2 * u - b * y - d * x
    assert (
        simplify(
            equation.coeff(z, 0).subs(
                {u: -(b * y + d * x) / 2, c: (f + b) * b - d, e: (f + b) * d}
            )
        )
        == 0
    )
    rho = Rational(1, 2)
    Y = z**rho * (1 + u * z)
    equation = expand(
        Y.diff(z, 3)
        - (-1 / z + f) * Y.diff(z, 2)
        - (rho**2 / z**2 + b / z) * Y.diff(z)
        - d / z**2 * Y
    )
    equation = expand(equation / z**rho)
    assert equation.coeff(z, -3) == 0
    assert equation.coeff(z, -2) == -rho * (rho - 1) * f - rho * b - d
    t, r, s = symbols("t r s")
    m = r + s - 3
    assert (
        expand(t * ((t - 1) * (t - 2 - m) - 2 - m + r * s) - t * (t - r) * (t - s)) == 0
    )


def dimensions():
    for h, deficit, double in [(0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 0, 0)]:
        for rank_two in range(deficit, 3):
            m = 7 - h - rank_two
            apparent = 1 - h - deficit
            coefficients = (m + apparent - 3) + (1 + deficit + 2 * apparent)
            equations = double + 2 * apparent
            source = m + apparent - 3 + coefficients - equations
            target = 4 * m + 2 * rank_two - 2 * double - 16
            assert target - source == 1 + deficit - double


def mass():
    k, p, r, q, qb, l, lb = map(vector, ("k", "p", "r", "q", "b", "l", "m"))
    assert zero(k.cross(p.cross(r)) - p * k.dot(r) + r * k.dot(p))
    transition = k.cross(lb).dot(q) - k.cross(l).dot(qb)
    assert expand(transition + k.dot(q.cross(lb) + l.cross(qb))) == 0
    D, a, w, h = symbols("D a w h", real=True, nonzero=True)
    p = Matrix([1, I, 0])
    pb = p.conjugate()
    k = Matrix([0, 0, 1])
    assert zero(p.cross(pb) / D + 2 * I * k / D)
    pair = p.dot(q) * pb.dot(qb) - p.dot(qb) * pb.dot(q)
    assert expand(pair + 2 * I * k.dot(q.cross(qb))) == 0
    u = a + I * w
    l = Matrix([I * u, -u, 0]) / D
    lead = I * h * u * p
    assert (
        expand(
            lead.dot(l.conjugate())
            + lead.conjugate().dot(l)
            - 4 * h * (a**2 + w**2) / D
        )
        == 0
    )


if __name__ == "__main__":
    dual()
    change_of_coordinate()
    frobenius()
    dimensions()
    mass()
    print("Duality, coefficients, resonances, dimensions and mass identities verified.")
