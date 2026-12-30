"""Exact local checks for period-loci.tex, Sections 3, 4 and 7.

The parameter y satisfies t = y**6. We use column vectors for p and g.
The moving plane of the dual has basis (e^2, -e^1) paired with (e1, e2).
Run with Python 3.8+ and SymPy. These tests concern local identities only.
"""

from sympy import I, Matrix, Rational, diag, expand, eye, pi, symbols

y = symbols("y")
t = y**6
p0, p1, p2, a, a1, a2, d, d1, d2 = symbols("p0 p1 p2 a a1 a2 d d1 d2")
f = p0 + p1 * t + p2 * t**2
s = a + a1 * t + a2 * t**2
q = d + d1 * t + d2 * t**2


def diff(v):
    return v.diff(y) / (6 * y**5)


def residue(v):
    return expand(v).coeff(y, -6)


def regular(v):
    for term in expand(v).as_ordered_terms():
        power = term.as_powers_dict().get(y, 0)
        assert power >= 0 and power % 6 == 0, term


def moving(b):
    """Position and extension at a smooth multiple fibre, tau = 0."""
    p = Matrix([f, y ** (6 * (1 - b)) * s, y ** (6 * (1 + b)) * q])
    g = p.cross(diff(p))
    g0, g1, g2 = g
    j = diff(p).cross(diff(diff(p))).dot(p)
    d0 = expand(y ** (6 * b) * g2).coeff(y, 0)
    f0 = expand(-(y ** (-6 * b)) * g1).coeff(y, 0)
    assert expand(d0 - p0 * (1 - b) * a) == 0
    assert expand(f0 - p0 * (1 + b) * d) == 0
    assert expand(g0).coeff(y, 6) == 2 * a * d * b
    k = 2 * b * f0 / d0
    T = eye(3) * 0
    T[1, 2] = -k * y ** (12 * b - 6)
    assert T * T == eye(3) * 0
    A = diff(g) + b * g / t
    B = diff(diff(g)) / 2 + diff(b * g / t)
    inside = A - T * g
    regular(inside[0])
    regular(y ** (-6 * b) * inside[1])
    regular(y ** (6 * b) * inside[2])
    assert residue(p.dot(T * A)) == 0
    value = residue(p.dot(B - T * A))
    assert expand(value - b * (1 - b**2) * p0 * a * d) == 0
    assert expand(2 * value - residue(j)) == 0
    return value


def ordinary():
    """A simple inflection, including rescaling of the first two entries."""
    # An explicit free family with p(0), p'(0), p'''(0) independent.
    p = Matrix([f, t * s, t**3 * q])
    g = p.cross(diff(p))
    j = diff(p).cross(diff(diff(p))).dot(p)
    c = 2 * a1 / a
    V, H = 1 / t, 1 / t**2 - c / t
    A = diff(V * g) + H * g
    B = V**2 * diff(diff(g)) / 2 + V * diff(V) * diff(g) + diff(V * H * g)
    for entry in A:
        regular(entry)
    value = residue(p.dot(B))
    assert expand(2 * value - expand(j).coeff(y, 6)) == 0
    assert value == 3 * a * d * p0
    return value


def connection(b, kappa, multiple):
    """The sheared residue and the conjugation fixing the moving plane."""
    R = diag(0, -b, b)
    R[2, 1] = kappa / t
    S = diag(1, t if multiple else 1, 1)
    A = (S.inv() * (R * S + t * diff(S))).applyfunc(expand)
    assert A == Matrix([[0, 0, 0], [0, int(multiple) - b, 0], [0, kappa, b]])
    E = Matrix([[0, 0, 0], [p1, 0, 0], [p2, 0, 0]])
    P = eye(3)
    P[1:, 0] = -A[1:, 1:].inv() * E[1:, 0]
    assert ((A + E) * P - P * A).applyfunc(expand) == 0 * eye(3)
    for i in range(1, 5):
        assert all(i + x - z != 0 for x in A.diagonal() for z in A.diagonal())


def main():
    print("ordinary:", ordinary())
    for b in [Rational(1, 2), Rational(2, 3)]:
        print("multiple:", b, moving(b))
    for n in (6, 4, 3):
        connection(Rational(1, n), 0, False)
    connection(Rational(1, 2), 0, True)
    connection(Rational(1, 2), 1 / (2 * pi * I), True)
    connection(Rational(2, 3), symbols("tau") / 3, True)
    print("residue conjugations: 6 types")


if __name__ == "__main__":
    main()
