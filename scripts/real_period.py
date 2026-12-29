"""Exact inequalities for the two real fibres in §9. No numerical quadrature. Python 3 + SymPy."""
from fractions import Fraction as Q
from math import isqrt

from sympy import Matrix, Poly, Rational, diag, expand, symbols, zeros


def check_polynomials():
    # Schütt--Top, arXiv:math/0510063, Proposition 1.1.
    t = symbols("t")
    f = Poly.from_list([1, 6, 21, 50, 86, 114, 109, 74, 28], t).as_expr()
    g = Poly.from_list([1, 9, 45, 156, 408, 846, 1416, 1932, 2136, 1873,
                        Rational(2517, 2), Rational(1167, 2), Rational(299, 2)], t).as_expr()
    p = Poly.from_list([4, 15, 38, 61, 62, 59], t).as_expr()
    assert expand(4*(g**2-f**3)-27*p) == 0
    assert expand(p.diff(t)-5*(2*t**2+3*t)**2) == 69*t**2+122*t+62

    # Picard--Fuchs equation in the companion paper cusp-periods.tex.
    u = symbols("u")
    cubic = u**3-3*f*u+2*g
    a, b = -p.diff(t)/12, -Rational(19, 3)
    assert expand(2*f*g.diff(t)-3*f.diff(t)*g) == -513
    for k, (row, h) in enumerate([
        (a+b*u, 4*f*b+2*a*u-2*b*u**2),
        (-b*f-a*u, 4*g*b-2*f*b*u+2*a*u**2),
    ]):
        assert expand(-p*u**k*cubic.diff(t)-2*row*cubic
                      -2*h.diff(u)*cubic+h*cubic.diff(u)) == 0
    q = 16*t**3+36*t**2+48*t+Rational(115, 4)
    assert expand(p*(q+a.diff(t))+a**2-b**2*f) == 0
    assert 122**2 < 4*69*62
    for expr in [f**3-361*p, 7*f.subs(t, -2-t)-3*f, -5*p.subs(t, -2-t)-p]:
        assert min(Poly(expr, t).all_coeffs()) >= 0

    left, right = Rational(-187, 100), Rational(-467, 250)
    assert -17 < 100*p.subs(t, left) < -16 and p.subs(t, right) > 0
    assert g.subs(t, left) < 0
    assert min(Poly(f.subs(t, right-t) - Rational(122, 100), t).all_coeffs()) > 0
    assert Q(122, 100)**3 > Q(27, 4)*Q(17, 100)
    # On [0,1] combine -2*t^7 and -6*t^5 with 7*t^6 and 11*t^4.
    coeffs = Poly(f.subs(t, t-1), t).all_coeffs()
    assert coeffs == [1, -2, 7, -6, 11, 4, 0, 12, 1]
    assert sum(max(0, a) for a in coeffs) <= 36
    assert g.subs(t, -1) > 0 and 36**3 + Q(27, 4)*59 < 256**2


def log_bounds(x):
    """Log of a positive rational, using 2 atanh((x-1)/(x+1))."""
    assert x > 0
    y = (x-1)/(x+1)
    n = 48
    s = 2*sum(y**k/k for k in range(1, 2*n, 2))
    tail = 2*abs(y)**(2*n+1)/((2*n+1)*(1-y*y))
    return s-tail, s+tail


def check_constants():
    def roots(n):
        low = isqrt(n*10**12)
        return Q(low, 10**6), Q(low+1, 10**6)

    a, b = roots(2)
    c, d = roots(3)
    e, f = roots(5)
    g, h = log_bounds(Q(3, 7))
    low = 2*log_bounds(1+a)[0] + log_bounds((2*c)**3*e/27)[0]/2 + 3*g/4
    high = 2*log_bounds(1+b)[1] + log_bounds((2*d)**3*f/27)[1]/2 + 3*h/4
    assert Q(17, 10) < low < high < Q(18, 10)
    assert (2/c)**4*Q(7, 3) < Q(144, 100)**4
    assert log_bounds(Q(19))[0] > Q(29, 10)
    assert a + log_bounds(8/(3*d))[0] > Q(18, 10)
    assert 2*log_bounds(1+b)[1] + log_bounds((2*d)**3/27*Q(5, 2))[1]/2 < 3
    assert Q(14, 100)*2*d < Q(3, 4)


def check_cusp():
    # At infinity the twisted real locus meets E9,E10 with opposite signs.
    N = diag(*([-2]*18))
    for i in range(17):
        N[i, i+1] = N[i+1, i] = 1
    q = Matrix([-i for i in range(1, 10)] + list(range(9, 0, -1)))/19
    rhs = zeros(18, 1)
    rhs[8], rhs[9] = 1, -1
    assert N*q == rhs and q.dot(N*q) == -Rational(18, 19)
    G = Matrix([[2, 1], [1, 10]])
    e, f = G.eye(2).columnspace()
    p = 3*(e-2*f)/19
    assert e.dot(G*p) == 0 and p.dot(G*p) == Rational(18, 19)
    assert (e-2*f).dot(G*G.inv()[:, 0]) == 1
    # Multiplication by 1-2*tau on the dual lattice, tau^2=tau-5.
    assert Matrix([[1, 10], [-2, -1]])*G.inv() == Matrix.hstack(-f, e)
    print("Real intersections, orthogonal projections and dual period lattice verified.")


if __name__ == "__main__":
    check_polynomials()
    check_constants()
    print("Picard--Fuchs equation, discriminant, coefficient, root and log bounds verified.")
    check_cusp()
