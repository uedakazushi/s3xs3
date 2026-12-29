"""Exterior signs, quadrics and nilpotents in seven-cusps (Python 3.8+, SymPy).

Only tests the finite algebra. Does not assume or certify existence of the
geometric seven-cusp case.
"""

from itertools import product

from sympy import QQ, Matrix, expand, groebner, symbols

# Ordered basis: eta, dx, dy, xi, dbar(x), dbar(y). A form is a dictionary
# of strictly increasing tuples with integer coefficients.


def wedge(a, b):
    result = {}
    for u, p in a.items():
        for v, q in b.items():
            if set(u).intersection(v):
                continue
            idx = tuple(sorted(u + v))
            result[idx] = result.get(idx, 0) + p * q * (-1) ** sum(
                i > j for i in u for j in v
            )
    return {k: v for k, v in result.items() if v}


def line(i):
    return {(i,): 1}


def interior(i, a):
    return {
        k[: k.index(i)] + k[k.index(i) + 1 :]: v * (-1) ** k.index(i)
        for k, v in a.items()
        if i in k
    }


def op(A, a):
    i, j = A
    return wedge(line(j), interior(i, a))


def exterior():
    eta, xi = line(0), line(3)
    rho = wedge(line(1), line(2))
    vol = wedge(eta, rho)
    s = (0, 3)
    sign_checks = 0
    vectors = list(product(range(3), range(3, 6)))
    for A, B in product(vectors, repeat=2):
        theta = op(B, rho)
        alpha = op(A, vol)
        assert interior(0, op(B, vol)) == theta
        q = wedge(wedge(xi, op(A, theta)), vol)
        assert wedge(wedge(alpha, xi), theta) == q
        assert wedge(op(s, op(A, op(B, vol))), vol) == q
        if q:
            sign_checks += 1
        if B[0] != 0:
            assert op(B, vol) == wedge(eta, theta)
        for C in vectors:
            p = wedge(op(A, op(B, vol)), op(C, vol))
            r = wedge(op(A, op(B, op(C, vol))), vol)
            assert p == {key: -v for key, v in r.items()}
    assert sign_checks == 4
    print("Exterior signs checked for all basis vectors")


def quadrics():
    b, k, n, x, u, y, z = symbols("b k n x u y z")
    m = -n * k / b
    s, t = -n * x, -2 * b * (u - x) / k
    q = Matrix([[0, 0, b], [0, k, 0], [b, 0, 0]])
    N = Matrix([[0, m, 0], [0, 0, n], [0, 0, 0]])
    assert (N.T * q + q * N).is_zero_matrix
    h = Matrix([u, y, z])

    def pairing(a, d):
        return (a.T * q * d)[0]

    def cubic(s0, h0):
        return s0 * pairing(h, h) + 2 * x * pairing(h, h0)

    rows = []
    for i in range(3):
        e = Matrix.eye(3)[:, i]
        rows.append(cubic(-int(i == 2), N * e) + 2 * z * pairing(h, e))
    rows.append(cubic(1, -Matrix.eye(3)[:, 0]))
    target = [
        2 * b * z**2,
        2 * k * (s + y) * z,
        -k * y * (y + 2 * s),
        k * (y**2 - t * z),
    ]
    assert all(expand(p - q0) == 0 for p, q0 in zip(rows, target))
    print("Primary relations checked with m*b=-n*k")


def rings():
    s, t, y, z = symbols("s t y z")
    contact = [z**2, (s + y) * z, y**2 - t * z, y * (y + 2 * s)]
    other = [y * (y + 2 * s), s**2 * y]
    G = groebner(contact, z, y, s, t, order="grevlex", domain=QQ)
    H = groebner(other, y, s, t, order="grevlex", domain=QQ)

    def vanishes(ideal, p):
        return ideal.reduce(p)[1] == 0

    assert all(vanishes(G, y**a * z ** (3 - a)) for a in range(4))
    assert not vanishes(G, s * z)
    assert all(vanishes(G, r * s * z) for r in (s, t, y, z))
    assert not vanishes(G, y**2)
    assert vanishes(H, y**3) and not vanishes(H, y**2)
    K = QQ.frac_field(t)
    removed = [(p.subs(z, y**2 / t) * t**2).expand() for p in contact]
    Gt = groebner(removed, y, s, domain=K)
    Ht = groebner(other, y, s, domain=K)
    assert Gt == Ht
    print("Nilpotent ideals and elimination over Q(t) checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    exterior()
    quadrics()
    rings()
