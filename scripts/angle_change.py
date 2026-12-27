"""Exact chart, period and meridian identities in s3xs3, §§9, 13 (Python 3, SymPy)."""
from sympy import Matrix, symbols


def check_fan():
    j, other, l, theta = symbols("j j_prime l theta")
    # Columns of the lattice map from the X,Y,t cover into Z,W,t.
    cover = Matrix([[1, -1, 0], [j, 19-j, 0], [0, 0, 1]])
    assert cover.det() == 19
    L = Matrix([0, 0, 0, 1])
    P = Matrix([1, 19*l+j, 1, 0])
    new = Matrix([1, 19*l+other, 1, 1])
    Q = Matrix([0, 19*l, 1, 0])
    next_Q = Q.subs(l, l+1)
    for x, y, ray in [(l, l, Q), (l+1, l, P), (l+1, l+1, next_Q)]:
        assert (cover * Matrix([x, y, 1])-ray[:3, :]).expand().is_zero_matrix
    project = Matrix([[theta, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    for edge, shift in [(Q, 0), (next_Q, 19)]:
        for rays, offset in [([edge, P, new], j), ([edge, new, L], other)]:
            cone = Matrix.hstack(*rays)
            assert abs(cone.extract([0, 2, 3], [0, 1, 2]).det()) == 1
            assert ((project * cone).det()**2 - (theta+offset-shift)**2).expand() == 0
    assert (19*(P+L-new)-(j-other)*(next_Q-Q)).expand().is_zero_matrix
    print("Index 19, four smooth cones, projected determinants and meridian relation verified.")


def check_twists():
    # Rows are characters of (X,Y,t).  Inversion sends (X,Y) to (t/X,1/Y).
    l, a, d, u, v, tau = symbols("l a d u v tau")
    inversion = Matrix([[-1, 0, 1], [0, -1, 0], [0, 0, 1]])
    swap = Matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])

    def chart_a(k):
        return Matrix([[1, 0, -k], [-1, 0, k+1], [0, 1, -k]])

    def chart_b(k):
        return Matrix([[0, 1, -k], [0, -1, k+1], [1, 0, -k-1]])

    assert chart_a(-l)*inversion == swap*chart_a(l)
    assert chart_b(-l-1)*inversion == swap*chart_b(l)
    # Ordered sums of positive meridians. First use the component meeting zero.
    def sums(x, y):
        return Matrix([[x, x+1], [y, y]])

    assert sums(-a-1, -d) == -sums(a, d)*Matrix([[0, 1], [1, 0]])
    assert sums(a, d).det() == -d
    # Integer logarithm of d(uD0+vD1) restricted to the two quotient periods.
    character = Matrix([[d*(v-u), u-a*(v-u)]])
    assert (character*sums(a, d)).expand() == Matrix([[d*u, d*v]])
    period = (character*Matrix([-tau, 1]))[0]
    assert (period - (u*(1+a+d*tau) - v*(a+d*tau))).expand() == 0
    # Columns in H_1(P): five simple values, infinity twice, and o.
    boundary = Matrix.eye(8)
    boundary[:, 6] = boundary[:, 5] + Matrix.eye(8)[:, 6]
    boundary[:, 7] = Matrix([-1]*6+[a, d])
    assert boundary.det() == d
    assert (boundary.subs(d, 0)*Matrix([1]*5+[1+a, -a, 1])).is_zero_matrix
    print("Twist involution, signed boundary, primitive kernel and periods verified.")


if __name__ == "__main__":
    check_twists()
    check_fan()
