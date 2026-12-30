"""Integral example in dominant-factorizations.tex, Section 10.

Python 3.8+ and SymPy.  All lattice and finite-field computations are
exact.  Existence of holomorphic periods is NOT tested.
"""

from itertools import combinations, product

from sympy import Matrix, Poly, Rational, eye, symbols, zeros
from sympy.matrices.normalforms import hermite_normal_form

I = eye(3)
A = Matrix([[1, 4, 14], [0, 2, 7], [0, -1, -3]])
B = Matrix([[-5, 1, 0], [-21, 4, 0], [7, -2, 1]])
P = (A * B).inv()
k = Matrix([1, 2, 1])
ell = Matrix([[0, 1, -2]])
E = Matrix([[1, 4, 0], [0, 1, 0], [0, 4, 1]])
p = 7


def hnf(mat):
    assert integral(mat)
    return hermite_normal_form(Matrix(mat.tolist()))


def integral(mat):
    return all(a.is_Integer for a in mat)


def order(mats):
    # Columns are words flattened in row-major order.
    h = I.reshape(9, 1)
    while True:
        h1 = hnf(
            Matrix.hstack(
                h,
                *(
                    (v.reshape(3, 3) * m).reshape(9, 1)
                    for v in h.columnspace()
                    for m in mats
                ),
            )
        )
        if h == h1:
            return h
        h = h1


def local_and_order():
    w, z = symbols("w z")
    D = I + w * k * ell
    C = P * (I - w * k * ell)
    assert k == P * k and ell * k == zeros(1, 1)
    assert (A * B * C * D - I).applyfunc(lambda a: a.expand()) == zeros(3)
    for m in (A, B, C):
        assert m.charpoly(z).as_expr() == z**3 - 1
    assert (A - I) ** 2 % 3 != zeros(3)
    assert (B - I) ** 2 % 3 != zeros(3)
    assert [w0 for w0 in range(3) if (C.subs(w, w0) - I) ** 2 % 3 == zeros(3)] == [1]
    assert hnf(Matrix.hstack((A - I).T, (B - I).T)) == I
    L = hnf(Matrix.hstack(A - I, B - I))
    assert L == Matrix([[19, 12, 8], [0, 1, 0], [0, 0, 1]])
    assert (L.inv() * k)[0] == -Rational(31, 19)

    # The continuous deformation to three equal rotations uses a
    # totally real cubic with a cyclic permutation of the embeddings.
    S = Matrix([[0, 0, 1], [1, 0, 5], [0, 1, 2]])
    T = A * S * A.inv()
    f = Poly(z**3 - 2 * z**2 - 5 * z - 1, z)
    assert S.charpoly(z).as_expr() == f.as_expr()
    assert f.is_irreducible and f.discriminant() > 0
    assert T == 4 * I + 2 * S - S**2
    assert B == (S * T.inv()) ** 2 * A

    R = order([A, B])
    assert R.det() == 7**6 * 19**3
    assert integral(133 * R.inv())
    R1 = order([A, B, I + 7 * k * ell])
    assert R1.det() == 7**6
    assert integral(7 * R1.inv())
    assert E.det() == 1
    assert E.inv() * k == Matrix([-7, 2, -7])
    for m, diag in zip((A, B, P), ((1, 2, 4), (2, 4, 1), (4, 1, 2))):
        assert E.inv() * m * E % 7 == Matrix.diag(*diag)
    print("orders: 7^6 19^3, 7^6; all w in 7Z with 19 not dividing w")


def lines():
    for pivot in range(3):
        for rest in product(range(p), repeat=2 - pivot):
            yield Matrix([0] * pivot + [1] + list(rest))


def representatives(mats):
    # Sublattices of index 7 or 49 are inverse images of planes or
    # lines.  Include the whole lattice but omit its scalar multiple.
    yield I
    for line in lines():
        if all(line.cross(m * line) % p == zeros(3, 1) for m in mats):
            yield hnf((p * I).row_join(line))
        if all(line.cross(m.T * line) % p == zeros(3, 1) for m in mats):
            u = next(i for i in range(3) if line[i] == 1)
            yield hnf(
                Matrix.hstack(
                    p * I, *(I[:, j] - line[j] * I[:, u] for j in range(3) if j != u)
                )
            )


def index_power(mat):
    for r in range(4):
        if abs(mat.det()) == p**r:
            return r
    raise ValueError(mat)


def eps(mat, mats):
    # For w=7, (A_i - 1)Z_7^3 is the moving plane lattice, i=1,2,3.
    s = 0
    for m in mats[:3]:
        j = index_power(hnf(Matrix.hstack(mat, m - I)))
        s += index_power(mat) - j
    s += int(not integral(mat.inv() * k))
    return s - 2 * index_power(mat)


def intersection(a, b):
    # Prime power denominators only.  Duality turns intersection into sum.
    return hnf((p * a.inv().T).row_join(p * b.inv().T)).inv().T * p


def poset():
    D = I + p * k * ell
    mats = [A, B, P * D.inv(), D]
    reps = list(representatives(mats))
    assert len(reps) == 7
    nodes = []
    for r in reps:
        T = r * Rational(p) ** (-eps(r, mats))
        assert all(integral(T.inv() * m * T) for m in mats)
        nodes.append(T)
    root = E * Matrix.diag(7, 1, 7)
    coords = []
    for node in nodes:
        xs = [
            next(
                j
                for j in range(3)
                if integral(node.inv() * root[:, i] / p**j)
                and not integral(node.inv() * root[:, i] / p ** (j + 1))
            )
            for i in (0, 2)
        ]
        assert integral(node.inv() * root[:, 1]) and not integral(
            node.inv() * root[:, 1] / p
        )
        assert node.det() * p ** sum(xs) == root.det()
        coords.append(tuple(xs))
    assert sorted(coords) == [(0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (2, 2)]

    def below(x, y):
        return integral(nodes[y].inv() * nodes[x])

    def equal(a, b):
        return integral(a.inv() * b) and integral(b.inv() * a)

    ids = range(7)
    for i, j in product(ids, repeat=2):
        u, v = coords[i], coords[j]
        assert below(i, j) == all(a <= b for a, b in zip(u, v))
        low, high = (coords.index(tuple(map(f, u, v))) for f in (min, max))
        assert equal(intersection(nodes[i], nodes[j]), nodes[low])
        assert equal(hnf((7 * nodes[i]).row_join(7 * nodes[j])) / 7, nodes[high])
    edges = [
        (i, j)
        for i, j in product(ids, repeat=2)
        if i != j
        and below(i, j)
        and not any(below(i, r) and below(r, j) for r in ids if r not in (i, j))
    ]
    assert len(edges) == 8 and all(
        nodes[i].det() == p * nodes[j].det() for i, j in edges
    )
    paths = []
    first, last = coords.index((0, 0)), coords.index((2, 2))
    for path in combinations(sorted(ids, key=lambda i: sum(coords[i])), 5):
        if (
            path[0] == first
            and path[-1] == last
            and all(edge in edges for edge in zip(path, path[1:]))
        ):
            paths.append(path)
    assert len(paths) == 4
    print("coordinates:", sorted(coords))
    print("8 edges, 4 maximal chains, degree 7^4")


if __name__ == "__main__":
    local_and_order()
    poset()
