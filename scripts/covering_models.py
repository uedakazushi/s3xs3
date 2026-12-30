"""Check the integral examples of covering-models.tex, Sections 9 through 11.

Python 3.8+ and SymPy.  This checks integral representations only, not
the existence of their complex periods.  HNF bases act on columns.  The
matrix order calculation and the two finite counts use exact arithmetic.
"""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import gcd

from sympy import Matrix, Rational, expand, eye, symbols, zeros
from sympy.matrices.normalforms import hermite_normal_form as hnf


def example():
    A = Matrix([[-1, 0, 1], [0, 1, 0], [-3, 0, 2]])
    B = Matrix([[2, -1, 1], [3, -2, 2], [3, -3, 2]])
    C = Matrix([[-2, 1, 0], [-3, 1, 1], [0, 0, 1]])
    k = Matrix([1, 0, 3])
    D = eye(3) + k * Matrix([[-3, 1, 1]])
    mats = [
        M.row_join(a * k).col_join(Matrix([[0, 0, 0, 1]]))
        for M, a in zip((A, B, C, D), (-1, 0, 0, 1))
    ]
    return mats


def family(t):
    A = Matrix([[-1, 0, 1], [-6, 1, 2], [-3, 0, 2]])
    B = Matrix([[-7, 3, -1], [-18, 7, -2], [3, -3, 2]])
    k = Matrix([1, 3, 3])
    l = Matrix([[3, -4, 3]])
    D = eye(3) + t * k * l
    C = (A * B).inv() * (eye(3) - t * k * l)
    z = [Matrix([0, 6, 3]), Matrix([7, 18, 3]), zeros(3, 1), 4 * k]
    return [
        M.row_join(v).col_join(Matrix([[0, 0, 0, 1]])) for M, v in zip((A, B, C, D), z)
    ]


def integral(a):
    assert all(x.is_Integer for x in a)
    return Matrix(a.tolist())


def index(a):
    """Index of the span in its saturation, for a full-column-rank matrix."""
    return abs(hnf(a.T).det())


def check_data(ms, width=1):
    T, d, L = [], [], []
    prefix = eye(4)
    for M, order, r in zip(ms, (6, 6, 3, 0), (2, 2, 2, 1)):
        assert M.det() == 1
        if order:
            assert all((M**j == eye(4)) == (j == order) for j in range(1, order + 1))
        else:
            assert (M - eye(4)) ** 2 == zeros(4)
        A = M[:3, :3]
        D = hnf((M - eye(4))[:3, :])
        assert D.cols == r and index(D) == 1
        assert hnf(A - eye(3)) == (D if order else width * D)
        L.append(D)
        T.append(prefix[:3, :3] * D)
        d.append(D.gauss_jordan_solve((M - eye(4))[:3, :])[0])
        prefix *= M
    d = Matrix.vstack(*d)
    T = Matrix.hstack(*T)
    assert prefix == eye(4) and T * d == zeros(3, 4)
    assert d.rank() == 4 and hnf(d.T) == eye(4) and hnf(T) == eye(3)
    assert hnf(Matrix.hstack(*L)) == eye(3)
    assert hnf(d[:, :3].T) == eye(3)
    C = ms[2]
    assert C[:, 3] == eye(4)[:, 3] and (C - eye(4))[:3, :3].rank() == 2
    assert ((C - eye(4)) ** 2 % 3) != zeros(4)
    k = L[3]
    assert k % 3 == eye(3)[:, 0]
    for M, sign in zip(ms, (-1, -1, 1, 1)):
        assert (M[:3, :3] * k - sign * k) % 3 == zeros(3, 1)


def order(ms):
    # Put the entries of w tensor v first. HNF columns supported on the
    # first three rows span the integral intersection with that subspace.
    coords = [(j, 3) for j in range(3)]
    coords += [p for p in product(range(4), repeat=2) if p not in coords]

    def pack(a):
        return Matrix([a[i, j] for i, j in coords])

    def unpack(col):
        a = zeros(4)
        for (i, j), x in zip(coords, col):
            a[i, j] = x
        return a

    H = pack(eye(4))
    while True:
        nxt = hnf(
            Matrix.hstack(
                H, *(pack(unpack(v) * M) for v in H.columnspace() for M in ms)
            )
        )
        if H == nxt:
            break
        H = nxt
    return H


def translation_lattice(H):
    J = Matrix.hstack(*(x[:3, :] for x in H.columnspace() if x[3:, :] == zeros(13, 1)))
    assert J == Matrix.diag(1, 3, 3) and H.cols == 13
    return J


def order_checks():
    # All words lie in a rank-13 algebra of block upper triangular matrices.
    U = family(1)
    fixed = order(U[:2])
    active = [i for i in range(16) if i not in (12, 13, 14)]
    inv = fixed[active, :].inv()
    integral(36 * inv)
    assert any(not a.is_Integer for a in 18 * inv)
    assert any(not a.is_Integer for a in 12 * inv)
    ref = order(U)
    translation_lattice(ref)
    for t in range(1, 36):
        if gcd(t, 6) == 1:
            check_data(family(t), t)
            assert order(family(t)) == ref
    assert ref[active, :].det() == 3**7
    print("common order for all 12 residue classes mod 36")


def parity_checks():
    # Check the determinants and the exact two-frame charts on four edges.
    s = symbols("s")
    q = 3 * s * s - 3 * s + 1
    r = s * s - s + 1
    cases = [
        (
            example(),
            Matrix([[5, 0, -2]]),
            1,
            [5 - 4 * s, 1 + 4 * s, 5 - 3 * s, 2 + 3 * s],
            [5 - 4 * s, 1 + s, 2 * q, 2 + 3 * s],
        ),
        (
            family(1),
            Matrix([[4, -1, 0]]),
            0,
            [4 - 2 * s, 2 + 8 * s, 10 - 9 * s, 1 + 3 * s],
            [1 - 2 * s, (2 * s - 1) * (9 * s + 1), 10 * q, 10 - 9 * s],
        ),
    ]
    for ms, h, ix, first, second in cases:
        P = eye(3)
        for i, M in enumerate(ms):
            A = M[:3, :3]
            Q = P * (eye(3) + s * (A - eye(3)))
            assert expand(Q.det() - (r, r, q, 1)[i]) == 0
            d = (h * Q)[0]
            v = d * Q[:, 1] - (h * Q)[1] * Q[:, 0]
            assert expand(d - first[i]) == expand(v[ix] - second[i]) == 0
            if ix == 0 and i in (0, 1):
                assert expand(2 * v[2]).subs(s, Rational(1, 2)) == (-3, 6)[i]
            P = P * A
        assert P == eye(3)
    # t varies continuously in the second family and the edges stay invertible.
    t = symbols("t")
    P = eye(4)
    for M, det in zip(family(t), (r, r, q, 1)):
        P = P * M
        assert expand((eye(4) + s * (M - eye(4))).det() - det) == 0
    assert (P - eye(4)).applyfunc(expand) == zeros(4)
    print("straight segment parity: excluded 0, family 1")


def space(n):
    return list(product(range(3), repeat=n))


def lin(A, x):
    return tuple(sum(int(a) * b for a, b in zip(row, x)) % 3 for row in A.tolist())


def plus(x, y):
    return tuple((a + b) % 3 for a, b in zip(x, y))


def minus(x, y):
    return tuple((a - b) % 3 for a, b in zip(x, y))


def quotients():
    # All quotient kernels in B/(K_*+3B), with v surjective on the kernel.
    yield zeros(0, 4)
    for a, b in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        for t in range(3):
            yield Matrix([[0, a, b, t]])
    for r, s in product(range(3), repeat=2):
        yield Matrix([[0, 1, 0, r], [0, 0, 1, s]])


def affine_orbits(gs, Q):
    # The shifts for reduced fibres must have a fixed point. On the
    # triple fibre we choose the zero representative of the norm RHS.
    u = (0,) * len(Q[0])
    loc = []
    for j, g in enumerate(gs):
        if j == 2:
            loc.append([x for x in Q if plus(plus(x, lin(g, x)), lin(g * g, x)) == u])
        else:
            loc.append(list({minus(lin(g, x), x) for x in Q}))
    # Count separately for *all* RHS of the unique product relation.
    prod = eye(len(u))
    prefix = []
    for g in gs:
        prefix.append(prod)
        prod = (prod * g) % 3
    assert prod == eye(len(u))
    raw = Counter()
    orbits = {q: set() for q in Q}
    changes = [tuple(minus(x, lin(g, x)) for g in gs) for x in Q]
    for shifts in product(*loc):
        rhs = reduce(plus, (lin(g, x) for g, x in zip(prefix, shifts)), u)
        raw[rhs] += 1
        orbits[rhs].add(
            min(tuple(plus(x, y) for x, y in zip(shifts, c)) for c in changes)
        )
    deck = sum(all(x == u for x in c) for c in changes)
    n = reduce(lambda a, b: a * len(b), loc, deck)
    assert all(
        len(orbits[q]) * len(Q) ** 2 == n and raw[q] * deck == len(orbits[q]) * len(Q)
        for q in Q
    )
    return len(orbits[u]), deck


def fundamental_group(ms, P):
    # Lift K' integrally using all residue classes. In this sample the
    # smooth triple is the only multiple fibre.
    K = hnf(
        Matrix.hstack(
            3 * eye(3), *(Matrix(x) for x in space(3) if not any(lin(P, x + (0,))))
        )
    )
    B = hnf(
        Matrix.hstack(3 * eye(4), *(Matrix(x) for x in space(4) if not any(lin(P, x))))
    )
    assert abs(K.det()) == abs(B.det()) == 3**P.rows
    images = []
    for j, M in enumerate(ms):
        H = hnf(((M - eye(4)) * B)[:3, :])
        if j != 2:
            assert (
                index(integral(K.inv() * H)) == 1
            )  # all reduced fibres stay irreducible
        images.append(H)
    return abs(hnf(integral(K.inv() * Matrix.hstack(*images))).det())


def count(ms, width):
    check_data(ms, width)
    print("K_* =", translation_lattice(order(ms)).tolist())
    tally = Counter()
    rows = []
    for P in quotients():
        Q = space(P.rows)
        cols = P.rref()[1]
        right_inverse = eye(4)[:, list(cols)]
        assert P * right_inverse == eye(P.rows)
        gs = [(P * M * right_inverse) % 3 for M in ms]
        if any((P * M - g * P) % 3 != zeros(P.rows, 4) for M, g in zip(ms, gs)):
            continue
        tally["stable"] += 1
        c = gs[2]
        norm = eye(P.rows) + c + c * c
        rhs = lin(P, (0, 0, 0, 1))
        if rhs not in {lin(norm, x) for x in Q}:
            continue
        assert not any(rhs)
        tally["norm"] += 1
        n, deck = affine_orbits(gs, Q)
        rows.append((len(Q), n, deck, fundamental_group(ms, P)))
    print("stable, pass norm test:", tally["stable"], tally["norm"])
    print("degree, classes, deck, fundamental:", rows)
    assert rows == [(1, 1, 1, 1), (3, 3, 1, 3), (9, 3, 3, 1)]
    assert sum(t[1] for t in rows) == 7


def homology_checks(ms):
    """Check the lattice terms in the proof of Theorem 11.1."""

    def coinvariant_index(actions):
        D = Matrix.hstack(*(M - eye(M.rows) for M in actions))
        return abs(hnf(D).det())

    def wedge(M):
        pairs = list(combinations(range(M.rows), 2))
        return Matrix([[M.extract(i, j).det() for j in pairs] for i in pairs])

    for j in (3, 9):
        S = Matrix.diag(1, j // 3, 3, 1)
        U = [integral(S.inv() * M * S) for M in ms]
        K = [M[:3, :3] for M in U]
        ext = coinvariant_index([wedge(M) for M in U])
        kval = coinvariant_index(K)
        dual = coinvariant_index([M.T for M in K])
        assert (kval, dual, ext) == ((3, 1, 3) if j == 3 else (1, 3, 1))
        # N_j is the index-3 saturation of (C_0-1)B_j. The averaging
        # projection along N_j is integral in both lattices.
        C = U[2]
        P = integral((eye(4) + C + C * C) / 3)
        assert P * P == P and C * P == P
        I = hnf(P)
        N = hnf(eye(4) - P)
        assert abs(I.row_join(N).det()) == 1 and I.cols == N.cols == 2
        D = hnf(C - eye(4))
        assert index(D) == 3
        # Mod 3, try every meridian parameter with v a unit. Its wedge
        # relations kill the full vertical group and the boundary has index 3.
        terms = Matrix.hstack(*(wedge(M) - eye(6) for M in U))
        for v in space(2):
            lam = I * Matrix(v)
            if lam[3] % 3 == 0:
                continue
            assert abs(hnf((3 * eye(2)).row_join(Matrix(v))).det()) == 3
            A = lam.row_join(N)
            rel = Matrix(
                [
                    [A.extract(r, (0, i)).det() for i in (1, 2)]
                    for r in combinations(range(4), 2)
                ]
            )
            assert abs(hnf(terms.row_join(rel)).det()) == 1
    print("tower: wedge coinvariants 3, 1; remaining boundary indices 3, 3")


def main():
    parity_checks()
    order_checks()
    count(example(), 1)
    homology_checks(example())
    for t in (1, 5):
        count(family(t), t)
        homology_checks(family(t))


if __name__ == "__main__":
    main()
