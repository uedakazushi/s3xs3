"""Check the integral lattices and orders in cusp-isogenies.tex, Section 8.

Python 3.8+ and SymPy. No floating point or analytic tests. We enumerate the
primitive G-stable sublattices in two ways, using column Hermite normal forms
and the roots of the quadratic, and check every arrow including composites.
"""

from argparse import ArgumentParser
from collections import Counter
from math import gcd

from cone_periods import TRACES, e, u1, u2, v
from six_cusps import factors, square_action
from sympy import Matrix, divisors, eye, factorint, zeros


def integral(A):
    return all(x.is_Integer for x in A)


def mirror(n, width):
    t = TRACES[n]
    d = 2 - t
    assert n in (3, 4, 6) and width > d
    assert (width - d) % 2 == gcd(width, d) == 1
    G = Matrix([[width, t * width - 1], [1, t]])
    ms = []
    for sign in (1, -1):
        a, b = sign * width, sign * d
        P = Matrix([[1, 0, 0, 0], [a, 1, width, 0], [0, 0, 1, 0], [d, 0, b, 1]])
        E = Matrix(
            [[1, 0, 0, 0], [-a, 0, -1, 0], [0, 1, t, 0], [-width, -b, -t * b, 1]]
        )
        assert P * E == Matrix.diag(1, G, 1) - (width - d) * v * e.T
        ms.extend((P, E))
    return G, ms


def lattices(n, w, G):
    # Only odd indices can occur. Include inert primes and 3^k to check
    # that the forbidden indices do not pass the direct lattice test.
    t = TRACES[n]
    for m in divisors(w):
        if m % 2 == 0:
            continue
        by_hnf = set()
        for a in divisors(m):
            h = m // a
            for b in range(a):
                if gcd(gcd(a, b), h) != 1:
                    continue
                # Column basis, using the upper triangular HNF mod a.
                # The condition L^(-1) G L integral is tested by adjugates.
                x, y, z, t0 = (int(i) for i in G)
                if all(
                    r % m == 0
                    for r in (
                        h * x * a - b * z * a,
                        h * (x * b + y * h) - b * (z * b + t0 * h),
                        a * z * a,
                        a * (z * b + t0 * h),
                    )
                ):
                    by_hnf.add((a, b, h))
        roots = [r for r in range(m) if (r * r - t * r + 1) % m == 0]
        assert by_hnf == {(m, -r % m, 1) for r in roots}
        for r in roots:
            yield (m, r), Matrix.diag(1, Matrix([[m, -r], [0, 1]]), 1)


def check_vertex(n, w, ms, index, L):
    d = 2 - TRACES[n]
    g = w // index
    H = g * (v * e.T - e * v.T) + d * (u1 * u2.T - u2 * u1.T)
    assert gcd(d, g) == 1
    ops = [L.inv() * D * L for D in ms]
    assert all(integral(D) and D.det() == 1 and D.T * H * D == H for D in ops)
    assert ops[0] * ops[1] == ops[2] * ops[3]
    for P, E in (ops[:2], ops[2:]):
        assert factors(P - eye(4)) == (1,)
        assert factors(E - eye(4)) == (1, 1)
        assert E**n == eye(4)
        # Invariant cycle with v=1 and the index of the projected lattice.
        b0 = v.copy()
        b0[1:3, 0] = -(E[3, 1:3] * (E[1:3, 1:3] - eye(2)).inv()).T
        assert integral(b0) and E.T * b0 == b0
        proj = sum(((E.T) ** j for j in range(n)), zeros(4)) / n
        assert integral(d * proj) and integral(proj[3, :])
        assert factors((proj * n).extract([0, 3], range(4))) == (n // d, n)
    for arr in (ops, [D.T for D in ops]):
        assert factors(Matrix.hstack(*(D - eye(4) for D in arr))) == (1,) * 3
    test = Matrix.vstack(*(square_action(D) - eye(6) for D in ops))
    assert factors(test) == (1,) * 5
    assert test * Matrix([0, 0, d, -g, 0, 0]) == zeros(test.rows, 1)
    return ops


def check(n, width):
    G, ms = mirror(n, width)
    classes = dict(lattices(n, width, G))
    matrices = {
        key: check_vertex(n, width, ms, key[0], L) for key, L in classes.items()
    }
    count = 1
    max_degree = 1
    for p, a in factorint(width).items():
        if p % n == 1:
            count *= 1 + 2 * a
            max_degree *= p**a
        if p == 3 and n == 6:
            count *= 2
            max_degree *= 3
    assert count == len(classes)
    assert max_degree == max(m for m, r in classes)
    arrows = Counter()
    for y, Ly in classes.items():
        m, r = y
        incoming = Counter()
        for x, Lx in classes.items():
            j, s = x
            pull = Lx.inv() * Ly
            assert integral(pull) == (m % j == 0 and (r - s) % j == 0)
            if not integral(pull):
                continue
            deg = m // j
            assert factors(pull) == (1, 1, 1, deg)
            for i, (A, B) in enumerate(zip(matrices[x], matrices[y])):
                assert A * pull == pull * B
                if i % 2 == 0:
                    # Trivial action at the ordinary points.
                    assert integral(pull.inv() * (A - eye(4)))
                else:
                    # The two ramified points have invertible 1-E on the quotient.
                    assert factors(pull.row_join(A - eye(4))) == (1,) * 4
            incoming[deg] += 1
            if deg != 1:
                arrows[deg] += 1
        assert incoming == Counter(divisors(m))
    print(
        f"n={n} w={width} T={G.trace()} vertices={count} "
        f"max_degree={max_degree} arrows={dict(sorted(arrows.items()))}"
    )
    return count


def main():
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--through",
        type=int,
        metavar="BOUND",
        help="test all mirrored widths up to BOUND",
    )
    group.add_argument(
        "--case", nargs=2, metavar=("N", "WIDTH"), type=int, action="append"
    )
    args = parser.parse_args()
    cases = args.case or [
        (3, 14),
        (4, 5),
        (4, 25),
        (4, 65),
        (6, 6),
        (6, 18),
        (6, 42),
        (6, 294),
    ]
    if args.through is not None:
        cases = [
            (n, w)
            for n in (3, 4, 6)
            for d in (2 - TRACES[n],)
            for w in range(d + 1, args.through + 1, 2)
            if gcd(w, d) == 1
        ]
        if not cases:
            parser.error("no examples within the bound")
    print(
        "Tested cases:",
        len(cases),
        "total lattices:",
        sum(check(*pair) for pair in cases),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    main()
