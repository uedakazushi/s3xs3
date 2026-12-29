"""Exact checks for papers/nonfinite-intersections.tex, standard Python >=3.8.

A point condition is the vanishing of Taylor coefficients in parameters
(v,u) with weight (b,1). Use the quotient rings directly. No differentiation
or division by factorials is used in positive characteristic.
"""

import argparse
from fractions import Fraction
from math import comb


def monomials(d):
    for i in range(d + 1):
        for j in range(d + 1 - i):
            yield i, j, d - i - j


def eliminate(rows, p):
    """Row reduction over Q for p=0, or a prime field."""
    basis = {}
    for entries in rows:
        x = {j: a % p if p else Fraction(a) for j, a in enumerate(entries) if a}
        while x:
            i = max(x)
            if not x[i]:
                x.pop(i)
                continue
            if i not in basis:
                inv = pow(x[i], -1, p) if p else 1 / x[i]
                basis[i] = {
                    j: (t * inv) % p if p else t * inv for j, t in x.items() if t
                }
                break
            c = x[i]
            for j, b in basis[i].items():
                t = x.get(j, 0) - c * b
                if p:
                    t %= p
                if t:
                    x[j] = t
                else:
                    x.pop(j, None)
    return basis


def rank(rows, p):
    return len(eliminate(rows, p))


def kernel(mons, rows, p):
    pivots = eliminate(rows, p)
    for i in range(len(mons)):
        if i in pivots:
            continue
        vals = {i: 1}
        for j, e in sorted(pivots.items()):
            val = -sum(v * vals.get(t, 0) for t, v in e.items() if t != j)
            if p:
                val %= p
            if val:
                vals[j] = val
        for r in rows:
            check = sum(r[j] * v for j, v in vals.items())
            assert (check % p if p else check) == 0
        yield {mons[j][:2]: v for j, v in vals.items()}


def products(n, pieces, mons):
    for j in range(1, n // 2 + 1):
        for i, u in enumerate(pieces[j]):
            for w in pieces[n - j][i if 2 * j == n else 0 :]:
                val = {}
                for (x, y), v in u.items():
                    for (xx, yy), z in w.items():
                        key = (x + xx, y + yy)
                        val[key] = val.get(key, 0) + v * z
                yield [val.get(m[:2], 0) for m in mons]


def power(c, n, k):
    return comb(n, k) * c ** (n - k) if 0 <= k <= n else 0


def jets(d, n, a, triangle):
    """Columns are homogeneous x^i y^j z^k. Each chart is written below."""
    mons = list(monomials(d))
    if triangle:
        for v in range(n):
            for u in range(4 * (n - v)):
                # x=v, y=-1-v+u, z=1 and the chart with x,y swapped
                for switch in (False, True):
                    row = []
                    for i, j, k in mons:
                        if switch:
                            i, j = j, i
                        row.append(
                            (-1) ** (v - i) * comb(j, v - i) * power(-1, j - v + i, u)
                            if i <= v <= i + j
                            else 0
                        )
                    yield row
                # x=-a+u, y=1, z=v
                yield [power(-a, i, u) if k == v else 0 for i, j, k in mons]
    else:
        for v in range(n):
            for u in range(8 * (n - v)):
                # x=v+(-1+u)^2, y=-1+u, z=1
                yield [
                    comb(i, v) * power(-1, 2 * (i - v) + j, u) if i >= v else 0
                    for i, j, k in mons
                ]
            for u in range(4 * (n - v)):
                # x=-a+u, y=v, z=1
                yield [power(-a, i, u) if j == v else 0 for i, j, k in mons]


def dimensions(through):
    primes = (0, 2, 3, 5, 7, 11, 13, 17, 19)
    for p in primes:
        points = (1, -1, 2) if not p else sorted({1, 2 % p, 3 % p, 4 % p, p - 1} - {0})
        pieces = {(a, case): {} for a in points for case in (True, False)}
        cases = 0
        jumps = 0
        for n in range(1, through + 1):
            for a in points:
                jump = pow(a, 4 * n, p) == 1 if p else a ** (4 * n) == 1
                for triangle in (True, False):
                    rows = list(jets(4 * n, n, a, triangle))
                    assert len(rows) == 6 * n * (n + 1)
                    mons = list(monomials(4 * n))
                    parts = pieces[a, triangle]
                    parts[n] = list(kernel(mons, rows, p))
                    dim = len(parts[n])
                    assert dim == 2 * n * n + 1 + jump, (p, a, n, triangle, dim)
                    lost = rank(products(n, parts, mons), p)
                    first = not any(len(parts[m]) == 2 * m * m + 2 for m in range(1, n))
                    assert dim - lost == (3 + int(jump) if first else 0), (
                        p,
                        a,
                        n,
                        triangle,
                        dim,
                        lost,
                    )
                    jumps += int(jump)
                    cases += 1
        print(f"char={p:2}  jet matrices={cases:2}  jumps={jumps:2}")


def pencil(p):
    """Verify that the cubic pencil has the stated base scheme."""
    # Affine C(x,y)=0 and P=(x0,y0). Q=-8P equals 2P (p=2),
    # -P (p=3) and the point at infinity otherwise.
    if p == 2:
        f = lambda x, y: y * y + y - x**3 - x
        Px, Py = 0, 0
        Q = (1, 0, 1)
    elif p == 3:
        f = lambda x, y: y * y - x**3 + x - 1
        Px, Py = 0, 1
        Q = (0, -1, 1)
    else:
        f = lambda x, y: y * y - x**3 + x * x - x
        Px, Py = 1, 1
        Q = (0, 1, 0)
    assert f(Px, Py) % p == 0
    if p in (2, 3):
        assert (
            1 + sum(f(x, y) % p == 0 for x in range(p) for y in range(p)) == 2 * p + 1
        )
        if p == 2:
            # tangent y=x, third point (1,1); its inverse is (1,0)
            assert f(1, 1) % p == f(1, 0) % p == 0
    else:
        assert all((f(x, x) + x * (x - 1) ** 2) % p == 0 for x in range(p))
    # Local series y=y(x) modulo (x-Px)^8 by coefficient lifting.
    M = 8

    def multiply(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) % p for k in range(M)]

    unit = [1] + [0] * (M - 1)
    X = [Px, 1] + [0] * (M - 2)
    X2 = multiply(X, X)
    X3 = multiply(X2, X)
    Y = [Py] + [0] * (M - 1)
    for k in range(1, M):
        options = []
        for b in range(p):
            Y[k] = b
            c = multiply(Y, Y)[k] - X3[k]
            if p == 2:
                c += Y[k] - X[k]
            elif p == 3:
                c += X[k] - unit[k]
            else:
                c += X2[k] - X[k]
            if c % p == 0:
                options.append(b)
        assert len(options) == 1
        Y[k] = options[0]
    xp = [unit]
    yp = [unit]
    for _ in range(3):
        xp.append(multiply(xp[-1], X))
        yp.append(multiply(yp[-1], Y))
    ms = list(monomials(3))
    rows = list(zip(*(multiply(xp[i], yp[j]) for i, j, k in ms)))
    assert rank(rows, p) == 8
    rows.append([Q[0] ** i * Q[1] ** j * Q[2] ** k for i, j, k in ms])
    assert rank(rows, p) == 8
    # No further point of the pencil is imposed at a general transverse jet.
    rows.append([j * Px**i * Py ** (j - 1) if j else 0 for i, j, k in ms])
    assert rank(rows, p) == 9


def lattice(through):
    # Use dH-mE-rB and E=sum E_j, E^2=-8.
    def pairing(u, v):
        return u[0] * v[0] - 8 * u[1] * v[1] - u[2] * v[2]

    def sigma(a):
        d, m, r = a
        return 17 * d - 48 * m, 6 * d - 17 * m, r

    fib = (3, 1, 1)
    assert sigma(fib) == fib
    for u in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        assert sigma(sigma(u)) == u
        for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            assert pairing(u, v) == pairing(sigma(u), sigma(v))
    prev = 0
    for n in range(1, through + 1):
        a = 36 * n * n + 8 * n
        s = (3 * a, a + n, a - 1 - 8 * n)
        assert pairing(s, s) == -1 and pairing(s, fib) == 1
        d, h = 3 * a, 1 + 9 * n
        m = 8 * (4 * d + h - a + 1 + 8 * n)
        assert m % 8 == 0
        assert (d, 4 * d + 2 * h - m // 8, 4 * d + h - m // 8) == s
        assert d > prev
        prev = d


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--through", type=int, default=3, help="compute all jet matrices through this n"
    )
    opt = parser.parse_args()
    if not __debug__ or opt.through < 1:
        parser.error("enable assertions and take --through >= 1")
    dimensions(opt.through)
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        pencil(p)
    lattice(1000)
    print("OK: cubic pencils over 11 prime fields, lattice checks through n=1000")


if __name__ == "__main__":
    main()
