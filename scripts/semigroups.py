"""Fibre sizes of the map to normalized effective semigroups.

Python 3.8+ (standard library). Run with assertions enabled. The interval
certificate is recomputed by modular_angles.py, which additionally uses Arb.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd
from pathlib import Path

from cusp_graphs import cusps, maps, rooted, rot
from semistable_symbols import (
    add,
    det,
    gquot,
    parabolic,
    peripherals,
    quotients,
    relation,
    scale,
)
from semistable_torsion import characters

DATA = Path(__file__).parent / "data" / "semistable_angles.tsv"
D = 2**192


def redbasis(gram, x, y):
    a, b, c = gram
    b *= 2
    while True:
        q = (a - b) // (2 * a)
        c += q * (b + a * q)
        b += 2 * a * q
        y = add(y, q, x)
        if c >= a:
            return (a, b, c), x, y
        a, b, c = c, -b, a
        x, y = y, scale(-1, x)


def symmetries(f0, f):
    """All isometries, modulo simultaneous sign. f0 and f are reduced."""
    a, b, c = f0
    assert a == f[0] <= f[2] == c and abs(b) == abs(f[1]) <= a
    # q >= (a*x^2+c*y^2)/2. For the second vector, complete the square.
    # (4ac-b^2)*y^2 <= 4ac and |2a*x+b*y|<=2a when |y|=1.
    # When y=0 the determinant forces |x|=1.
    for l, m in ((1, -1), (1, 0), (1, 1), (0, 1)):
        if a * l * l + b * l * m + c * m * m != a:
            continue
        for r, t in product((-1, 0, 1), repeat=2):
            if (
                abs(l * t - m * r) == 1
                and a * r * r + b * r * t + c * t * t == c
                and 2 * a * l * r + b * (l * t + m * r) + 2 * c * m * t == f[1]
            ):
                yield (l, m), (r, t)


def real(s, num):
    T = tuple(map(rot, s))
    c = cusps(s)[num]
    for k in c:
        match = {c[0]: k}
        edges = [c[0]]
        for d in edges:
            j = match[d]
            for a, b in ((s[d], s[j]), (T[d], T.index(j))):
                if a not in match:
                    match[a] = b
                    edges.append(a)
                if match[a] != b:
                    break
            else:
                continue
            break
        else:
            assert len(match) == len(set(match.values())) == 24
            return True
    return False


def records():
    for no, s in enumerate(maps()):
        group = sum(rooted(s, d) == s for d in range(24))
        seq = peripherals(s)
        cols = relation(seq)
        for ns, h, gram, m, forms, d, num in quotients(s):
            (j,) = [i for i, t in enumerate(seq) if t[2] == num]
            M = parabolic(cols, [int(i != j) for i in range(6)])
            G, piv = gquot(seq, cols, M)
            g, x, y = redbasis(G, *piv)
            a, b, c = (v * forms[0][0] / g[0] for v in g)
            assert all(t.denominator == 1 for t in (a, b, c))
            f0 = tuple(map(int, (a, b, c)))
            (ch,) = characters(seq, j, h)
            tests = tuple(
                (ci * p % h, ci * q % h)
                for ci, p, q in zip(ch, x, y)
                if (ci * p) % h or (ci * q) % h
            )
            yield (no, num), (m, h, d, group), f0, set(forms), tests, real(s, num)


def allowed(h, tests, A, B):
    return reduce(gcd, (p * A + q * B for p, q in tests), h) == 1


def load(path=DATA):
    data = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        i, j, x, X, y, Y = map(int, line.split())
        assert i >= 0 and j >= 0 and (i, j) not in data
        assert 0 < X - x < D // 10**15 and 0 < Y - y < D // 10**15
        data[i, j] = (x, X, y, Y)
    return data


def nearest(x):
    """Nearest integer to x/D."""
    return (x + (D // 2)) // D


def bounds(box, a, b):
    x, X, y, Y = box
    return min(a * x, a * X) + min(b * y, b * Y), max(a * x, a * X) + max(b * y, b * Y)


def intersects(box, a, b, m=1):
    lo, hi = bounds(box, m * a, m * b)
    return (lo - 1) // D < hi // D


def direction(a, b):
    h = gcd(a, b)
    assert h
    if a < 0 or (a == 0 and b < 0):
        h = -h
    return a // h, b // h


def axes(f):
    """Primitive eigenvectors of all orientation-reversing isometries."""
    out = set()
    for (l, m), (r, t) in symmetries(f, f):
        if l * t - m * r == -1:
            assert l + t == 0
            for sign in (1, -1):
                a, b = (l + sign, m)
                out.add(direction(a, b) if (a or b) else direction(r, t + sign))
    assert all(max(abs(x), abs(y)) <= 2 for x, y in out)
    return out


def large_order(box, q):
    def check(x, X):
        mid = F(x + X, 2 * D)
        return abs(mid - mid.limit_denominator(q)) > F(X - x, 2 * D)

    return check(*box[:2]) or check(*box[2:])


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3))


def reduce_basis(M):
    """Find three short basis vectors. Only elementary unimodular operations."""

    def subtract(x, y, z):
        q = (2 * dot(x, z) + dot(z, z)) // (2 * dot(y, z))
        return add(x, -q, y)

    while True:
        a, b, c = M
        x = dot(a, a)
        b = subtract(b, a, a)
        if dot(b, b) < x:
            M = [b, a, c]
            continue
        w = cross(a, b)
        t = cross(w, a)
        # t = |a|^2 * b_perp. Subtract the nearest multiple of b.
        q = (2 * dot(c, t) + dot(b, t)) // (2 * dot(b, t))
        c = subtract(add(c, -q, b), a, a)
        u = cross(a, c)
        if dot(u, u) < dot(w, w):
            M = [a, c, b]
            continue
        return a, b, c


def height_bound(box, line):
    """A sup-norm bound for primitive pairs off the possible known line."""
    from math import isqrt

    x, X, y, Y = box
    R = max(X - x, Y - y)
    a, b, c = reduce_basis([(R, 0, x + X), (0, R, y + Y), (0, 0, 2 * D)])
    u = cross(a, b)
    v = dot(u, c)
    assert abs(v) == 2 * D * R * R
    # No multiple of a nonprimitive projection can be a primitive pair.
    # The known eigenline is already accounted for separately.
    z = [(v * v - 1) // dot(u, u), (dot(u, u) - 1) // dot(a, a)]
    if gcd(a[0], a[1]) == R and (line is None or det(a, line) != 0):
        z.append(dot(a, a) - 1)
    return isqrt(min(z) // (6 * R * R))


def exact_line(box, f):
    possible = [v for v in axes(f) if intersects(box, *v, 2)]
    assert len(possible) == 1
    (w,) = possible
    return w


def residue(box, n):
    x, X, y, Y = box
    u, v = nearest(n * x), nearest(n * y)
    assert n * x <= D * u <= n * X and n * y <= D * v <= n * Y
    return u % n, v % n


def read_cert(items, data, height, order):
    result = {}
    for key, (m, h, d, group), f0, forms, tests, isreal in items:
        box = data[key]
        if d == 2:
            assert m % 2 == 0
            v = residue(box, 2)
            assert v != (0, 0)
            result[key] = (v, 2)
        elif h == 7:
            assert m == 7 and key[0] == 137
            v = residue(box, 8)
            assert gcd(gcd(*v), 8) == 1
            result[key] = (v, 8)
        else:
            assert large_order(box, order), key
            w = exact_line(box, f0) if isreal else None
            assert height_bound(box, w) >= height, key
            result[key] = (w and (w, int(intersects(box, *w))), 0)
    assert len(result) == len(items) == len(data)
    return result


def lcm(x, y):
    return x * y // gcd(x, y)


def tables(items, cert):
    tabs = defaultdict(list)
    for key, (n, h, d, group), f0, forms, tests, isreal in items:
        for f in sorted(forms):
            (w, z) = cert[key]
            for x, y in symmetries(f0, f):
                tabs[f].append((F(1, 2 * group), n, h, d, x, y, tests, w, z, key))
    return tabs


def modulus(tab):
    return reduce(lcm, (lcm(z or 1, h) for _, _, h, _, _, _, _, _, z, _ in tab), 1)


def envelope(tab, A, B):
    t = F(0)
    for wt, n, h, d, x, y, tests, w, z, key in tab:
        a, b = add(scale(A, x), B, y)
        if allowed(h, tests, a, b):
            v = n - (z == 8 and dot((a, b), w) % 8 == 0)
            t += wt * v
    assert t.denominator == 1
    return int(t)


def multiplicity(tab, A, B, data, limit):
    """Lower and upper bounds, equal whenever the direction is settled."""
    assert gcd(A, B) == 1
    lo = hi = F(0)
    for wt, n, h, d, x, y, tests, w, z, key in tab:
        a, b = add(scale(A, x), B, y)
        if not allowed(h, tests, a, b):
            continue
        lo += wt * n
        hi += wt * n
        if d == 2:
            continue
        if z == 8:
            vanish = dot((a, b), w) % 8 == 0
        elif w and direction(a, b) == w[0]:
            vanish = bool(w[1])
        elif max(abs(a), abs(b)) <= limit or not intersects(data[key], a, b):
            vanish = False
        else:
            lo -= wt
            continue
        if vanish:
            lo -= wt
            hi -= wt
    assert 0 <= lo <= hi
    return -((-lo) // 1), hi // 1


def distribution(tab):
    q = modulus(tab)
    assert q <= 56
    return Counter(
        envelope(tab, a, b)
        for a, b in product(range(q), repeat=2)
        if gcd(gcd(a, b), q) == 1
    )


def exceptional(tab):
    """All primitive directions, up to sign, on the certified zero lines."""
    ds = set()
    for wt, n, h, d, (l, m), (r, t), tests, w, z, key in tab:
        if z == 0 and w and w[1]:
            a, b = w[0]
            ds.add(direction(t * a - r * b, -m * a + l * b))
    return sorted(ds)


def check_i19(data):
    # Independent Picard-Fuchs enclosures (theorem 1.1 of cusp-periods).
    from cusp_periods import DIGITS

    den = 10**60
    v, u, a, b, c, d = [2 * int(t) + 1 for t in DIGITS]
    for j, (p, q) in enumerate(
        [
            (-2 * d, c - d),
            (2 * b, a + b),
            (2 * u, u),
            (2 * b, b - a),
            (-2 * d, -c - d),
            (-2 * v, -v),
        ]
    ):
        x, X, y, Y = data[62, j]
        for low, high, target in ((x, X, p), (y, Y, q)):
            # Common denominator 2*den*D, half-width <= 2/(2*den).
            period = 2 * den * D
            assert (2 * den * low - D * (target + 2) - 1) // period < (
                2 * den * high - D * (target - 2)
            ) // period


def small_values(tab, data, limit, ge):
    missing = set(ge)
    for b, a in product(range(-6, 7), range(7)):
        if gcd(a, b) == 1:
            x, y = multiplicity(tab, a, b, data, limit)
            assert x == y
            missing.discard(x)
            if not missing:
                return
    assert not missing, missing


def summary(tabs, data, limit, detail):
    slopes = {}
    ge = {}
    maxes = {}
    for f, tab in sorted(tabs.items()):
        ge[f] = distribution(tab)
        small_values(tab, data, limit, ge[f])
        maxes[f] = max(ge[f])
        slopes[f] = {}
        for a, b in exceptional(tab):
            m, n = multiplicity(tab, a, b, data, limit)
            assert m == n
            e = envelope(tab, a, b)
            if m < e:
                slopes[f][a, b] = (e, m)
        if detail:
            print(f, modulus(tab), sorted(ge[f].items()), sorted(slopes[f].items()))
    print(
        "Forms, congruence-independent maxima, allowing 0:",
        len(tabs),
        sum(len(t) == 1 for t in ge.values()),
        sum(0 in t for t in ge.values()),
    )
    print(
        "Cases with exceptional directions, number of directions:",
        sum(bool(t) for t in slopes.values()),
        sum(map(len, slopes.values())),
    )
    print("Exceptional slopes:", sorted({v for t in slopes.values() for v in t}))
    vmax = max(maxes.values())
    print("Maximum:", vmax, [f for f in tabs if maxes[f] == vmax])
    print("Square lattice, mod", modulus(tabs[1, 0, 1]), ge[1, 0, 1], slopes[1, 0, 1])
    vals = {k for t in ge.values() for k in t}
    extra = {k for t in slopes.values() for e, k in t.values()} - vals
    print("Extra values:", sorted(extra))
    print("Missing up to height bound:", sorted(set(range(vmax + 1)) - vals - extra))
    assert len(tabs) == 386
    assert (
        sum(bool(t) for t in slopes.values()) == 144
        and sum(map(len, slopes.values())) == 155
    )
    assert {v for t in slopes.values() for v in t} == {
        (0, 1),
        (1, -2),
        (1, -1),
        (1, 0),
        (1, 1),
        (2, -1),
    }
    assert extra == {31, 49}
    assert set(range(vmax + 1)) - vals - extra == {33, 37, 39, 43, 45, 46, 48, 51}
    assert slopes[1, 0, 1] == {(0, 1): (44, 42), (1, 0): (44, 42)}
    assert multiplicity(tabs[3, 3, 7], 0, 1, data, limit) == (50, 50)
    assert (
        sum(len(t) == 1 for t in ge.values()) == 351
        and sum(0 in t for t in ge.values()) == 11
    )
    assert vmax == 52 and [f for f in tabs if maxes[f] == vmax] == [(1, 0, 1)]
    assert ge[1, 0, 1] == {44: 48, 52: 24}
    for a, b in product(range(10), repeat=2):
        if gcd(gcd(a, b), 10) == 1:
            assert envelope(tabs[1, 0, 1], a, b) == (52 if a * b % 2 else 44)
    assert multiplicity(tabs[1, 0, 1], 1, 1, data, limit) == (52, 52)
    assert max(maxes[f] for f in tabs if f != (1, 0, 1)) == 50


HEIGHT = 10**16
ORDER = 10**26


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--table",
        action="store_true",
        help="all forms, envelopes and exceptional directions",
    )
    parser.add_argument(
        "--count",
        type=int,
        metavar=("a", "b", "c", "A", "B"),
        nargs=5,
        help="one primitive reduced form and primitive first column",
    )
    args = parser.parse_args()
    items = list(records())
    data = load()
    check_i19(data)
    cert = read_cert(items, data, 2 * HEIGHT, ORDER)
    tabs = tables(items, cert)
    if args.count:
        a, b, c, A, B = args.count
        if gcd(A, B) != 1:
            parser.error("A,B must be relatively prime")
        tab = tabs.get((a, b, c), [])
        print("Congruence maximum:", envelope(tab, A, B))
        print("Certified inclusive bounds:", multiplicity(tab, A, B, data, 2 * HEIGHT))
    else:
        cnt = Counter(z or ("real" if w else "other") for w, z in cert.values())
        assert cnt == {2: 3, 8: 3, "real": 341, "other": 504}
        assert sum(w[1] for w, z in cert.values() if not z and w) == 208
        print("Raw marks by certificate:", cnt)
        summary(tabs, data, 2 * HEIGHT, args.table)
