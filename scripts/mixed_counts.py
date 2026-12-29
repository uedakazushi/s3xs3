"""Effective semigroups at a reduced multiplicative cusp with multiple fibres.
Use Python 3.8+, standard library. Recomputing the interval inputs needs Arb.
"""

from collections import Counter
from itertools import product
from math import gcd

import semigroups as sg
from elliptic_dessins import based_loops
from mixed_fibres import DATA, marked, maximums, tables
from semistable_symbols import add, det, scale

HEIGHT = 10**16
ORDER = 10**26


def real(graph, y):
    """Reverse T and preserve S, the distinguished pole and any starred pole."""
    r, s, c, star = graph
    T = tuple(r[x] for x in s)
    n = based_loops(r, s, c)[y][0]
    for t in c[n]:
        match = {c[n][0]: t}
        todo = list(match)
        for i in todo:
            j = match[i]
            for a, b in ((s[i], s[j]), (T[i], T.index(j))):
                if a not in match:
                    match[a] = b
                    todo.append(a)
                if match[a] != b:
                    break
            else:
                continue
            break
        else:
            assert len(match) == len(s) == len(set(match.values()))
            if star is None or match[c[star][0]] == c[star][0]:
                return True
    return False


def read_cert(items, data):
    assert sg.D == 2**192
    assert len(items) == len(data) == 233
    cert = {}
    for key, _, _, graph, f0, *_ in items:
        box = data[key]
        assert sg.large_order(box, ORDER)
        w = sg.exact_line(box, f0) if real(graph, key[1]) else None
        assert sg.height_bound(box, w) >= 2 * HEIGHT
        cert[key] = w, sg.intersects(box, *w) if w else None
    assert set(data) == set(cert)
    return cert


def representative(d, v):
    a, b = v
    return min((a % d, b % d), (-a % d, -b % d), key=lambda w: w[::-1])


def compatible(k, w):
    d, _, v = k
    return gcd(*w) == 1 and gcd(det(w, v), d) == 1


def multiplicity(tab, cert, data, A, B):
    """Certified lower and upper bounds, equal within the height range."""
    assert gcd(A, B) == 1
    lo = hi = 0
    for key, l, m, N in tab:
        a, b = add(scale(A, l), B, m)
        w, vanish = cert[key]
        lo += N
        hi += N
        if sg.direction(a, b) == w:
            lo -= vanish
            hi -= vanish
        elif sg.intersects(data[key], a, b):
            # For larger directions an enclosure can be inconclusive.
            lo -= max(abs(a), abs(b)) > 2 * HEIGHT
    assert 0 <= lo <= hi
    return (lo + 1) // 2, hi // 2


def exceptional(k, tab, cert):
    directions = set()
    for key, (l, m), (r, t), _ in tab:
        w, vanish = cert[key]
        if vanish:
            a, b = w
            z = sg.direction(t * a - r * b, -m * a + l * b)
            if compatible(k, z):
                directions.add(z)
    return sorted(directions)


def report(items, data, cert, T, detail):
    by_type = Counter((d, cert[key][1]) for key, (d, *_), *_ in items)
    assert by_type == {
        (2, True): 20,
        (2, False): 26,
        (2, None): 62,
        (3, True): 27,
        (3, False): 24,
        (3, None): 66,
        (6, False): 4,
        (6, None): 4,
    }
    top = maximums(T)
    assert all(t.denominator == 1 for t in top.values())
    examples = {}
    slopes = {}
    for k, tab in sorted(T.items()):
        e = top[k]
        slopes[k] = {}
        for w in exceptional(k, tab, cert):
            a, b = multiplicity(tab, cert, data, *w)
            assert a == b < e
            slopes[k][w] = a
        for w in product(range(3), range(-2, 3)):
            if compatible(k, w) and sg.direction(*w) not in slopes[k]:
                assert multiplicity(tab, cert, data, *w) == (e, e)
                examples[k] = w
                break
        assert k in examples
        if detail:
            print(k, int(e), slopes[k])
    print("Certificates by d (zero, half, no distinguished direction):", by_type)
    for d, n, S, p, q, mx, rep in (
        (2, 76, 74, 8, 8, 14, ((1, -1), (0, 1))),
        (3, 98, 69, 17, 19, 24, ((0, 1), (-1, -1))),
        (6, 7, 7, 0, 0, 8, ((1, 0), (3, 1))),
    ):
        ks = [k for k in T if k[0] == d]
        assert len(ks) == n and len({k[1] for k in ks}) == S
        assert (
            sum(bool(slopes[k]) for k in ks) == p
            and sum(len(slopes[k]) for k in ks) == q
        )
        assert max(top[k] for k in ks) == mx
        assert det(*rep) == 1
        args = [k for k in ks if top[k] == mx]
        for k in args:
            assert k[2] == representative(d, rep[1])
            assert multiplicity(T[k], cert, data, *rep[0]) == (mx, mx)
        print("d, entries, exceptional entries, exceptional directions:", d, n, p, q)
        print("Maximum and witnesses:", mx, args, rep)
        print(
            "Values:",
            sorted({u for k in ks for u in (int(top[k]), *slopes[k].values())}),
        )
    misses = {(k, w) for k in T for w, z in slopes[k].items() if z == 0}
    assert misses == {
        ((3, (2, 0, 3), (1, 0)), (0, 1)),
        ((3, (2, 0, 5), (1, 0)), (0, 1)),
        ((3, (3, 1, 3), (2, 1)), (1, 1)),
    }


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true", help="show all cases")
    parser.add_argument(
        "--count",
        type=int,
        nargs=8,
        metavar=("d", "a", "b", "c", "A", "B", "C", "D"),
        help="multiplicity for a reduced form, a multiplicity and a basis",
    )
    args = parser.parse_args()
    items = list(marked())
    data = sg.load(DATA)
    cert = read_cert(items, data)
    T = tables(items)
    if args.count:
        d, a, b, c, A, B, C, D = args.count
        if d not in (2, 3, 6) or A * D - B * C != 1:
            parser.error("d must be 2, 3 or 6, with AD-BC=1")
        if not (-a < b <= a <= c and (a < c or b >= 0) and gcd(gcd(a, b), c) == 1):
            parser.error("form must be primitive, positive definite and reduced")
        k = d, (a, b, c), representative(d, (C, D))
        tab = T.get(k, [])
        print("Upper envelope:", maximums({k: tab})[k])
        print("Certified inclusive bounds:", multiplicity(tab, cert, data, A, B))
    else:
        report(items, data, cert, T, args.table)
