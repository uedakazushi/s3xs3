"""Picard-graded section rings and forgetting the fibre class.

Python 3.8+ with assertions enabled. Uses the certificates in scripts/data.
A key is (d, reduced form, second column mod d up to sign, a, b), a >= b.
All input columns use the reduced basis 1,tau_f. For --split the columns
are u=xi+zeta, r=-xi, with xi,zeta the two extremal atoms in positive order.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd

import folded_cycles as fc
import mixed_counts as mc
import mixed_fibres as mf
import semigroups as sg
import star_doubles as sd
import star_primitives as st
from additive_diagrams import e8
from additive_kernels import e8_counts, records
from exceptional_fibres import matrices, tables
from semistable_symbols import add, det, scale

SQUARE = (1, 0, 1)
ZERO = (0, 0)


def red(v, d):
    return tuple(x % d for x in v)


@lru_cache(None)
def first_columns(d, t, q=12):
    # Only impose congruences at primes visible modulo q.
    return tuple(
        u
        for u in product(range(q), repeat=2)
        if gcd(gcd(*u), q) == 1 and gcd(det(u, t), gcd(d, q)) == 1
    )


def image(u, l, m):
    return add(scale(u[0], l), u[1], m)


def second(d, z, i, X, Y, l, m):
    (v,) = [
        v
        for v in mf.second_columns(d)
        if st.onset(z, mf.plus(*image(v, l, m), X, Y), i)
    ]
    return v


def primitive_d():
    """I_N^*, reduced total gcd. Check independence of the lift of column 2."""
    T = defaultdict(Counter)
    for ((_, _, (d, *_), h), _, _, forms, (z, i, f0, X, Y)), local in st.valid():
        for f in forms:
            for l, m in sg.symmetries(f0, f):
                v = second(d, z, i, X, Y, l, m)
                for u in first_columns(d, v, 4):
                    a = red(image(u, l, m), 4)
                    options = {
                        local.get((a, red(image(w, l, m), 4)), ZERO)
                        for w in product(range(4), repeat=2)
                        if det(u, w) % 2 and (d % 2 or red(w, 2) == red(v, 2))
                    }
                    (counts,) = options
                    for r, n in enumerate(counts, 1):
                        if n:
                            T[d, f, v, r, 1][u] += F(n, 2 * h)
    return T


def doubles():
    """The two normal-crossing (2,2) cases at I_N^*."""
    T = defaultdict(Counter)
    total = Counter()
    for tri, module in enumerate((sd, fc)):
        for data, h, status, forms, extra in module.records(with_cycles=True):
            if status != "ok":
                continue
            total[tri] += 1
            d = 1 + 2 * data[0]
            z, B, C = extra
            (i,) = [j for j, (n, *_) in enumerate(z) if n == "I*"]
            g, x, y = mf.reduced(z, B, C)
            f0 = tuple(int(t * forms[0][0] / g[0]) for t in g)
            assert all(f0[j] * g[0] == g[j] * forms[0][0] for j in range(3))
            X, Y = mf.plus(*x, B, C), mf.plus(*y, B, C)
            for f in set(forms):
                for l, m in sg.symmetries(f0, f):
                    v = second(d, z, i, X, Y, l, m)
                    for u in first_columns(d, v, 2):
                        if tri:
                            r = mf.plus(*image(u, l, m), X, Y)[i]
                            if det(r, fc.basis(z[i][2])) % 2 == 0:
                                continue
                        T[d, f, v, 2, 2][u] += F(1, 2 * h)
    assert total == {0: 94, 1: 92}
    return T


def exceptional(n):
    T = defaultdict(Counter)
    for split in (False, True):
        for d, f, _, g, a, b, good in tables(n, split):
            for v in mf.second_columns(d):
                for u in first_columns(d, v, 9 - n):
                    if good(u, v):
                        T[d, f, v, g * max(a, b), g * min(a, b)][u] += F(1, 2)
    return T


def last_exceptional():
    T = defaultdict(Counter)
    for (d, f, v), e in e8_counts(list(records(8, True))).items():
        for g, _, _, a, b, *_ in e8():
            if gcd(d, g) == 1:
                T[d, f, v, max(a, b), min(a, b)][ZERO] += e
    # No. 323, quotient lattice Z + i sqrt(3) Z and v in the index-six L.
    for g, _, _, a, b, *_ in e8():
        if g == 1:
            T[6, (1, 0, 3), (3, 1), max(a, b), min(a, b)][ZERO] += 1
    return T


def additive():
    W = defaultdict(Counter)
    for tab, mod in (
        (primitive_d(), 4),
        (doubles(), 2),
        (exceptional(6), 3),
        (exceptional(7), 2),
        (last_exceptional(), 1),
    ):
        for k, counts in tab.items():
            d, _f, v, _a, _b = k
            for u in first_columns(d, v):
                w = counts[red(u, mod)]
                assert w.denominator == 1
                if w:
                    W[k][u] += int(w)
    return W


def semistable_lower(tab, A, B):
    """All unknown angles counted as vanishing, with the exact finite cases."""
    total = F(0)
    for wt, n, h, e, x, y, tests, w, z, _ in tab:
        a, b = image((A, B), x, y)
        if sg.allowed(h, tests, a, b):
            subtract = e != 2 and (z != 8 or sg.dot((a, b), w) % 8 == 0)
            total += wt * (n - subtract)
    assert total.denominator == 1
    return int(total)


class Counts:
    def __init__(self):
        self.W = additive()
        self.boxes = sg.load()
        rows = list(sg.records())
        self.semi = sg.tables(
            rows, sg.read_cert(rows, self.boxes, 2 * sg.HEIGHT, sg.ORDER)
        )
        items = list(mf.marked())
        self.mixed = mf.tables(items)
        self.mtop = mf.maximums(self.mixed)
        self.mboxes = sg.load(mf.DATA)
        self.mcert = mc.read_cert(items, self.mboxes)
        self.keys = set(self.W)
        self.keys.update((d, f, v, 1, 1) for d, f, v in self.mixed)
        self.keys.update((1, f, ZERO, 1, 1) for f in self.semi)
        self.pairs = defaultdict(list)
        for d, f, v, a, b in sorted(self.keys):
            if d == 1:
                g = gcd(a, b)
                m, n = a // g, b // g
                self.pairs[f].append((m, n, a, b))
                if a != b:
                    self.pairs[f].append((n, m, b, a))

    def fixed(self, k, u):
        return self.W.get(k, {}).get(red(u, 12), 0)

    def modulus(self, k):
        d, f, _v, a, _b = k
        tab = self.semi.get(f, []) if d == a == 1 else []
        return sg.lcm(12, sg.modulus(tab))

    def envelope(self, k, u):
        d, f, _v, a, _b = k
        n = self.fixed(k, u)
        if a != 1:
            return n
        if d == 1:
            return n + sg.envelope(self.semi.get(f, []), *u)
        top = self.mtop.get(k[:3], 0)
        assert top.denominator == 1
        return n + int(top)

    def exceptions(self, k):
        d, f, _v, a, _b = k
        if a != 1:
            return []
        if d == 1:
            return sg.exceptional(self.semi.get(f, []))
        return mc.exceptional(k[:3], self.mixed.get(k[:3], []), self.mcert)

    def value(self, k, u):
        """Certified inclusive bounds, exact within the height range."""
        d, f, _v, a, _b = k
        n = self.fixed(k, u)
        if a != 1:
            return n, n
        if d == 1:
            lo, hi = sg.multiplicity(
                self.semi.get(f, []), *u, self.boxes, 2 * sg.HEIGHT
            )
        else:
            lo, hi = mc.multiplicity(
                self.mixed.get(k[:3], []), self.mcert, self.mboxes, *u
            )
        return lo + n, hi + n

    def split_additive(self, f, u, r):
        weights = Counter()
        for m, n, a, b in self.pairs[f]:
            k = 1, f, ZERO, max(a, b), min(a, b)
            z = add(scale(n, u), n - m, r)
            w = self.fixed(k, z)
            if w:
                weights[a, b] = w
        return weights

    def split(self, f, u, r):
        weights = self.split_additive(f, u, r)
        answer = {k: (x, x) for k, x in weights.items()}
        lo, hi = self.value((1, f, ZERO, 1, 1), u)
        if hi:
            answer[1, 1] = lo, hi
        return answer


def single(C, detail):
    total = Counter()
    for d, size, forms, top, nexttop, constant, zeros, ex in [
        (1, 1158, 451, 64, 25, 837, 175, 155),
        (2, 192, 98, 14, 4, 150, 38, 8),
        (3, 271, 95, 24, 5, 203, 55, 19),
        (6, 32, 12, 8, 3, 26, 6, 0),
    ]:
        keys = sorted(k for k in C.keys if k[0] == d)
        assert len(keys) == size and len({k[1] for k in keys}) == forms
        counts = {}
        exceptions = {}
        for k in keys:
            q = C.modulus(k)
            total[q] += 1
            g = Counter(C.envelope(k, u) for u in first_columns(d, k[2], q))
            assert max(g) > 0
            counts[k] = g
            sub = {}
            for u in C.exceptions(k):
                x, y = C.value(k, u)
                assert x == y
                z = C.envelope(k, u)
                if x < z:
                    sub[u] = z, x
            if sub:
                exceptions[k] = sub
            if detail:
                print(k, q, sorted(g.items()), sub)
        assert sum(len(g) == 1 for g in counts.values()) == constant
        assert sum(0 in g for g in counts.values()) == zeros
        assert sum(map(len, exceptions.values())) == ex
        assert max(map(max, counts.values())) == top
        assert max(max(g) for k, g in counts.items() if k[3] > 1) == nexttop
        values = {v for g in counts.values() for v in g}
        extra = {v for g in exceptions.values() for _, v in g.values()} - values
        print(
            "d, entries, forms, maxima, constant, allowing zero, exceptions:",
            d,
            size,
            forms,
            (top, nexttop),
            constant,
            zeros,
            ex,
        )
        print("Top entries:", [k for k in keys if max(counts[k]) == top])
        print(
            "Values up to height bound:",
            sorted(values | extra),
            "extra:",
            sorted(extra),
        )
        if d == 1:
            sq = (1, SQUARE, ZERO, 1, 1)
            assert max(max(g) for k, g in counts.items() if k != sq) == 54
            for u in first_columns(1, ZERO, C.modulus(sq)):
                assert C.envelope(sq, u) == (54 if u[0] * u[1] % 2 else 64)
            assert exceptions[sq] == {(0, 1): (64, 62), (1, 0): (64, 62)}
            assert extra == {38, 41, 62}
            assert set(range(65)) - (values | extra) == {
                32,
                46,
                47,
                51,
                52,
                53,
                *range(55, 62),
                63,
            }
    assert total == {12: 1648, 60: 4, 168: 1}
    assert len({k[1] for k in C.keys}) == 503
    print("Moduli:", total)


def forgetting(C, detail):
    """d=1. Vary the possible fibre class on an ordered pair of extremal rays."""
    by_first = defaultdict(list)
    for u, r in matrices(12):
        by_first[u].append(r)
    assert len(by_first) == 96 and all(len(t) == 12 for t in by_first.values())
    totals = {}
    exceptions = {}
    ring_counts = {}
    possible = set()
    for f in sorted(C.pairs):
        tab = C.semi.get(f, [])
        q = sg.lcm(sg.modulus(tab), 12)
        base = {}
        for u, L in by_first.items():
            stat = Counter()
            for r in L:
                w = C.split_additive(f, u, r)
                j = w.pop((1, 1), 0)
                stat[sum(w.values()), len(w), j] += 1
            base[u] = stat
        G, H, E = Counter(), Counter(), Counter()
        floor = 10**6
        for u in first_columns(1, ZERO, q):
            s = sg.envelope(tab, *u)
            lo = semistable_lower(tab, *u)
            assert 0 <= lo <= s
            for (w, l, j), t in base[red(u, 12)].items():
                G[s + w + j] += t
                H[l + (s + j > 0)] += t
                if f == (1, 0, 5):
                    assert j + lo > 0 and l == 32
                floor = min(floor, lo + w + j)
                possible.update((l + (s + j > 0), l + (lo + j > 0)))
        for u in sg.exceptional(tab):
            s = sg.envelope(tab, *u)
            z, Z = sg.multiplicity(tab, *u, C.boxes, 2 * sg.HEIGHT)
            assert z == Z
            if z == s:
                continue
            for (w, l, j), t in base[red(u, 12)].items():
                E[z + w + j] += t
        totals[f], ring_counts[f], exceptions[f] = G, H, E
        if detail or max(G) > 100:
            print(
                "Form, universal lower bound, maxima by residue, ring counts, exceptions:",
                f,
                floor,
                sorted(G.items()),
                sorted(H.items()),
                sorted(E.items()),
            )
        if f == SQUARE:
            assert floor == 234 and G[293] * 6 == sum(G.values())
        elif max(G) > 80:
            assert (
                floor
                == {(1, 1, 1): 146, (1, 0, 2): 121, (1, 0, 5): 116, (1, 0, 12): 112}[f]
            )
    assert len(totals) == 451 and sum(len(g) == 1 for g in totals.values()) == 344
    assert sum(0 in g for g in totals.values()) == 18
    top = sorted(((max(g), f) for f, g in totals.items()), reverse=True)
    assert top[:6] == [
        (293, SQUARE),
        (185, (1, 1, 1)),
        (165, (1, 0, 2)),
        (133, (1, 0, 12)),
        (131, (1, 0, 5)),
        (80, (1, 0, 3)),
    ]
    print("Largest maxima:", top[:6])
    vals = {x for g in totals.values() for x in g}
    extra = {x for g in exceptions.values() for x in g} - vals
    assert len(vals) == 108 and extra == {26, 130, 132, 138, 141, 184, 288, 289}
    print(
        "Totals including 0 up to height bound:",
        sorted(vals | extra),
        "extra:",
        sorted(extra),
    )
    spectrum = {x for g in ring_counts.values() for x in g}
    assert spectrum == possible == {*range(16), 27, 28, 29, 30, 32, 33}
    assert {f for f, g in ring_counts.items() if 33 in g} == {(1, 0, 5), (1, 0, 12)}
    print("Ring counts including 0, all heights:", sorted(possible))
    example = C.split(SQUARE, (1, 2), (0, 1))
    assert all(a == b for a, b in example.values())
    partition = Counter(a for a, b in example.values())
    assert partition == {64: 1, 25: 2, 23: 1, 12: 2, 9: 2, 8: 6, 5: 2, 4: 14}
    assert len(example) == 30 and sum(a for a, b in example.values()) == 293
    print("Decomposition of 293:", sorted(partition.items(), reverse=True))


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--table", action="store_true", help="print distributions for all entries"
    )
    modes.add_argument(
        "--count",
        type=int,
        nargs=10,
        metavar=("d", "a", "b", "r", "s", "t", "A", "B", "C", "D"),
        help="d, multiplicities, reduced form, columns of a positive basis",
    )
    modes.add_argument(
        "--split",
        type=int,
        nargs=7,
        metavar=("r", "s", "t", "A", "B", "C", "D"),
        help="d=1, reduced form, columns of xi+zeta and -xi",
    )
    args = parser.parse_args()
    if args.count or args.split:
        data = args.count or args.split
        r, s, t, A, B, C, D = data[-7:]
        u, v = (A, B), (C, D)
        f = r, s, t
        if det(u, v) != 1:
            parser.error("AD-BC must be one")
        if not (-r < s <= r <= t and (r < t or s >= 0) and gcd(gcd(r, s), t) == 1):
            parser.error("use a primitive reduced form")
        if args.count:
            d, a, b = data[:3]
            if d not in (1, 2, 3, 6) or not a >= b > 0:
                parser.error("require d=1,2,3,6 and a>=b>0")
            k = d, f, mc.representative(d, v), a, b
            counts = Counts()
            print("Key:", k, "congruence maximum:", counts.envelope(k, u))
            print("Certified bounds:", counts.value(k, u))
        else:
            split = Counts().split(f, u, v)
            for pair, bounds in sorted(split.items()):
                print("Multiplicities:", pair, "certified bounds:", bounds)
            print(
                "Ring count bounds:", sum(a > 0 for a, b in split.values()), len(split)
            )
            print(
                "Bimeromorphic count bounds:",
                tuple(sum(x[i] for x in split.values()) for i in (0, 1)),
            )
    else:
        counts = Counts()
        single(counts, args.table)
        forgetting(counts, args.table)
