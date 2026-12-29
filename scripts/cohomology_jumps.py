"""Separation of the normalized cusp characters (Python 3.8+, no -O).

Coordinates of the character are relative to a reduced binary form. Bounds
are inclusive. Compare modulo integers and a simultaneous sign, before
applying the unbounded matrix of an individual input.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import mixed_counts as mc
import mixed_fibres as mf
import semigroups as sg
import star_primitives as st
from exceptional_fibres import matrices
from semistable_symbols import add, scale


def separation(a, b):
    """Minimum gap between intervals on R/Z, in units 1/D."""
    l = a[0] - b[1]
    r = a[1] - b[0]
    m = l % sg.D
    n = r - l
    return max(0, min(m, sg.D - m - n))


def distance(p, q):
    return min(
        max(separation(a, b if sign == 1 else (-b[1], -b[0])) for a, b in zip(p, q))
        for sign in (-1, 1)
    )


def clusters(points):
    # Connected components of intersecting boxes, including conjugate data.
    todo = set(range(len(points)))
    while todo:
        part = [todo.pop()]
        for i in part:
            for j in list(todo):
                gap = distance(points[i][0], points[j][0])
                if gap:
                    assert gap * 300 > sg.D
                else:
                    todo.remove(j)
                    part.append(j)
        yield [points[j] for j in part]


def add_entry(groups, k, N, box, l, m, weight):
    p = tuple(sg.bounds(box, *v) for v in (l, m))
    groups[k].append((p, N, weight))


def packets():
    raw = defaultdict(list)
    semi = sg.load()
    rows = list(sg.records())
    S = sg.tables(rows, sg.read_cert(rows, semi, 2 * sg.HEIGHT, sg.ORDER))
    for f, t in S.items():
        for w, n, h, e, l, m, tests, v, z, key in t:
            add_entry(raw, (1, f, (0, 0)), n, semi[key], l, m, e * w)
    T = list(mf.marked())
    data = sg.load(mf.DATA)
    mc.read_cert(T, data)
    for k, t in mf.tables(T).items():
        for key, l, m, n in t:
            add_entry(raw, k, n, data[key], l, m, F(1, 2))
    return raw


def separate():
    counts = Counter()
    collisions = {}
    for k, rows in packets().items():
        d = k[0]
        for box in clusters(rows):
            weights = Counter()
            for p, N, w in box:
                weights[N] += w
            assert all(a == 1 for a in weights.values())
            counts[d] += len(weights)
            if len(weights) > 1:
                assert k not in collisions
                collisions[k] = sorted(weights)
    assert counts == {1: 840, 2: 108, 3: 122, 6: 8}
    print("Separated by d, form, second column, width, character:", counts)
    print("Non-separated with width omitted:", collisions)
    assert collisions == {(2, (2, 2, 3), t): [2, 10] for t in [(0, 1), (1, 1)]}


def order_two():
    boxes = sg.load()
    twos = {}
    for key, (N, h, e, _), f, forms, tests, _ in sg.records():
        if e != 2:
            continue
        assert forms == {f}
        for l, m in sg.symmetries(f, f):
            D = sg.residue(boxes[key], 2)
            angles = tuple(sg.dot(x, D) % 2 for x in (l, m))
            assert all(
                sg.allowed(h, tests, *add(scale(a, l), b, m))
                == (a % 5 != 0 if h == 5 else a % 6 in (1, 5))
                for a, b in product(range(h), repeat=2)
            )
            twos.setdefault(f, (N, h, angles))
            assert twos[f] == (N, h, angles)
    assert twos == {
        (4, 0, 5): (10, 5, (1, 1)),
        (1, 0, 20): (10, 5, (0, 1)),
        (2, 0, 3): (12, 6, (1, 1)),
    }
    print("Order two:", twos)
    overlaps = set()
    for ((_, _, (d, *_), _), _, _, forms, (_, _, f0, _, _)), local in st.valid():
        if d != 1:
            continue
        for f in forms & set(twos):
            for l, m in sg.symmetries(f0, f):
                for u, v in matrices(4):
                    x, y = [
                        tuple(a % 4 for a in add(scale(r, l), s, m)) for r, s in (u, v)
                    ]
                    if local.get((x, y), (0, 0))[0]:
                        overlaps.add((f, tuple(a % 2 for a in u)))
    assert overlaps == {((2, 0, 3), t) for t in [(0, 1), (1, 1)]}
    print("Possible primitive D columns mod two:", sorted(overlaps))


def gluing_dimension(p, q, h, order):
    """Direct coefficient equations, with the multiplier imposing t^order."""
    # Two blocks of h coefficients and one vertex for the zero coefficient.
    zero = 2 * h
    label = list(range(zero + 1))

    def identify(i, j):
        a, b = label[i], label[j]
        if a != b:
            for k, x in enumerate(label):
                if x == a:
                    label[k] = b

    for r in (p, q):
        x, y = (0, h) if r >= 0 else (h, 0)
        for i in range(h):
            identify(y + i, x + i - abs(r) if i >= abs(r) else zero)
    for i in range(h - order):
        identify(i, zero)
        identify(h + i, zero)
    return len(set(label)) - 1


def model_checks():
    from math import gcd

    count = 0
    for p, q, h, order in product(range(-6, 7), range(-6, 7), range(1, 7), range(1, 8)):
        if p == q:
            continue
        expected = min(abs(p), abs(q), h, order) if p * q > 0 else 0
        assert gluing_dimension(p, q, h, order) == expected
        count += 1
    print("Tests of the two node equations:", count)
    n = 0
    # alpha=(a+b*tau)/R with exact order R and 0<b/R<=1.
    for R in range(5, 25):
        for a, b, N in product(range(R), range(1, R + 1), (2, 10)):
            if gcd(gcd(a, b), R) != 1:
                continue
            hit = 0
            for x, y in ((a, b), (-a, N * R - b)):
                for m in range(1, (2 * R - b) // y + 1):
                    if (m * x + a) % R == 0 and (m * y + b) % R == 0:
                        hit += 1
            correction = sum(
                1 for j in range(2, 2 * R // b + 1) if j * a % R == j * b % R == 0
            )
            assert hit == correction + (N == 2)
            n += 1
    print("Tests with finite characters of orders 5 through 24:", n)


if __name__ == "__main__":
    model_checks()
    separate()
    order_two()
