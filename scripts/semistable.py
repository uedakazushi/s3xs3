"""Semistable extremal K3: marked cusps, gluing and fixed elliptic quotients.

Python 3.8+, integer arithmetic. Generate lattice data from scratch and compare
to the input in cm_orders.py. No choice of a marking of the K3 lattice needed.
"""

import sys
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from cm_orders import component, divisors, lcm_of, reduced, strata
from elliptic_cm import possible_products, squarefree_part


def partitions(total, count=6, start=1):
    if count == 1:
        if total >= start:
            yield (total,)
        return
    for first in range(start, total // count + 1):
        for rest in partitions(total - first, count - 1, first):
            yield (first,) + rest


def grams(det):
    # Positive even lattices up to unoriented isometry.
    for a in range(2, isqrt(4 * det // 3) + 1, 2):
        for b in range(a // 2 + 1):
            c, r = divmod(det + b * b, a)
            if not r and c >= a and not c % 2:
                yield a, b, c


def scaling(k, u, widths):
    return tuple((k * x) % m for x, m in zip(u, widths))


def gluing_generators(widths):
    """Cyclic H=<g> injective at some cusp. A sign at each cusp is immaterial."""
    den = lcm_of(widths)
    for h in sorted({d for n in widths for d in divisors(n)}):
        if prod(widths) % (h * h):
            continue
        # At most two generators for H^perp/H.
        if any(
            sum(n % p == 0 for n in widths) > 2 + 2 * (h % p == 0) for p in (2, 3, 5, 7)
        ):
            continue
        for g in product(*(range(0, n // 2 + 1, n // gcd(n, h)) for n in widths)):
            if not any(n // gcd(n, x) == h for x, n in zip(g, widths)):
                continue
            H = {scaling(k, g, widths) for k in range(h)}
            assert len(H) == h
            # Minimum positive norm in a given A_{n-1} discriminant class.
            norms = {
                sum(x * (n - x) * (den // n) for n, x in zip(widths, v))
                for v in H
                if any(v)
            }
            if any(b % (2 * den) or b <= 2 * den for b in norms):
                continue
            if any(0 < sum(x != 0 for x in u) < 3 for u in H):
                continue
            yield g, H


def images(widths, g, H, gram):
    """Images of the two dual basis elements in H^perp/H.

    We check the relations and the norms of u, v, u+v. Nondegeneracy on
    the source implies injectivity; the source and target have equal size.
    """
    A, B, C = gram
    det = A * C - B * B
    den = lcm_of(widths)
    co = [den // m for m in widths]
    left, right = [], []
    for u in product(*(range(n) for n in widths)):
        if sum(x * y * d for x, y, d in zip(u, g, co)) % den:
            continue
        q = sum(x * (n - x) * d for x, n, d in zip(u, widths, co)) % (2 * den)
        for value, output in ((C, left), (A, right)):
            if (q * det - value * den) % (2 * den * det):
                continue
            output.append(u)
    for u, v in product(left, right):
        if (sum(x * y * d for x, y, d in zip(u, v, co)) * det - B * den) % (den * det):
            continue
        if all(
            tuple((r * x + s * y) % n for x, y, n in zip(u, v, widths)) in H
            for r, s in ((A, B), (B, C))
        ):
            yield u, v


def quotient(gram, u, v, m):
    """Period lattice given by u i + v j = 0 mod m in dual coordinates."""
    assert gcd(gcd(u, v), m) == 1
    y = gcd(u, m)
    x = m // y
    z = 0 if x == 1 else (-v * pow(u // y, -1, x)) % x
    assert (x * u) % m == (z * u + y * v) % m == 0
    A, B, C = gram
    return (C * x * x, 2 * x * (C * z - B * y), C * z * z - 2 * B * z * y + A * y * y)


def enumerate_data():
    for ns in partitions(24):
        for g, H in gluing_generators(ns):
            h = len(H)
            D = prod(ns) // (h * h)
            choices = [i for i, n in enumerate(ns) if n // gcd(n, g[i]) == h]
            for gram in grams(D):
                if D // gcd(gcd(*gram[:2]), gram[2]) > lcm_of(ns):
                    continue
                for u, v in images(ns, g, H, gram):
                    for i in choices:
                        n = ns[i]
                        a, b, c = quotient(gram, u[i], v[i], n // h)
                        for sign in [1, -1]:
                            yield ns, h, gram, n, reduced(a, sign * b, c), g


def discriminants(forms):
    return {b * b - 4 * a * c for a, b, c in forms}


def report():
    table = set()
    for roots, h, gram in strata():
        if all(r[0] == "A" for r in roots):
            ns = tuple(sorted([component(r) for r in roots] + [1] * (6 - len(roots))))
            table.add((ns, h, gram))
    assert len(table) == 137 and len({ns for ns, _, _ in table}) == 112
    data = set(enumerate_data())
    assert len({t[:5] for t in data}) == 528
    candidates = {squarefree_part(n) for n in possible_products()}
    print("width, lists, triples, forms, discriminants, fields")
    for n in range(1, 20):
        cases = [(ns, h, G, form) for ns, h, G, m, form, _ in data if n == m]
        fs = {form for _, _, _, form in cases}
        ds = discriminants(fs)
        print(
            n,
            len({t[0] for t in cases}),
            len({t[:3] for t in cases}),
            len(fs),
            len(ds),
            len({squarefree_part(-d) for d in ds}),
        )
    for threshold in (2, 1):
        rows = {(ns, h, G) for ns, h, G, n, f, _ in data if n >= threshold}
        assert rows <= table
        forms = {f for ns, h, G, n, f, _ in data if n >= threshold}
        discs = discriminants(forms)
        fields = {squarefree_part(-d) for d in discs}
        sizes = (
            len(rows),
            len({r[0] for r in rows}),
            len(forms),
            len(discs),
            len(fields),
        )
        assert (
            sizes == {1: (109, 96, 386, 122, 34), 2: (109, 96, 350, 121, 34)}[threshold]
        )
        assert fields == candidates - {26}
        print("minimum width", threshold, *sizes)
        print("by h:", Counter(h for ns, h, G in rows))
        print(
            "forms only at width one:",
            len({f for ns, h, G, n, f, _ in data if n == 1} - forms),
        )
    if "--forms" in sys.argv:
        for a, b, c in sorted(forms):
            print(a, b, c, b * b - 4 * a * c)


if __name__ == "__main__":
    report()
