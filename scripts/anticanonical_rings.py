"""Exact finite checks for papers/anticanonical-rings.tex (Python >= 3.8).

Take the kernel of the five-variable derivation directly, bidegree by
bidegree. Compute the rank of products on the slice x=1,s=0. The slice
is injective in each degree m by homogeneity and the translation s/x^3.
No precomputed generators, mod-p ranks, or truncated v-lifts are used.
"""

import argparse
import math
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product


def primitive(row):
    divisor = 0
    for value in row.values():
        divisor = math.gcd(divisor, value)
        if divisor == 1:
            return row
    return {i: a // divisor for i, a in row.items()}


def insert(pivots, row, boundary):
    """Eliminate columns >= boundary over Q, retaining kernel witnesses."""
    while row:
        i = max(row)
        if i < boundary:
            return primitive(row)
        if i not in pivots:
            pivots[i] = primitive(row)
            return {}
        other = pivots[i]
        a, b = other[i], row[i]
        divisor = math.gcd(a, b)
        a, b = a // divisor, b // divisor
        row = {j: a * t for j, t in row.items()}
        for j, t in other.items():
            val = row.get(j, 0) - b * t
            if val:
                row[j] = val
            else:
                row.pop(j, None)
    return {}


def monomials(m):
    collection = defaultdict(list)
    for v in range(m // 2 + 1):
        remaining = (m - 2 * v) // 3
        for u in range(remaining + 1):
            for t in range(remaining - u + 1):
                for s in range(remaining - u - t + 1):
                    collection[s + 2 * t + 3 * u + v].append((s, t, u, v))
    return collection


def derivative(term):
    """x is determined by the grading. Return (monomial, coefficient)."""
    s, t, u, v = term
    if s:
        yield (s - 1, t, u, v), s
    if t:
        yield (s + 1, t - 1, u, v), t
    if u:
        yield (s, t + 1, u - 1, v), u
    if v:
        yield (s, t, u, v - 1), v


def kernel_on_slice(m):
    all_mons = monomials(m)
    result = {}
    for rho, source in all_mons.items():
        targets = {f: i for i, f in enumerate(all_mons.get(rho - 1, []))}
        pivots = {}
        elements = []
        for i, term in enumerate(source):
            row = {targets[f]: a for f, a in derivative(term)}
            row[-i - 1] = 1
            witness = insert(pivots, row, 0)
            if not witness:
                continue
            check = Counter()
            poly = {}
            for key, value in witness.items():
                s, t, u, v = source[-key - 1]
                for mon, a in derivative((s, t, u, v)):
                    check[mon] += a * value
                if not s:
                    # The third exponent v is fixed by rho,t,u.
                    assert rho == 2 * t + 3 * u + v
                    poly[(t, u)] = value
            assert not any(check.values())
            assert poly
            elements.append(poly)
        assert len(pivots) + len(elements) == len(source)
        if elements:
            independent = {}
            for p in elements:
                insert(independent, p, (0, 0))
            assert len(independent) == len(elements)
            result[rho] = elements
    return result


def formula(m):
    """One-dimensional slices of the proposed bigraded Hilbert series."""
    count = Counter()
    for e in (0, 1):
        for h in range(m // 12 + 1):
            for j in range(m // 6 + 1):
                remaining = m - 12 * h - 9 * e - 6 * j
                for n in range(remaining // 2 + 1):
                    i = remaining - 2 * n
                    if n and i + 2 * j + 3 * e == 0:
                        continue
                    count[6 * h + 3 * e + 2 * j + n] += 1
    return count


def multiply(f, g):
    row = defaultdict(int)
    for (i, j), a in f.items():
        for (r, s), b in g.items():
            row[i + r, j + s] += a * b
    return {key: val for key, val in row.items() if val}


def p(n):
    return 4 * n**3 + 6 * n**2 + 3 * n + 1


def indecomposables(pieces, l, k):
    target = pieces[l * k]
    pivots = {rho: {} for rho in target}
    for j in range(1, k // 2 + 1):
        for r, u in pieces[l * j].items():
            for s, v in pieces[l * (k - j)].items():
                if 2 * j == k and r > s:
                    continue
                rows = pivots[r + s]
                pairs = combinations_with_replacement(u, 2) if u is v else product(u, v)
                for f, g in pairs:
                    if len(rows) == len(target[r + s]):
                        break
                    insert(rows, multiply(f, g), (0, 0))
    codim = Counter()
    for rho, polys in target.items():
        w = 12 * l * k - 2 * rho
        if len(polys) > len(pivots[rho]):
            codim[w] = len(polys) - len(pivots[rho])
    return codim


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--through",
        type=int,
        default=4,
        help="highest anticanonical degree (default 4)",
    )
    args = parser.parse_args()
    if args.through < 1:
        parser.error("--through must be positive")
    if not __debug__:
        parser.error("assertions must be enabled")
    pieces = {}
    for m in range(12 * args.through + 1):
        blocks = kernel_on_slice(m)
        dims = {r: len(v) for r, v in blocks.items()}
        assert dims == formula(m), (m, dims, formula(m))
        if m % 12 == 0:
            k = m // 12
            assert sum(dims.values()) == p(k)
            pieces[k] = blocks
            print(f"m={m:2}  dim={p(k)}")
    for l in range(1, args.through // 2 + 1):
        for k in range(2, args.through // l + 1):
            counts = indecomposables(pieces, l, k)
            expected = {2: 2 * l, 4: 1} if k == 2 else {2: 2 * l}
            print(f"l={l} k={k}  indecomposables by w = {dict(sorted(counts.items()))}")
            assert counts == expected
    print(f"OK: all m <= {12 * args.through}, all l*k <= {args.through}")


if __name__ == "__main__":
    main()
