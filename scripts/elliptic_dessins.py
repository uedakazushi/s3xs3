"""Genus-zero three-point coverings, with optional elliptic points.

Support also one or more 2-cycles over 0 (non-modular).

Right permutation action: S over 1728, R^{-1} over 0, T = S^{-1}R
at the cusps. Matrices are tuples of four entries in row order.
Only triangulated regular R-orbits and paired S-edges are filled.
Python 3.8+, standard library.
"""

from collections import Counter
from itertools import permutations

from cusp_graphs import cycles
from semistable_symbols import add, scale

ONE = (1, 0, 0, 1)
S = (0, -1, 1, 0)
T = (1, 1, 0, 1)
R = (0, -1, 1, 1)


def matrix(v, w):
    return (v[0], w[0], v[1], w[1])


def cols(A):
    return A[::2], A[1::2]


def act(A, x):
    v, w = cols(A)
    return add(scale(x[0], v), x[1], w)


def mul(A, B):
    return matrix(*(act(A, x) for x in cols(B)))


def minus(A, B):
    return add(A, -1, B)


def inv(A):
    a, b, c, d = A
    assert a * d - b * c == 1
    return d, -b, -c, a


def power(A, n):
    if n < 0:
        return power(inv(A), -n)
    B = ONE
    for _ in range(n):
        B = mul(B, A)
    return B


def product_of(seq):
    A = ONE
    for B in seq:
        A = mul(A, B)
    return A


def rooted(r, s, root):
    lab = {}
    darts = []

    def vertex(x):
        while x not in lab:
            lab[x] = len(darts)
            darts.append(x)
            x = r[x]

    vertex(root)
    for x in darts:
        vertex(s[x])
    assert len(darts) == len(r)
    return (tuple(lab[r[x]] for x in darts), tuple(lab[s[x]] for x in darts)), tuple(
        darts
    )


def coverings(degree, fix_r=0, fix_s=0, double_r=0):
    """One representative up to relabeling. Include all automorphisms."""
    triples, rem = divmod(degree - fix_r - 2 * double_r, 3)
    assert triples >= 0 and rem == (degree - fix_s) % 2 == 0
    target = 2 + degree - (triples + fix_r + double_r) - (degree + fix_s) // 2
    r = []
    s = []

    def visit(triangles, singles, ends, doubles):
        if not r:
            i = -1
        elif -1 in s:
            i = s.index(-1)
            for j in range(i if ends else i + 1, len(s)):
                if s[j] == -1:
                    s[i], s[j] = j, i
                    yield from visit(triangles, singles, ends - int(i == j), doubles)
                    s[i] = s[j] = -1
        else:
            if not (triangles or singles or ends or doubles):
                c = cycles([r[x] for x in s])
                if len(c) != target:
                    return
                base = tuple(r), tuple(s)
                aut = []
                for d in range(degree):
                    lab, perm = rooted(r, s, d)
                    if lab < base:
                        return
                    if lab == base:
                        aut.append(perm)
                assert aut[0] == tuple(range(degree))
                yield (*base, c, aut)
            return
        for count, a in ((triangles, 3), (singles, 1), (doubles, 2)):
            if count == 0:
                continue
            j = len(s)
            if i >= 0:
                s[i] = j
            s.extend([i] + [-1] * (a - 1))
            r.extend([j + (b + 1) % a for b in range(a)])
            yield from visit(
                triangles - (a == 3), singles - (a == 1), ends, doubles - (a == 2)
            )
            del r[j:]
            del s[j:]
            if i >= 0:
                s[i] = -1

    yield from visit(triples, fix_r, fix_s, double_r)


def orbits(cusps, aut):
    for j, c in enumerate(cusps):
        if min(a[c[0]] for a in aut) == c[0]:
            yield j, sum(a[c[0]] in c for a in aut)


def inverse_word(w):
    return tuple(-i for i in reversed(w))


def reduce_word(w):
    z = []
    for i in w:
        if not i:
            continue
        if z and z[-1] == -i:
            z.pop()
        else:
            z.append(i)
    return tuple(z)


def based_loops(r, s, cusps):
    # Collapse each regular R-triangle and a spanning tree of S-edges.
    rw = [0] * len(r)
    sw = [0] * len(s)
    length = 0
    seen = set()
    tree = set()
    for x in range(len(s)):
        if x in seen:
            continue
        orbit = {x, r[x], r[r[x]]}
        if len(orbit) < 3:
            length += 1
            rw[max(orbit)] = length
        seen.update(orbit)
        # The discovery edge enters this vertex at its first dart.
        if x:
            assert s[x] < x
            tree.add(x)
    for x, y in enumerate(s):
        if x <= y and y not in tree:
            length += 1
            sw[x] = length
            if y != x:
                sw[y] = -length
    assert (
        length
        == len(cusps)
        + sum(bool(x) for x in rw)
        + sum(x == y for x, y in enumerate(s))
        - 1
    )
    data = {}

    def visit(d, P, w):
        (i,) = (i for i, c in enumerate(cusps) if d in c)
        if i in data:
            return
        c = cusps[i]
        j = c.index(d)
        c = c[j:] + c[:j]

        def put(key, L, b):
            data[key] = (mul(mul(P, L), inv(P)), reduce_word(w + b + inverse_word(w)))

        path = ()
        for x in c:
            path += (-sw[x], rw[s[x]])
        put(i, power(T, len(c)), path)
        for x in c:
            if s[x] == x:
                put(("S", x), S, (sw[x],))
            if r[x] == x:
                put(("R", x), inv(R), (-rw[x],))
            elif r[r[x]] == x and rw[x]:
                put(("R2", x), power(R, -2), (-rw[x],))
            visit(s[x], mul(P, inv(S)), reduce_word(w + (-sw[x],)))
            P = mul(P, T)
            w = reduce_word(w + (-sw[x], rw[s[x]]))

    visit(0, ONE, ())
    assert len(data) == length + 1
    keys = list(data)
    for z in permutations(keys[1:]):
        order = [keys[0], *z]
        if not reduce_word(sum((data[i][1] for i in order), ())):
            assert product_of(data[i][0] for i in order) in (ONE, scale(-1, ONE))
            return [(i, data[i][0]) for i in order]
    raise AssertionError((r, s, data))


def star_loops(r, s, cusps, y):
    seq = []
    for i, A in based_loops(r, s, cusps):
        if isinstance(i, tuple):
            assert i[0] == "R"
            assert A[0] + A[3] == 1
            seq.append(("IV*", scale(-1, A)))
        elif i == y:
            seq.append(("I*", scale(-1, A)))
        else:
            seq.append((len(cusps[i]), A))
    assert product_of(A for _, A in seq) == ONE
    return seq


if __name__ == "__main__":
    for parameters in ((18, 0, 0), (10, 1, 0)):
        vals = Counter()
        for r, s, c, aut in coverings(*parameters):
            vals["unmarked"] += 1
            for j, h in orbits(c, aut):
                star_loops(r, s, c, j)
                vals[h] += 1
        print(parameters, vals)
