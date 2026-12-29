"""Connected oriented cubic maps with 24 darts on the sphere.

Right action; R = ST, R is the cyclic order, S pairs darts, T gives cusps.
The signs encode the SL2 lift with positive cusp monodromies. Standard library.
"""

from collections import Counter


def rot(d):
    return d - 2 if d % 3 == 2 else d + 1


def cycles(p):
    used = set()
    result = []
    for d in range(len(p)):
        if d in used:
            continue
        a = []
        while d not in used:
            used.add(d)
            a.append(d)
            d = p[d]
        assert a[0] == d
        result.append(a)
    return sorted(result, key=lambda c: (len(c), c))


def rooted(s, root):
    # Relabel R-cycles in the order of discovery, starting at root.
    lab = {}
    darts = []

    def add(k):
        for x in (k, rot(k), rot(rot(k))):
            lab[x] = len(darts)
            darts.append(x)

    add(root)
    out = []
    for d in darts:
        if s[d] not in lab:
            add(s[d])
        out.append(lab[s[d]])
    return tuple(out)


def maps():
    s = []

    def visit():
        try:
            i = s.index(-1)
        except ValueError:
            if len(s) == 24 and len(cycles(tuple(map(rot, s)))) == 6:
                yield tuple(s)
            return
        for j in range(i + 1, len(s)):
            if s[j] == -1:
                s[i], s[j] = j, i
                yield from visit()
                s[i] = s[j] = -1
        if len(s) < 24:
            s[i] = len(s)
            s.extend((i, -1, -1))
            yield from visit()
            del s[-3:]
            s[i] = -1

    s.extend((-1,) * 3)
    for m in visit():
        if all(rooted(m, d) >= m for d in range(1, 24)):
            yield m


def signs(s):
    # epsilon_i epsilon_{iS}=-1, and product over each R cycle is -1.
    eqs = [(1 << i) + (1 << j) for i, j in enumerate(s) if i < j]
    eqs += [7 << i for i in range(0, 24, 3)]
    basis = {}
    for u in eqs:
        rhs = 1
        while u:
            i = u.bit_length() - 1
            if i not in basis:
                basis[i] = u, rhs
                break
            a, b = basis[i]
            u ^= a
            rhs ^= b
        else:
            assert not rhs
    assert len(basis) == 19
    x = 0
    for i in sorted(basis):
        u, rhs = basis[i]
        x |= ((bin(u & x).count("1") ^ rhs) & 1) << i
    eps = tuple(1 - 2 * ((x >> i) & 1) for i in range(24))
    assert all(
        eps[d] != eps[s[d]] and eps[d] * eps[rot(d)] * eps[rot(rot(d))] == -1
        for d in range(24)
    )
    return eps


def cusps(s):
    return cycles(tuple(map(rot, s)))


if __name__ == "__main__":
    data = list(maps())
    for m in data:
        signs(m)
    types = Counter(tuple(map(len, cusps(s))) for s in data)
    assert len(data) == 191 and len(types) == 112
    print(len(data), "maps", len(types), "width lists", Counter(types.values()))
    print("width one", sum(v for ns, v in types.items() if ns[0] == 1))
    print("width one darts", sum(v * ns.count(1) for ns, v in types.items()))
