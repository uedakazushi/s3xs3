"""Affine fibre diagrams, contraction of chains, local characters.
Python 3.8+, standard library.
"""

from itertools import combinations
from math import gcd


def arms(m, lengths):
    """Star with central multiplicity m; vertices numbered a whole arm at a time."""
    M = [m]
    E = []
    for n in lengths:
        assert m % (n + 1) == 0
        j = 0
        for i in range(n, 0, -1):
            E.append((j, len(M)))
            j = len(M)
            M.append(m * i // (n + 1))
    return diagram(M, E)


def diagram(M, E):
    adj = [set() for _ in M]
    for a, b in E:
        adj[a].add(b)
        adj[b].add(a)
    assert all(2 * m == sum(M[j] for j in adj[i]) for i, m in enumerate(M))
    return tuple(M), adj


def chains(adj, keep):
    rem = set(range(len(adj))) - set(keep)
    if any(len(adj[v] & rem) > 2 for v in rem):
        return None
    paths = []
    while rem:
        v = min(v for v in rem if len(adj[v] & rem) <= 1)
        path = [v]
        for i in path:
            rem.remove(i)
            path.extend(adj[i] & rem)
        paths.append(path)
    return paths


def coefficients(m, n):
    assert gcd(m, n) == 1
    l = next(a for a in range(1, m + 1) if (n * a - 1) % m == 0)
    return l, (n * l - 1) // m


def weight(adj, path, D):
    return sum(i * sum(D.get(v, 0) for v in adj[x]) for i, x in enumerate(path, 1))


def unrooted(graph, i, j):
    M, adj = graph
    m, n = M[i], M[j]
    paths = chains(adj, [i, j])
    if paths is None or gcd(m, n) != 1:
        return None
    l, k = coefficients(m, n)
    orders = []
    for path in paths:
        e = len(path) + 1
        assert weight(adj, path, {i: m, j: n}) % e == 0
        if gcd(e, weight(adj, path, {i: l, j: k})) > 1:
            return None
        orders.append(e)
    return m, n, l, k, tuple(sorted(orders))


def e8():
    from affine_e8 import pairs

    E8 = arms(6, [5, 2, 1])
    E6 = arms(3, [2, 2, 2])
    D4 = arms(2, [1, 1, 1, 1])
    assert {
        (i, j): t for i, j in combinations(range(9), 2) if (t := unrooted(E8, i, j))
    } == {ij: (*mn, *lk, o) for ij, mn, lk, o in pairs()}
    for g, F, vertices in ((1, E8, range(9)), (2, E6, [0, 1, 2]), (3, D4, [0, 1])):
        for i, j in combinations(vertices, 2):
            t = unrooted(F, i, j)
            if t is None:
                continue
            m, n, l, k, orders = t
            yield g, i, j, g * m, g * n, l, k, orders


if __name__ == "__main__":
    for t in e8():
        print(t)
