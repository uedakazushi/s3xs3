"""The two surviving components in an affine E8 fibre.

Verify the multiplicities, the local character on each contracted chain,
and the four global meridians. Python 3.8+, standard library.
"""

from collections import Counter
from itertools import combinations
from math import gcd, prod

M = (6, 5, 4, 3, 2, 1, 4, 2, 3)
edges = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 6), (6, 7), (0, 8))
neighbours = [set() for _ in M]
for i, j in edges:
    neighbours[i].add(j)
    neighbours[j].add(i)


def chains(i, j):
    rest = set(range(len(M))) - {i, j}
    if any(len(neighbours[v] & rest) > 2 for v in rest):
        return None
    curves = []
    while rest:
        v = min(v for v in rest if len(neighbours[v] & rest) <= 1)
        path = [v]
        for v in path:
            rest.remove(v)
            path.extend(neighbours[v] & rest)
        curves.append(path)
    return curves


def determinant(A):
    if not A:
        return 1
    return sum(
        (-1) ** i * t * determinant([r[:i] + r[i + 1 :] for r in A[1:]])
        for i, t in enumerate(A[0])
    )


def pairs():
    for i, j in combinations(range(len(M)), 2):
        m, n = M[i], M[j]
        if gcd(m, n) != 1:
            continue
        paths = chains(i, j)
        if paths is None:
            continue
        l = next(x for x in range(1, m + 1) if (n * x - 1) % m == 0)
        k = (n * l - 1) // m
        orders = []
        for path in paths:
            e = len(path) + 1
            x, y = (
                sum(a for a, v in enumerate(path, 1) if v in neighbours[u])
                for u in (i, j)
            )
            assert (x * m + y * n) % e == 0
            assert gcd(e, x * l + y * k) == 1
            assert gcd(e, prod(orders)) == 1
            orders.append(e)
        meridians = [[2, 0, 0, 1], [0, 3, 0, -1], [-m, -m, -l, 0], [-n, -n, -k, 0]]
        assert abs(determinant(meridians)) == 1
        # Recover u, delta and V in the basis delta_2, delta_3, u, V.
        for t, (a, b, c, d) in enumerate(zip(*meridians)):
            delta = -k * c + l * d
            assert m * d - n * c == int(t == 2)
            assert delta == -int(t < 2)
            assert 3 * a + 2 * b + 6 * delta == int(t == 3)
        # Interchanging the two multiplicities, T is sent to 6h - T.
        lp = next(x for x in range(1, n + 1) if (m * x - 1) % n == 0)
        kp = (m * lp - 1) // n
        h = (lp + k) // n
        assert (lp, kp) == (n * h - k, m * h - l)
        yield (i, j), (m, n), (l, k), tuple(sorted(orders))


if __name__ == "__main__":
    assert all(2 * m == sum(M[j] for j in neighbours[i]) for i, m in enumerate(M))
    rows = list(pairs())
    for z in rows:
        print(*z)
    print("Orders:", Counter(t for *_, t in rows))
    sizes = Counter(tuple(sorted(mn)) for _, mn, _, _ in rows)
    print("Multiplicities:", sizes)
    assert len(rows) == 16
    assert Counter(sizes.values()) == {1: 5, 2: 4, 3: 1}
    assert sizes[(3, 4)] == 3
