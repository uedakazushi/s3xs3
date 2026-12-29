"""Checks for involutions on the base and exchanges of two quotient divisors.

Python 3.8+, standard library. Run with assertions enabled.
"""

from collections import Counter
from itertools import product

import semigroups as sg
import star_doubles as sd
from cm_orders import reduced
from semistable_symbols import deck


def moving():
    boxes = sg.load()
    rows = []
    for graph, s in enumerate(sg.maps()):
        stabilizers = deck(s)
        if max(stabilizers) == 1:
            continue
        seq = sg.peripherals(s)
        for _, h, _, N, _, e, num in sg.quotients(s):
            if e == 1:
                continue
            assert e == 2
            (j,) = [i for i, t in enumerate(seq) if t[2] == num]
            (j0,) = [
                i for i, (_, _, k) in enumerate(seq) if k != num and stabilizers[k] == 2
            ]
            assert j0 == 1 and seq[j0][1] == 2 and stabilizers[num] == 2
            cols = sg.relation(seq)
            M = sg.parabolic(cols, [int(i != j) for i in range(6)])
            G, piv = sg.gquot(seq, cols, M)
            (a, b, c), l, m = sg.redbasis(G, *piv)
            assert b == 0
            f = (c.denominator * a.numerator, 0, a.denominator * c.numerator)
            f = reduced(*f)
            r = (l[j0] % 2, m[j0] % 2)
            i, j1 = sg.residue(boxes[graph, num], 2)
            assert j1 == 1
            assert (l[j0], m[j0]) == {4: (0, 1), 159: (-1, -8), 172: (-2, 1)}[graph]
            # The kernel of the order two character has basis (1,i),(0,2).
            A, _, C = f
            curve = reduced(A + C * i * i, 4 * C * i, 4 * C)
            assert (r[0] + i * r[1]) % 2 == 1
            for a0, b0, c0, d0 in product(range(2), repeat=4):
                if (a0 * d0 - b0 * c0) % 2 == 0 or (i * a0 + b0) % 2:
                    continue
                assert (i * c0 + d0) % 2 == 1
                assert (r[0] * a0 + r[1] * b0) % 2 == 1
                choices = [
                    t
                    for t in range(2)
                    if (r[0] * (c0 + t * a0) + r[1] * (d0 + t * b0)) % 2 == 0
                ]
                assert choices == [(r[0] * c0 + r[1] * d0) % 2]
            rows.append((graph, N, h, f, (i, j1), r, curve))
    assert rows == [
        (4, 10, 5, (4, 0, 5), (1, 1), (0, 1), (9, 2, 9)),
        (159, 10, 5, (1, 0, 20), (0, 1), (1, 0), (1, 0, 80)),
        (172, 12, 6, (2, 0, 3), (1, 1), (0, 1), (5, 2, 5)),
    ]
    return rows


def exchange():
    """Solve for all T in (1/4)B / B on each admissible star with q=k/2."""
    result = Counter()
    for data, h, status, _, cycles in sd.records(with_cycles=True):
        if status != "ok":
            continue
        z, X, Y = cycles
        if sd.obstruction(z, X, Y) is None:
            continue
        (k,) = [k for kind, _, k, _ in z if kind == "I*"]
        nodes = [
            i
            for i, (n, _, v, _) in enumerate(z)
            if isinstance(n, int) and sd.det(k, v) % 2 == 0
        ]
        if not nodes:
            continue
        (x,) = nodes
        shifts = []
        for t in product(range(4), repeat=4):
            l = t[:2]
            for i, ((n, M, _, _), a, b) in enumerate(zip(z, X, Y)):
                d = sd.act(sd.minus(M, sd.ONE), l)
                d = sd.add(sd.add(d, t[2], a), t[3], b)
                target = sd.scale(2 * int(n == "I*" or i == x), k)
                if any((u - v) % 4 for u, v in zip(d, target)):
                    break
            else:
                shifts.append(t)
        # The two other solutions have a non-integral b coefficient at y.
        assert len(shifts) == 4
        shifts = [t for t in shifts if sd.det(k, t[:2]) % 4 == 0]
        assert len(shifts) == 2
        assert all(
            tuple(j % 2 for j in t) == tuple(j % 2 for j in k + (0, 0)) for t in shifts
        )
        assert all((a - b - 2 * j) % 4 == 0 for a, b, j in zip(*shifts, k + (0, 0)))
        result[data[1], data[2], z[x][0]] += 1
    assert sum(result.values()) == 9
    widths = Counter()
    for (_, _, n), count in result.items():
        widths[n] += count
    assert widths == {1: 2, 2: 2, 3: 2, 4: 1, 5: 2}
    return result


if __name__ == "__main__":
    print(*moving(), sep="\n")
    print(exchange())
