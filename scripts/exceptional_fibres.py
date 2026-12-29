"""Two surviving orbits over IV* and III*. Python 3.8+, standard library.

Number vertices by the centre 0 and then along each arm, moving outwards.
S: split. T: translation. R: nontrivial root.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd

from additive_diagrams import arms, chains, coefficients, weight
from additive_kernels import e8_counts, records, test
from elliptic_dessins import ONE, cols, minus
from mixed_fibres import plus
from period_lattices import local_order
from semigroups import symmetries
from semistable_symbols import add, det, scale
from star_doubles import stats


def orbits(perm):
    ans = []
    seen = set()
    for i in range(len(perm)):
        if i in seen:
            continue
        a = [i]
        while perm[a[-1]] != i:
            a.append(perm[a[-1]])
        seen.update(a)
        ans.append(tuple(a))
    return ans


def torsion(graph, p, base):
    M, adj = graph
    # Reconstruct the residue of every meridian in the local component group.
    for x in product(range(p), repeat=len(M)):
        if not any(x) or x[base]:
            continue
        if all((2 * v - sum(x[j] for j in adj[i])) % p == 0 for i, v in enumerate(x)):
            yield x


def faithful(adj, aa, bb, l, k, beta, chi):
    D = {i: l for i in aa}
    D.update({i: k for i in bb})
    if any((chi[i] + z) % beta for i, z in D.items()):
        return False
    seq = chains(adj, D)
    if seq is None:
        return False
    for path in seq:
        e = len(path) + 1
        t = e * chi[path[-1]] + weight(adj, path, D)
        assert t % beta == 0
        if gcd(t // beta, e) != 1:
            return False
    return True


def obstruction(M, adj, p, Z, i, j, l, k):
    m, n = M[i], M[j]
    if (m * Z[j] - n * Z[i]) % p:
        return True
    s = l * Z[j] - k * Z[i]
    return any(b * (Z[w] - s * M[w]) % p for v, b in [(i, l), (j, k)] for w in adj[v])


def exceptional(n):
    p = 9 - n
    graph = arms(3, [2, 2, 2]) if n == 6 else arms(4, [3, 3, 1])
    M, adj = graph
    lab = (0, 0, 0, 2, 1, 1, 2) if n == 6 else (0, 0, 0, 0, 1, 0, 1, 1)
    base = 2 if n == 6 else 3
    assert set(torsion(graph, p, base)) == {
        tuple(a * b % p for b in lab) for a in range(1, p)
    }
    step = (0, 3, 4, 5, 6, 1, 2) if n == 6 else (0, 4, 5, 6, 1, 2, 3, 7)
    assert all((lab[j] - lab[i] - M[i]) % p == 0 for i, j in enumerate(step))
    for tag in ("S", "T", "R"):
        beta = p if tag == "R" else 1
        for aa, bb in combinations(
            orbits(step if tag == "T" else list(range(len(M)))), 2
        ):
            if len(aa) * len(bb) != (p if tag == "T" else 1):
                continue
            if M[aa[0]] < M[bb[0]]:
                aa, bb = bb, aa
            i, j = aa[0], bb[0]
            m, nn = M[i], M[j]
            if gcd(m, nn) != 1:
                continue
            l, k = coefficients(m, nn)
            a, b = aa, bb
            reps = []
            for _ in range(p):
                reps.append((tuple(sorted(a)), tuple(sorted(b))))
                a = tuple(step[t] for t in a)
                b = tuple(step[t] for t in b)
            if reps[0] != min(reps):
                continue
            for t in range(beta):
                chi = tuple((z + t * x) % beta for z, x in zip(lab, M))
                if not faithful(adj, aa, bb, l, k, beta, chi):
                    continue
                if tag == "S":
                    assert obstruction(M, adj, p, lab, i, j, l, k)
                yield tag, 1, m, nn, reps[0]


def changes(n):
    # E7 after degree two. Label the leaves of D4 by 00,11,01,10.
    if n == 7:
        M, adj = arms(2, [1, 1, 1, 1])
        a, b, c = tuple(torsion((M, adj), 2, 1))
        assert (0, 0, 0, 1, 1) in (a, b, c)
        Z = (0, 0, 0, 1, 1)
        for beta in (1, 2):
            found = []
            for aa, bb in combinations(orbits((0, 1, 2, 4, 3)), 2):
                i, j = aa[0], bb[0]
                m, n0 = M[i], M[j]
                l, k = coefficients(m, n0)
                for t in range(beta):
                    chi = tuple((v + t * u) % beta for u, v in zip(M, Z))
                    if not faithful(adj, aa, bb, l, k, beta, chi):
                        continue
                    # At two terminal leaves there are just the normal
                    # meridian and the fibre circle on the infinite cover.
                    r = beta if m == n0 == 1 else 1
                    if len(aa) * len(bb) * r == beta:
                        found.append((aa, bb))
            assert found == ([((0,), (1,)), ((0,), (2,))] if beta == 1 else [])
        yield "S", 2, 2, 1, ((0,), (1,))
    # IV or III. Two distinct leaves of multiplicity one remain.
    g = 2 if n == 6 else 3
    p = 9 - n
    for beta in (1, p):
        for t in range(1, p):
            residues = [(a - 1) % beta for a in range(p)]
            if residues[t]:
                continue
            if p == 3:
                # Removed curve has residue of the third vertex.
                r = 1 + 2 * residues[3 - t]
                assert r % beta == 0 and gcd(r // beta, 2) == 1

            yield "S" if beta == 1 else "R", g, 1, 1, ((0,), (t,))


@lru_cache(None)
def pairs(n):
    return list(exceptional(n)) + list(changes(n))


def ht(n, z, X, Y):
    p = 9 - n
    vecs = [v for _, M, *_ in z for v in cols(minus(M, ONE))]
    for w in [(0, 1)] + [(1, t) for t in range(p)]:
        if all(det(w, a) % p == 0 for a in vecs):
            return tuple((det(w, x) % p, det(w, y) % p) for x, y in zip(X, Y))
    raise ValueError()


def tables(n, split):
    p = 9 - n
    T = pairs(n)
    for (d, ns, h, gram), auto, tag, forms, stuff in records(n, split):
        if tag != "ok":
            continue
        assert auto == 1
        z, y, f0, X, Y = stuff
        if h > 1:
            assert h == p and split
            H = ht(n, z, X, Y)
            assert any(a or b for a, b in H)
        for f in forms:
            for l, m in symmetries(f0, f):
                for name, g, a, b, _ in T:
                    if split != (name == "S") or gcd(g, d) > 1:
                        continue

                    def admissible(
                        u,
                        v,
                        name=name,
                        l=l,
                        m=m,
                        z=z,
                        X=X,
                        Y=Y,
                        y=y,
                        h=h,
                        H=(H if h > 1 else None),
                    ):
                        x = add(scale(u[0], l), u[1], m)
                        yv = add(scale(v[0], l), v[1], m)
                        if not test(z, plus(*yv, X, Y)):
                            return False
                        if h > 1:
                            return any((i * x[0] + j * x[1]) % p for i, j in H)
                        if name == "S":
                            return True
                        order = local_order(*z[y][:3], plus(*x, X, Y)[y], (0, 0))
                        return order == (p if name == "R" else 1)

                    yield d, f, name, g, a, b, admissible


def matrices(d):
    for a, b, c, e in product(range(d), repeat=4):
        if (a * e - b * c - 1) % d == 0:
            yield (a, b), (c, e)


def weights1(n):
    p = 9 - n
    W = defaultdict(Counter)
    for split in (True, False):
        for d, f, name, g, m, t, good in tables(n, split):
            if d != 1:
                continue
            for A, B in matrices(p):
                for x, y in [(B, A)] if m == t else [(A, B), (B, A)]:
                    u = add(scale(m, x), t, y)
                    if good(u, (0, 0)):
                        W[f][A, B] += F(1, 2)
    assert all(v.denominator == 1 for T in W.values() for v in T.values())
    return W


def verify_forms(p, L, mu, neighbours):
    """All possible evaluations of the functional at the exceptional end.

    Coordinates are u, v, the boundary circle and a primitive torsion value.
    The first summand fixes the mixed term, and the other three vary freely.
    """
    a, b = L
    for area, x, y in product(range(p), repeat=3):
        M = ((0, 1, area), (2, 0, x), (2, 1, y), (3, 0, a), (3, 1, b))
        if all(
            not sum(t * (u[i] * w[j] - u[j] * w[i]) for i, j, t in M) % p
            for u, N in zip(mu, neighbours)
            for w in N
        ):
            return True
    return False


def check_character(n, P):
    from semistable_torsion import directions

    p = 9 - n
    lab = (0, 0, 0, 2, 1, 1, 2) if n == 6 else (0, 0, 0, 0, 1, 0, 1, 1)
    graph = arms(3, [2, 2, 2]) if n == 6 else arms(4, [3, 3, 1])
    counter = Counter()
    for (d, _, h, _), _, tag, _, stuff in records(n, True):
        if tag != "ok" or h == 1:
            continue
        z, _y, _f0, X, Y = stuff
        H = ht(n, z, X, Y)
        for U, V in directions(p):
            L = next(t for t in H if t != (0, 0))
            k = next(i for i in (0, 1) if L[i])
            cov = tuple((L[0] * x + L[1] * w) * pow(L[k], -1, p) % p for x, w in (U, V))
            span = all(det(L, t) % p == 0 for t in H)
            allowed = any((i * U[0] + j * U[1]) % p for i, j in H)
            for name, g, m, b, ((i, *_), (j, *_)) in P:
                if name != "S" or gcd(g, d) > 1:
                    continue
                l, k = coefficients(m, b)
                A = next(a for a in range(g) if (a * d - 1) % g == 0)
                lists = [[(1, 0, 0, 0), (0, 1, 0, 0)] for _ in range(2)]
                if g == 1:
                    mult, adj = graph
                    r = lab
                elif n == 7 and g == 2:
                    mult, adj = arms(2, [1, 1, 1, 1])
                    r = (0, 0, 0, 1, 1)
                else:
                    mult = [1] * p
                    adj = [set(range(p)) - {v} for v in range(p)]
                    r = range(p)
                mu = [(-l, m * A, m * g, r[i]), (-k, b * A, b * g, r[j])]
                for v, w in enumerate((i, j)):
                    if g > 1 and g != p:
                        # III: tangency of order two. IV: both other branches
                        # are met at a single point of the same leaf.
                        lists[v].append((0, 2 * A, 2 * g, 2 * r[w]))
                    else:
                        lists[v].extend(
                            (0, A * mult[t], g * mult[t], r[t]) for t in adj[w]
                        )
                    assert all(
                        (mu[v][2] * t[3] - t[2] * mu[v][3]) % p == 0 for t in lists[v]
                    )
                    if g == p:
                        lists[v].append((0, 0, 1, 0))
                survives = span and verify_forms(p, cov, mu, lists)
                assert survives != allowed, (
                    n,
                    d,
                    U,
                    V,
                    cov,
                    g,
                    m,
                    b,
                    i,
                    j,
                    A,
                    H,
                    mu,
                    lists,
                    survives,
                    allowed,
                )
                counter[not survives] += 1
    return counter


def lattice_forms():
    from mixed_fibres import records as mix
    from mixed_fibres import union

    fs = union(list(mix()))
    e8 = {f for t in records(8, True) for f in t[3]}
    assert e8 | {(1, 0, 3)} <= fs
    both = set()
    for n in (6, 7):
        F0 = set()
        for split in (True, False):
            rows = list(records(n, split))
            F0 |= {f for t in rows for f in t[3]}
        assert (len(F0), len(F0 - fs)) == ({6: (51, 10), 7: (52, 5)}[n])
        print(n, len(F0), sorted(F0 - fs))
        both |= F0
    assert len(both) == 90 and stats([(0, 0, 0, both | fs)]) == (1, 494, 133, 35)
    print("exceptional", stats([(0, 0, 0, both)]))
    print("union", stats([(0, 0, 0, both | fs)]))


if __name__ == "__main__":
    for n in (6, 7):
        P = pairs(n)
        for t in P:
            print(n, t)
        counts = Counter(t[0] for t in P)
        assert (counts["S"], counts["T"], counts["R"]) == {6: (6, 2, 2), 7: (8, 3, 4)}[
            n
        ]
        print("count", n, counts)
        ct = check_character(n, P)
        assert ct == {6: {True: 96, False: 24}, 7: {True: 142, False: 47}}[n]
        print("boundary functionals", ct)
        for split in (True, False):
            S = list(records(n, split))
            for d in (1, 2, 3, 6):
                ok = [t for t in S if t[2] == "ok" and t[0][0] == d]
                print(n, split, d, stats(ok))
    W6 = weights1(6)
    W7 = weights1(7)
    W8 = {
        f: 38 * v
        for (d, f, t), v in e8_counts(list(records(8, True))).items()
        if d == 1
    }
    max_w = {
        f: max(W6[f].values(), default=0)
        + max(W7[f].values(), default=0)
        + W8.get(f, 0)
        for f in set(W6) | set(W7) | set(W8)
    }
    print("max w", sorted(max_w.items(), key=lambda t: t[1], reverse=True)[:7])
    assert sorted(max_w.values(), reverse=True)[:5] == [168, 138, 107, 95, 94]
    assert max_w[1, 0, 1] == 168
    sq = W6[1, 0, 1]
    assert not W7[1, 0, 1] and Counter(sq.values()) == {14: 12, 16: 12}
    assert sq[(0, 2), (1, 0)] == 16 and W8[(1, 0, 1)] == 152
    print("square", Counter(sq.values()))
    lattice_forms()
