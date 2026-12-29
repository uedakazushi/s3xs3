"""Partial contractions over I_N^* for primitive multiplicity pairs.
Encode 0,b,a,b+a by 0,1,2,3 with 2b=Na and 2a=0.
All formulas use Python 3.8+ and the standard library.
"""

from functools import lru_cache
from itertools import product

from additive_diagrams import diagram
from exceptional_fibres import faithful


def add(N, a, b):
    return (a + b - 2 * (a % 2) * (b % 2) + 2 * N * (a % 2) * (b % 2)) % 4


# encode 0, b, k, b+k
def mul(N, n, a):
    return ((a % 2) * (n % 2) + 2 * (n * (a // 2) + N * (n // 2) * (a % 2))) % 4


def order(N, a):
    return 1 if a == 0 else 2 if mul(N, 2, a) == 0 else 4


def change(N, c):
    if c == 0:
        return N, 1, [0, 1, 2, 3], [0] * 4
    if c == 2:
        return 2 * N, 2, [0, 1, 0, 1], [0, 0, 1, 1]
    if N % 2:
        # k'=k/2, b'=-P gives chi(k')=2 and chi(b')=-1.
        return N, 4, [0] * 4, [0, 3, 2, 1]
    # c=1,3 W'=k,b'=b/2- (N/2-c//2)k/2
    j = N // 2 - c // 2
    return (
        N // 2,
        2,
        [0, 2 * ((N // 2 + j) % 2), 2, 2 * (1 - (N // 2 + j) % 2)],
        [0, 1, 0, 1],
    )


def graph(N):
    return diagram(
        [1, 1] + [2] * (N + 1) + [1, 1],
        [(0, 2), (1, 2), (N + 2, N + 3), (N + 2, N + 4)]
        + [(i + 2, i + 3) for i in range(N)],
    )


def options(N, c, q):
    n, beta, im, X = change(N, c)
    Z = [0, 2] + [2 * (i % 2) for i in range(n + 1)] + [1, 3]
    M, A = graph(n)
    r = im[q]
    assert (
        order(n, r)
        == len({add(N, mul(N, i, c), mul(N, j, q)) for i in range(4) for j in range(4)})
        // beta
    )
    leaves = [0, 1, n + 3, n + 4]
    jj = tuple(Z0 for Z0 in leaves if Z[Z0] in {mul(n, i, r) for i in range(4)})
    chi = [X[z] for z in Z]
    for i in range(1, n + 5):
        if i in jj:
            continue
        if M[i] == 1 and r:
            continue
        if r % 2 and i * 2 != n + 4:
            continue
        if not faithful(A, (i,), jj, 1, 0, beta, chi):
            continue
        yield ("L" + str(Z[i]) if M[i] == 1 else i - 2)


@lru_cache(None)
def types(N, c, q):
    r = list(options(N, c, q))
    return sum(isinstance(x, str) for x in r), sum(isinstance(x, int) for x in r)


def explicit(N, c, q):
    # Counts for (1,1), (2,1) in this order.
    if c == 0:
        return 2 * int(N % 2 == 1 and q == 0), int(N % 2 == 0 or q % 2 == 0)
    if c == 2:
        return int(N % 2 == 0 and q % 2 == 0), int(N % 2 == 1 or q % 2 == 0)
    if N % 2 == 0:
        return 2 * int(q in (0, c)), 0
    return 1, 0


def check_central(N, q):
    # Test the correction in the local central extension in characteristic 2.
    # W-coordinates: a,b. Additional periods u (invariant), v with (M-1)v=q.
    (m,) = options(N, 0, q)
    assert isinstance(m, int)
    a, b = q // 2, q % 2
    T = (-a + (N // 2) * b, -b)  # 2Q
    d0, d1 = next(
        (x, y)
        for x, y in product(range(2), repeat=2)
        if (T[0] * x + T[1] * y) % 2 == 1 and (m * x) % 2 == 0
    )
    for x, y in product(range(2), repeat=2):
        if (a * x + b * y) % 2 != 1:
            continue
        # choose H(b0)=D0(q), b0=-u+m*a modulo 2
        hu = (m * x + d0 * a + d1 * b) % 2

        def M(t):
            r, s, u, v = t
            return -r - N * s + v * a, -s + v * b, u, v

        def H(t, x=x, y=y, hu=hu):
            r, s, u, _v = t
            return (x * r + y * s + hu * u) % 2

        def K(t):
            r, s, _u, v = t
            return (d0 * r + d1 * s + v * (v - 1) // 2) % 2

        b0 = (m, 0, -1, 0)
        assert not K(b0) and not K(M(b0))
        for u, v in product(range(4), repeat=2):
            assert not K((-v * T[0], -v * T[1], u, 2 * v))
        for t in product(range(4), repeat=4):
            assert (H(M(t)) - H(t) - t[3]) % 2 == 0
            assert (K(t) + K(M(t)) + t[3] * H(b0)) % 2 == 0


if __name__ == "__main__":
    for N in range(1, 15):
        for c, q in product(range(4), repeat=2):
            assert types(N, c, q) == explicit(N, c, q), (N, c, q, types(N, c, q))
            r = list(options(N, c, q))
            n, beta, im, X = change(N, c)
            assert all(
                (X[add(n, x, y)] - X[x] - X[y]) % beta == 0
                for x, y in product(range(4), repeat=2)
            )
            if c == 0 and q == 2:
                assert r == [N]
        if N % 2 == 0:
            for q in (1, 2, 3):
                check_central(N, q)
        print(N, sum(sum(types(N, c, q)) for c, q in product(range(4), repeat=2)))
