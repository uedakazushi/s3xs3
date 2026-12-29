"""Face counts, fixed points and periods for papers/moment-dynamics.tex.

Uses X as a formal variable for the iterated multiplier. Integer arithmetic.
"""

from collections import Counter
from math import comb


def zero_patterns(p, k):
    """For the boundary of a p-gon, replace each vertex with k indices."""
    result = Counter()
    mask = (1 << k) - 1
    for pattern in range(1 << (p * k)):
        missing = []
        rest = pattern
        count = 0
        for i in range(p):
            a = rest & mask
            rest >>= k
            count += bin(a).count("1")
            if a == mask:
                missing.append(i)
        if len(missing) < 2 or (
            len(missing) == 2 and missing[1] - missing[0] in [1, p - 1]
        ):
            result[p * k - count] += 1
    return result


def coefficients(p, k):
    """Convert the face sum from powers of X-1 into powers of X."""
    result = [0] * (p * k + 1)
    for power, a in zero_patterns(p, k).items():
        for i in range(power + 1):
            result[i] += a * comb(power, i) * (-1) ** (power - i)
    return result


def check(p, k):
    coeff = coefficients(p, k)
    base = coefficients(p, 1)
    assert coeff[::k] == base
    assert not any(a for j, a in enumerate(coeff) if j % k)
    points = [0]
    exact = [0]
    for n in range(1, 26):
        # The coefficient identity lets us use X**k = 2**n.
        total = sum(a * 2 ** (n * j) for j, a in enumerate(base))
        b = 2**n - 1
        assert total == b**p + p * b ** (p - 1) + p * b ** (p - 2)
        points.append(total)
        primitive = total - sum(exact[j] for j in range(1, n) if n % j == 0)
        assert primitive >= 0 and primitive % n == 0
        exact.append(primitive)
    if p == 6:
        assert points[1:4] == [13, 2673, 232897]
    print(f"{p}-gon, {k} copies: {points[1:4]}, periods 1..25 verified")


if __name__ == "__main__":
    for sides, copies in [(6, 2), (6, 3), (8, 2), (4, 4)]:
        check(sides, copies)
