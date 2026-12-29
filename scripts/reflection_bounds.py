"""Interval checks for seven-reflections (Python 3.8+, python-flint 0.9.0).

The integral equations and error bounds for Gaussian quadrature and grid
interpolation are proved in the paper. Exact decimal strings and Arb balls
are used throughout the proof checks. Run with assertions enabled.
"""

from flint import acb, arb, ctx

ctx.prec = 128
PI = arb.pi()
P = PI / 3
LEFT = arb(2)
RIGHT = arb(17) / 8
I = acb(0, 1)
SCALE = 10**6
ORDER = 32
STEPS = 192
ERROR = arb(0, "1e-8")


def exp_i(t):
    return (I * t).exp()


def polynomials():
    """Real parts of degree-four polynomials evaluated at exp(i*t)."""
    u = [0, -1391578, 645037, -184581, 25145]
    a = [2290585, -2624188, 1020926, -247974, 28847]
    b = [0, -1970412, 1073813, -337201, 48744]
    first = [-I * v / SCALE for v in u]
    second = [
        acb(x, -y) * exp_i(-2 * P * k) / SCALE for k, (x, y) in enumerate(zip(a, b))
    ]
    third = [-x.conjugate() for x in second]
    return first, second, third


G = polynomials()
EDGES = [P, PI, 5 * P]
JUMPS = [[v - u for u, v in zip(G[j], G[(j + 1) % 3])] for j in range(3)]


def regular():
    """Polynomial part of H g after subtracting the three logarithms."""
    r = [acb(0)] * 5
    for j, g in enumerate(G):
        start, end = EDGES[j] - 2 * P, EDGES[j]
        m = [2 * P] + [
            (exp_i(k * end) - exp_i(k * start)) / (I * k) for k in range(1, 5)
        ]
        for n in range(1, 5):
            for k in range(n):
                r[n - k] -= I * g[n] * m[k] / (2 * PI)
                r[n - k - 1] -= I * g[n] * m[k + 1] / (2 * PI)
    return r


REGULAR = regular()


def evaluate(c, w):
    v = c[-1]
    for a in reversed(c[:-1]):
        v = v * w + a
    return v.real


def hstar(t, barrier=False):
    """In barrier mode subtract .08/pi times the sum of absolute logarithms."""
    w = exp_i(t)
    y = 1 - evaluate(REGULAR, w)
    for coeff, edge in zip(JUMPS, EDGES):
        jump = evaluate(coeff, w)
        dist = abs(2 * ((t - edge) / 2).sin())
        if barrier and dist < 1 and jump > arb(".08"):
            y -= (jump - arb(".08")) * dist.upper().log() / PI
        else:
            if not dist > 0:
                return None
            z = dist.log()
            y -= jump * z / PI
            if barrier:
                y -= arb(".08") * abs(z) / PI
    return y


def density():
    n = 0
    todo = [(arb(0), P), (P, PI)]
    while todo:
        x, y = todo.pop()
        v = hstar(x.union(y), True)
        if v is not None and v > arb(".38"):
            n += 1
            continue
        assert y - x > arb("1e-9")
        t = (x + y) / 2
        todo.extend([(x, t), (t, y)])
    for c, x in zip(JUMPS, EDGES):
        assert evaluate(c, exp_i(x)) > arb(".21")
    assert hstar(arb(0, "2e-8")) < arb("1.1")
    print("Density barrier and jumps checked on", n, "subintervals", flush=True)


def pieces(l, r, at_left, at_right):
    d = (r - l) / 16
    for k in range(16):
        a, b = l + k * d, l + (k + 1) * d
        if k == 0 and at_left:
            for j in range(56):
                yield a + d / (2 ** (j + 1)), a + d / (2**j)
        elif k == 15 and at_right:
            for j in range(56):
                yield b - d / (2**j), b - d / (2 ** (j + 1))
        else:
            yield a, b


def quadrature():
    # The proof bounds the contribution of each omitted tip and the
    # simultaneous quadrature error on any union used below by 1e-8.
    rule = [arb.legendre_p_root(ORDER, k, weight=True) for k in range(ORDER)]
    edges = [arb(0), P, LEFT, RIGHT, PI]
    groups = []
    for j, (l, r) in enumerate(zip(edges, edges[1:])):
        grid = []
        for a, b in pieces(l, r, j == 1, j == 0 or j == 3):
            for u, w in rule:
                x = (a + b) / 2 + (b - a) / 2 * u
                wt = (b - a) * w / (2 * PI)
                v = hstar(x)
                assert v > 0
                grid.append((x, wt, wt * v))
        groups.append(grid)
    return groups


def mass(grid):
    return sum(a[2] for a in grid) + ERROR


def cot(t):
    a, b = (t / 2).sin_cos()
    return b / a


def kernel(j, s, t):
    # Value and s derivative for row estimates.
    c = cot(s + t)
    if j == 0:
        d, e = cot(s - t), cot(s - PI)
        return 11 * (c + d - 2 * e) / 4, 11 * (2 * e**2 - c**2 - d**2) / 8
    d = cot(s)
    return (c - d) / 4, (d**2 - c**2) / 8


def norms(g):
    for j in [0, 1]:
        r0 = arb(0)
        r1 = arb(0)
        for t, w, _ in g[2] + g[3] if j == 0 else g[0] + g[1] + g[2]:
            for s in [P] if j == 0 else [P, PI]:
                a, b = kernel(j, s, t)
                r0 += a * a * w
                r1 += b * b * w
        assert (r0 + ERROR).sqrt() < [arb(".49"), arb(".30")][j]
        assert (r1 + ERROR).sqrt() < [arb(".97"), arb(".28")][j]
    assert mass(g[2] + g[3]) - arb(2) / 11 > arb(".011")
    assert mass(g[3]) - arb(2) / 11 < arb("-.011")
    assert mass(g[2]) < arb(".023")
    print("Operator rows and endpoint masses verified", flush=True)


def integrals(j, s, parts):
    """Endpoint residuals. The common integration region is evaluated once."""
    w = exp_i(s)
    p = evaluate(G[j], w)
    q = evaluate([I * n * z for n, z in enumerate(G[j])], w)
    if j == 0:
        v = cot(s - PI)
        a, b = s.sin_cos()
        b1 = 1 / (1 + b)
        f = v - p
        d = -(1 + v * v) / 2 - q
        for part in parts:
            for x, y in part:
                u = y / (x - b)
                f += a * (u + y * b1)
                d += (b * x - 1) * u / (x - b) + y * b1
            yield f + ERROR, d + ERROR
    else:
        v = cot(s)
        f = v - p
        d = -(1 + v * v) / 2 - q
        for part in parts:
            for x, y in part:
                a = (v * x - 1) / (v + x)
                f += (a - v) * y
                d += (v * v - a * a) * y / 2
            yield f + ERROR, d + ERROR


def residual(g):
    square = arb(0)
    for j in [0, 1]:
        if j == 0:
            parts = [[(t.cos(), 11 * y / 2) for t, _, y in p] for p in [g[3], g[2]]]
        else:
            parts = [[(cot(t), y / 4) for t, _, y in p] for p in [g[0] + g[1], g[2]]]
        n = STEPS * (j + 1)
        step = P / STEPS
        sampled = []
        for k in range(n + 1):
            s = (P if j else arb(0)) + k * step
            (r0, d0), (r1, d1) = integrals(j, s, parts)
            # Additional variation of the derivative for row 2 between
            # the endpoint cutoffs is bounded analytically in the paper.
            assert abs(d0) < arb(".049") and abs(d1) < arb(".049")
            if j == 1:
                assert abs(d0) < arb(".016") and abs(d1) < arb(".016")
            m = abs(r0).union(abs(r1)).upper()
            assert m < arb(".0211")
            sampled.append(m)
        for a, b in zip(sampled, sampled[1:]):
            # Each point is at distance at most step/2 from one grid point.
            z = a.union(b).upper() + arb(".06") * step / 2
            square += z * z * step / PI
        print("Residual samples verified for arc", j + 1, flush=True)
    assert square.sqrt() < arb(".008")
    print("L2 residual below 0.008", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this proof check without -O")
    density()
    data = quadrature()
    norms(data)
    residual(data)
