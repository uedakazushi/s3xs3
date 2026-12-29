"""Certified period bounds at the six cusps of the I_19 elliptic K3.

Run with python3 (standard library, assertions enabled). All analytic estimates
use integers, including root separation, Taylor tails and endpoint changes.
"""
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

S = 1 << 352
N = 208


def ceil_div(a, b):
    assert b > 0
    return -(-a // b)


class Ball:
    """Centre (x+i*y)/S, error at most r/S in the complex l^1 norm."""
    __slots__ = ("x", "y", "r")

    def __init__(self, x=0, y=0, r=0):
        self.x, self.y, self.r = x, y, r

    def size(self):
        return abs(self.x) + abs(self.y) + self.r

    def __neg__(self):
        return Ball(-self.x, -self.y, self.r)

    def __add__(self, z):
        if isinstance(z, int):
            return Ball(self.x + z*S, self.y, self.r)
        return Ball(self.x+z.x, self.y+z.y, self.r+z.r)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        if isinstance(z, int):
            return Ball(self.x*z, self.y*z, self.r*abs(z))
        err = self.size()*z.r + self.r*(abs(z.x)+abs(z.y))
        return Ball((self.x*z.x-self.y*z.y)//S, (self.y*z.x+self.x*z.y)//S,
                    2+ceil_div(err, S))

    __rmul__ = __mul__

    def inverse(self):
        a = abs(self.x) + abs(self.y)
        b = self.x*self.x + self.y*self.y
        # Geometric series at the centre, ||1/centre||_1 = S*a/b.
        assert b > a*self.r
        return Ball(S*S*self.x//b, -S*S*self.y//b,
                    2+ceil_div(S*S*a*a*self.r, b*(b-a*self.r)))

    def __truediv__(self, z):
        if isinstance(z, int):
            assert z > 0
            return Ball(self.x//z, self.y//z, 2+ceil_div(self.r, z))
        return self*z.inverse()

    def real(self):
        return Ball(self.x, 0, self.r)

    def imag(self):
        return Ball(self.y, 0, self.r)

    def sqrt(self):
        assert not self.y and self.x >= self.r
        a = isqrt(S*(self.x-self.r))
        b = isqrt(S*(self.x+self.r)) + 1
        return Ball(a, 0, b-a)


ONE = Ball(S)
P = [59, 62, 61, 38, 15, 4]
Q = [115*ONE/4, 48, 36, 16]
F = [28, 74, 109, 114, 86, 50, 21, 6, 1]
G = [299*ONE/2, 1167*ONE/2, 2517*ONE/2, 1873, 2136, 1932, 1416, 846, 408, 156, 45, 9, 1]
# L(v) = (P v')' + Q v. For z=1/t and v=z^2 u, L(v) = z L_inf(u).
P_INF = [0] + P[::-1]
Q_INF = [(2*i-4)*p + q for i, (p, q) in
         enumerate(zip(P[::-1], Q[::-1]+[0, 0]), 0)]
assert Q_INF.pop(0) == 0


def shifted(poly, a):
    """Coefficients of poly(a+x), in ascending order."""
    powers = [ONE]
    for _ in poly[1:]:
        powers.append(powers[-1]*a)
    return [sum(comb(j, i)*poly[j]*powers[j-i] for j in range(i, len(poly)))
            for i in range(len(poly))]


def root(x, y=0):
    """Newton only proposes a centre. Rouche proves uniqueness in the disc."""
    z = Ball(x*S//1000, y*S//1000)
    for _ in range(8):
        p = shifted(P, z)
        u = z - p[0]/p[1]
        z = Ball(u.x, u.y)
    p = shifted(P, z)
    d = 1 << 24
    assert (z-Ball(x*S//1000, y*S//1000)).size() < S//1000
    # Euclidean radius d/S. Higher powers are bounded by (d/S)^2.
    assert (p[0].size()*S*S + sum(t.size() for t in p[2:])*d*d
            < (max(abs(p[1].x), abs(p[1].y))-p[1].r)*d*S)
    return Ball(z.x, z.y, 2*d)


def series(a, h, initial, rhs=0, inf=False):
    """Return v(a+h), v'(a+h), integral on the step for L(v)=rhs.

    initial = (value,) at a simple root, (value, derivative) elsewhere.
    None asks the caller to shorten the step to satisfy the tail bound.
    """
    p = shifted(P_INF if inf else P, a)
    q = shifted(Q_INF if inf else Q, a)
    s = 2-len(initial)
    if s:
        assert p[0].size() <= 2*p[0].r
    inv = p[s].inverse()
    scale = [ONE]
    for _ in p:
        scale.append(scale[-1]*(2*h))
    # Normalized recurrence for b_n = (2h)^n v^{(n)}(a)/n!.
    A = [inv*p[i+s]*scale[i] for i in range(1, len(p)-s)]
    B = [inv*v*scale[i+2-s] for i, v in enumerate(q)]
    if (sum(v.size() for v in A)
            + ceil_div(sum(v.size() for v in B), N*(N+1)) >= S):
        return None
    b = [initial[0]]
    if not s:
        b.append(initial[1]*(2*h))
    for n in range(2-s, N+1):
        m = n-1+s
        u = sum(v*(n-i)*b[n-i] for i, v in enumerate(A, 1) if n >= i)
        v = sum(w*b[m-1-i] for i, w in enumerate(B) if m > i)
        if m == 1:
            v = v - rhs*scale[2-s]*inv
        b.append((-m*u-v)/(m*n))
    # All later b_n are bounded by the maximum in the last recurrence window.
    r = max(v.size() for v in b[-max(len(A), len(B)+1-s):])
    terms = [v/(1 << i) for i, v in enumerate(b)]
    val = sum(terms) + Ball(r=ceil_div(r, 1 << N))
    der = sum(i*v for i, v in enumerate(terms)) + Ball(r=ceil_div((N+2)*r, 1 << N))
    integ = sum(v/(i+1) for i, v in enumerate(terms)) + Ball(r=ceil_div(r, 1 << N))
    return val, der/h, integ*h


def follow(a, end, initial):
    """Continue the homogeneous solution along the segment."""
    total = Ball()
    for _ in range(256):
        for k in range(20):
            h = (end-a)/(1 << k)
            step = series(a, h, initial)
            if step is not None:
                break
        else:
            raise ArithmeticError("step too short")
        v, d, integral = step
        total += integral
        if not k:
            return v, d, total
        initial = (v, d)
        a += h
    raise ArithmeticError("too many steps")


def bracket(a, h, v, d, inf=False):
    """Integral from a singular endpoint a to a+h using L(w)=1, w(a)=0."""
    w, dw, _ = series(a, h, (Ball(),), rhs=1, inf=inf)
    return shifted(P_INF if inf else P, a+h)[0]*(v*dw-d*w)


def invert_at(t, v, d):
    """Change variables at t. The reverse change has the same formula."""
    return v*t*t, -(2*v+t*d)*t*t*t


def to_infinity(x, sign):
    t = sign*32*ONE
    v, d, total = follow(x, t, (ONE,))
    u, du = invert_at(t, v, d)
    return total + bracket(Ball(), t.inverse(), u, du, inf=True)


def from_infinity(x):
    t = -32*ONE
    u, du, total = series(Ball(), t.inverse(), (ONE,), inf=True)
    h = -ONE/32
    v, d, middle = follow(t, x+h, invert_at(t.inverse(), u, du))
    return -total + middle - bracket(x, h, v, d)


def norm_factor(t):
    """1/sqrt(-a), with the square root of positive real part."""
    z = -shifted(G, t)[0]/shifted(F, t)[0]
    x, y = z.real(), z.imag()
    u = (((x*x+y*y).sqrt()+x)/2).sqrt()
    assert u.x > u.r
    return (u + Ball(0, S)*y/(2*u)).inverse()


def thimble(x, y, ratio, n):
    """Integral for v_x(x)=1 and certified coefficient of the boundary."""
    h = (x-y)/64
    v, d, total = follow(x, y+h, (ONE,))
    f, df, _ = series(y, h, (ONE,))
    W = shifted(P, y+h)[0]*(d*f-v*df)
    B = W/shifted(P, y)[1]
    # 3.14 < pi < 3.15; the monodromy coefficient is an integer.
    pi = Ball(3145*S//1000, 0, S//200+1)
    m = Ball(0, 2*S)*pi*B*ratio
    assert 2*(m-n).size() < S
    return total - bracket(y, h, v, d)


def periods():
    x = root(-1868)
    assert x.y == 0 and -1869*S < 1000*(x.x-x.r) < 1000*(x.x+x.r) < -1868*S
    gx = shifted(G, x)[0]
    assert gx.x+gx.r < 0
    y = [x, root(-906, 1713), root(-35, 1449)]
    I, J = -to_infinity(x, -1), to_infinity(x, 1)
    A = 2*I+J
    sq = (19*ONE).sqrt()
    nu = 3*I/A
    eta = sq*shifted(F, x)[0].sqrt().sqrt()*from_infinity(x)/A
    mu = 3*(1-eta)/19
    assert I.x > I.r and J.x > J.r
    assert eta.x > eta.r and 2*eta.size() < S
    r = [norm_factor(t) for t in y]

    def Z(i, j, n):
        return 3*thimble(y[i], y[j], r[i]/r[j], n)*r[i]/(r[0]*A)

    # Both pairs of thimbles over each endpoint use the same generator.
    z0 = Z(1, 0, -4)+Z(2, 0, 5)
    assert abs(z0.x) <= z0.r and abs(z0.x)+z0.r < S//4
    assert (z0.imag()/sq+mu).size() < S//10**52
    yield nu, -z0.imag()/sq
    for z in (Z(0, 1, 4)-Z(2, 1, 3), Z(0, 2, -5)-2*Z(1, 2, -3)):
        yield z.real(), z.imag()/sq


# The decimal cells in the paper. Digits following the decimal point.
DIGITS = [
    "623343264539845641199879479161369368473277574384590766509703",
    "125155557553505226044922688864752629776531369895113576619457",
    "126687369499988612565506668404582802689064295907404259749884",
    "152625321691221174334114646299952773764533947724357363070646",
    "105133833387451739538272868370738003275669512189984542727397",
    "175849204834685585252613652297341115366619370142038107779916",
]
DENOMS = [(9832477135237883287613900792, 9280248502188595623601390066),
          (406385128721719838918717624719, 703499878908221398304855574753),
          (157253295662695899076939072728, 142967181295536336890787005313)]


def remainder(x, q):
    w = x*q
    return w - (w.x+S//2)//S


def certify():
    data = [v for row in periods() for v in row]
    assert len(data) == len(DIGITS)
    cells = []
    # Redo the separation test with the printed decimal cells alone.
    for v, digits in zip(data, DIGITS):
        n, d = int(digits), 10**60
        assert len(digits) == 60 and not v.y
        assert S*n < d*(v.x-v.r) and d*(v.x+v.r) < S*(n+1)
        cells.append(Ball(n*S//d, 0, ceil_div(S, d)+1))

    for x, q in zip(cells[:2], DENOMS[0]):
        e = remainder(x, q)
        assert abs(e.x) > e.r and 10**27*e.size() < S
    for k, qs in enumerate(DENOMS[1:], 1):
        (a, b), (c, d) = [[remainder(x, q) for x in cells[2*k:2*k+2]] for q in qs]
        assert 3*10**14*max(a.size()+b.size(), c.size()+d.size()) < S
        det = a*d-b*c
        assert abs(det.x) > det.r
    print("Certified boundary coefficients, six decimal cells and separation bounds.")
    for label, cell in zip(("nu", "mu", "alpha1", "beta1", "alpha2", "beta2"), DIGITS):
        print(f"{label:6s}  0.{cell} < value < 0.{int(cell)+1:060d}")


if __name__ == "__main__":
    certify()
