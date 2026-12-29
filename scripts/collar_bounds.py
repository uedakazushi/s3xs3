"""Outward-rounded finite estimates for disconnected-translations, section 5.

Python 3.8+, python-flint 0.9.0. Run without -O to enable the assertions.
The analytic tail estimate applies beyond 40 in each direction.
"""

from itertools import product

from flint import arb, ctx

CUTOFF = 40


def check(T, bp, bm, sp, sm, ep, em, linear, quadratic, lower):
    bp, bm, sp, sm, ep, em, lower = map(arb, (bp, bm, sp, sm, ep, em, lower))
    frequency = arb.pi() / arb(T // 2).acosh()
    assert arb("1.19") < frequency < arb("1.38")
    if T == 10:
        assert bp < arb.pi() / 2 and bm < arb.pi() / 2
    if T == 14:
        assert bp < 2 * arb.pi() / 3 and bm.cos() > arb(5) / 13
    for b, s in [(bp, sp), (bm, sm)]:
        assert b.sin() > arb(".86") and b.cos() < arb(".4")
        assert 0 < s < b and (b - s) * frequency > arb(".65")

    def nu(k):
        return frequency * k

    def d(k):
        return 1 / (arb(1) / 4 + nu(k) ** 2)

    def energy(b, k):
        rate = 2 * abs(nu(k))
        return (1 + (rate * b).exp() * (rate * b.sin() - b.cos())) / (1 + rate**2)

    wp, wm = energy(bp, 1), energy(bm, 1)
    assert d(1) / 2 * (1 / wp + 1 / wm) < 1
    bound = d(1) / 2 * (ep / wp + em / wm)
    assert 1 + bp.cos() + bound < ep and 1 + bm.cos() + bound < em
    diff = 2 * d(1) * (ep * em / (wp * wm)).sqrt()
    assert diff < arb(".08")
    assert 8 * arb(".011") * (1 - arb(".011") ** 2).sqrt() > arb(".08")
    assert 4 - 8 * arb(".011") ** 2 - arb(".08") > arb("3.91")
    constant = arb("3.91") * (sp + sm) + 4 * (sp.sin() + sm.sin())
    assert constant > lower

    groups = [range(-CUTOFF, 0), range(1, CUTOFF + 1)]
    modes = [k for group in groups for k in group]
    angles = [sp, -sm]
    scale = {
        k: ((ep / energy(bp, k)) if k < 0 else (em / energy(bm, k))).sqrt()
        for k in modes
    }
    h = [{k: scale[k] * (-nu(k) * psi).exp() for k in modes} for psi in angles]
    assert sum(scale[k] * d(k) for k in modes) < arb(".6")
    p = {k: (d(k) / 2, -nu(k) * d(k)) for k in modes}

    def L(k, psi):
        x, y = p[k]
        z = (4 + d(k)) / nu(k)
        a = 4 * (psi.sin() * x + psi.cos() * y)
        # Replacing the positive part by the absolute value also gives an upper bound.
        return ((z - a) ** 2 + 4 * arb(".011") ** 2 * abs(z * a)).sqrt()

    def Q(j, k, psi):
        x, y = p[k]
        z, w = p[j]
        term = abs(psi.sin() * (x * z - y * w) + psi.cos() * (x * w + y * z))
        return term + ((d(j) + d(k)) / (2 * abs(nu(j + k))) if j + k else 0)

    def first(k):
        return sum(weight[k] * L(k, psi) for weight, psi in zip(h, angles))

    def second(j, k):
        return sum(
            weight[j] * weight[k] * Q(j, k, psi) for weight, psi in zip(h, angles)
        )

    lin = sum(sum(first(k) ** 2 for k in group).sqrt() for group in groups)
    quad = sum(
        sum(second(j, k) ** 2 for j, k in product(I, J)).sqrt()
        for I, J in product(groups, groups)
    )

    # Both signs together, using sqrt(k) <= k for k >= 1.
    r = arb("-.65").exp()
    total = 8 * r / (1 - r) ** 2
    tail = 8 * r ** (CUTOFF + 1) * ((CUTOFF + 1) / (1 - r) + r / (1 - r) ** 2)
    assert total < 20 and tail < arb("4e-9")
    assert (2 * 10 + 2 * 2 * 2 * total) * tail < arb(".0001")
    assert lin + arb(".0001") < arb(linear)
    assert quad + arb(".0001") < arb(quadratic)
    assert lower > arb(linear) + arb(quadratic)
    print(f"T={T} W=({wp.str(8)}, {wm.str(8)}) error(q)={diff.str(8)}")
    print(f"lower={constant.str(8)} linear={lin.str(8)} quadratic={quad.str(8)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.prec = 160
    check(10, "1.57", "1.57", "1", "1", "1.05", "1.05", "10", ".7", "14.5")
    check(14, "2.09", "1.17", "1.5", ".4", ".62", "1.51", "11", "1", "12.9")
