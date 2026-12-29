"""七点の幅稿 §§3–6。Python 3.8 以上と SymPy で行列と合同式を検査。

python3 scripts/cusp_widths.py
python3 scripts/cusp_widths.py 35 12

整数データだけを返す。陰関数定理で必要な大きさは判定しない。
"""

import argparse
from math import gcd

from sympy import Integer, Matrix, eye, isprime, symbols
from sympy.ntheory.modular import solve_congruence


def matrices(b, d, e):
    A, B, C, D = [
        Matrix(q) for q in [(2, 2, 1), (-b, 2, 2), (2, 1, 2), (2, -d, -d - e)]
    ]
    I = eye(3)
    n1, n2, n3 = [I[i, :] for i in range(3)]
    pairs = [
        (A, n2 - n1),
        (A - B, n2),
        (B, n3 - n2),
        (B - C, n3),
        (C, n1 - n3),
        (C - D, n1),
        (D - A, n1),
    ]
    reflections = [
        k * l - I
        for k, l in [(A, n1), (A, n2), (B, n2), (B, n3), (C, n3), (C, n1), (D, n1)]
    ]
    product = eye(3)
    mon = []
    for i, (k, l) in enumerate(pairs):
        M = I + k * l
        assert (l * k)[0].expand() == 0
        assert (M - reflections[i] * reflections[(i + 1) % 7]).expand() == I * 0
        product = (product * M).expand()
        mon.append(M)
    assert product == I
    assert (mon[6] * mon[0]).trace().expand() == 3 - 2 * (d + 2)
    assert (mon[4] * mon[5]).trace().expand() == 3 - 2 * (d + e + 2)
    assert Matrix.hstack(A, B, C).det().expand() == 3 * b + 8
    assert Matrix.hstack(A, C, D).det().expand() == 2 * ((d + 2) + (d + e + 1))
    return pairs


def choose(m, n):
    if m <= 0 or n <= 0 or gcd(m, n) != 1:
        raise ValueError("幅は互いに素な正整数に限る")
    w = m * n
    b = w
    while b % 2 == 0:
        b //= 2
    while b < 9:
        b *= 3
    conditions = [(0, m), (2, n)]
    if w % 2:
        conditions.append((2 - w, 4))
    elif m % 2 == 0:
        conditions[0] = (-w, 2 * m)
    else:
        conditions[1] = (2 - w, 2 * n)
    j, modulus = map(int, solve_congruence(*conditions))
    while j < 3:
        j += modulus
    P = 4 * max(j, 3 * b + 8) + 1
    while not isprime(P):
        P += 4
    s, t = (w * P + j) // 2, (w * P - j) // 2
    assert s + t == w * P and s - t == j
    assert (gcd(s, t), gcd(s - 1, t + 1)) == (m, n)
    assert gcd(2, gcd(s, t - 1)) == 1
    assert gcd(2 * (s + t), 3 * b + 8) == 1
    return b, j, P, s - 2, 1 - j


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", nargs="?", type=int, default=35)
    parser.add_argument("n", nargs="?", type=int, default=12)
    args = parser.parse_args()
    matrices(*symbols("b d e"))
    print("seven products, adjacent traces and lattice minors OK")
    count = 0
    for m in range(1, 65):
        for n in range(1, 65):
            if gcd(m, n) == 1:
                choose(m, n)
                count += 1
    print(f"congruences OK for {count} ordered coprime pairs up to 64")
    b, j, P, d, e = choose(args.m, args.n)
    widths = [
        gcd(gcd(*map(int, k[:2])), int(k[2]))
        for k, l in matrices(*map(Integer, (b, d, e)))
    ]
    assert widths == [1] * 5 + [args.n, args.m]
    print(f"b={b}, j={j}, P={P}, d={d}, e={e}, widths={widths}")
    print("integer data only; analytic size threshold for P is not certified")


if __name__ == "__main__":
    main()
