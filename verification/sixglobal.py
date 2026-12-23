"""Finite rational bounds for the six-dimensional angular comparison."""

from fractions import Fraction as Q
from math import isqrt, factorial


def verify(test):
    if not test:
        raise ArithmeticError("six-dimensional comparison failed")


def ceilroot(n):
    return isqrt(n) if isqrt(n) ** 2 == n else isqrt(n) + 1


def upper_exp(t):
    return sum(t**j / factorial(j) for j in range(18)) + t**18 / factorial(18) / (1 - t / 19)


def main():
    # x=.99 chi_4^2. Lower bound E min(4,(x-1.001)_+).
    scale = Q(198, 100)
    a = Q(1001, 1000) / scale
    b = a + 4 / scale
    lower = scale * (
        (2 + a) / upper_exp(a) - (2 + b) / sum(b**j / factorial(j) for j in range(18))
    )
    verify(lower > Q(9, 4))
    c = Q(1001, 1000)
    Z = Q(1)
    for j in (293, 194, 153, 112, 76, 50, 34, 26, 22, 20):
        B = Q(80, 3) * max(0, 1 - Q(46, 10) * Z) / (Q(351, 10) + 40 * Z)
        C = 19 / (Q(351, 10) + 40 * Z)
        v = (c + 4 * Z) * (c - B) ** 3 / (Q(585, 10) * (1 + C * B) ** 2)
        Z = Q(j, 1000)
        verify(Z * Z >= v)
    verify(16 * (1 - Q(46, 10) * Z) / 6 > (Q(151, 100) + 2 * Z) ** 2)
    print("   ten angular substitutions passed")
    L = 1000
    H = 0
    for step in range(6):
        # upper L/1000, lower h^2 >= H/1000
        A = Q(isqrt(1000 * H // 6), 1000)
        D = Q(0)
        for i in range(51):
            lam = Q(1001 - 20 * i, 1000)
            cost = Q(0)
            for j in range(80):
                q = Q(j, 250)
                if 10 * q * q >= lam:
                    break
                B = (lam - 10 * q * q) / (1 + q * q)
                z = max(0, 4 * A - Q(j + 1, 250) * (4 + B))
                cost = max(cost, (B * (4 * Q(L, 1000) + B) - z * z) / (4 + B))
            D += cost * Q(2 * i + 1, 50**2) * Q(5, 39)
        # Bound D upwards in units 10^-9 before taking roots.
        d = (D.numerator * 10**9 + D.denominator - 1) // D.denominator
        L = ceilroot((2 * d + 999) // 1000)
        H = max(0, 1000 - ceilroot((42 * d + 999) // 1000))
        print(
            "   round",
            step + 1,
            "D billionths <=",
            d,
            "L thousandths <=",
            L,
            "h^2 thousandths >=",
            H,
        )
    verify(D == 0 and H == 1000)


if __name__ == "__main__":
    main()
