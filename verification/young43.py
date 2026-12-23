"""Exact checks for the rational Young comparison. Python 3, python-flint,
NumPy. Polynomial and tensor coefficients are arbitrary precision integers.
"""

from flint import fmpz_mpoly_ctx
from math import comb
import numpy as np

s, z, y = fmpz_mpoly_ctx.get(("s", "z", "y")).gens()


def terms(z):
    # In the two-radius inequality, a(z)=A/M and g(z)=B/M.
    A = 40300 * (100 - 75 * z * z)
    M = 200 * (100 + 43 * z + 75 * z * z) ** 2
    B = 40300 * (100 + 43 * z + 75 * z * z)
    return A, M, B


def exact(H, D):
    G = H // D
    if G * D != H:
        raise ValueError("inexact division")
    return G


def err(d=20, e=70):
    # d,e in hundredths.  H=2*t^3*m^2*M^2*(P+y^2*P'-2*y)
    a, m, b = terms(z)
    A, M, B = terms(z * y**2)
    t = 1 + s
    return (
        2 * (1 - y) ** 2 * t**3 * m * m * M * M
        + 2 * s * t**2 * (-b * M + y * y * t * B * m) * m * M
        + s**2 * t * ((a * a - b * m) * M * M + y * y * t * t * (A * A - B * M) * m * m)
        + (d * s**3 * (1 - y * y * t**3) + e * s**4 * (1 + y * y * t * t))
        * exact(m * m * M * M, 50)
    )


def coeffs(E, ranges):
    dims = list(map(int, E.degrees()))
    f = np.zeros(tuple(x + 1 for x in dims), dtype=object)
    for t, a in E.terms():
        f[tuple(map(int, t))] = int(a)
    for i, (a, b, c, d) in enumerate(ranges):
        n = dims[i]
        if (a, b, c, d) == (0, 1, 1, 0):
            continue
        # Substitute (a+b*X)/(c+d*X), then multiply by (c+d*X)^n.
        mat = np.array(
            [
                [
                    sum(
                        comb(j, v)
                        * a ** (j - v)
                        * b**v
                        * comb(n - j, k - v)
                        * c ** (n - j - k + v)
                        * d ** (k - v)
                        for v in range(max(0, k + j - n), min(j, k) + 1)
                    )
                    for k in range(n + 1)
                ]
                for j in range(n + 1)
            ],
            dtype=object,
        )
        f = (f.swapaxes(i, -1) @ mat).swapaxes(i, -1)
    return f


def cuts(T):
    # Divide the last variable by X -> X/(2+X) or X -> 1+2X.
    n = T.shape[-1] - 1
    l = np.array(
        [
            [comb(n - j, i - j) * 2 ** (n - i) if i >= j else 0 for i in range(n + 1)]
            for j in range(n + 1)
        ],
        dtype=object,
    )
    r = np.array(
        [[comb(j, i) * 2**i if i <= j else 0 for i in range(n + 1)] for j in range(n + 1)],
        dtype=object,
    )
    return T @ l, T @ r


def verify(T, depth=0):
    if T.min() >= 0:
        return 1
    if depth > 30:
        raise ValueError("depth limit")
    return sum(verify(np.rollaxis(U, -1), depth + 1) for U in cuts(T))


def shift(E):
    # y -> y-a(z), clearing m^degree
    a, m, _ = terms(z)
    t = int(E.degrees()[2])
    out = 0
    for j in range(t + 1):
        L = 0
        for (i, k, l), v in E.terms():
            if l == j:
                L += v * s**i * z**k
        out += L * (y * m - a) ** j * m ** (t - j)
    return out


def low(E):
    # s -> (1-y)/(3+s)
    G = sum(
        v * (1 - y) ** int(i) * (3 + s) ** (6 - int(i)) * z ** int(j) * y ** int(k)
        for (i, j, k), v in E.terms()
    )
    return exact(G, (1 - y) ** 2)


def run(d=20, e=70):
    pos = (0, 1, 1, 0)
    small = (0, 1, 8, 8)
    big = (1, 8, 8, 0)
    unit = (0, 1, 1, 1)
    H = err(d, e)
    K = exact(H.compose(s, z, 1 + s * y), s * s)
    L = shift(K)

    def test(E, r, t):
        print("Degrees", E.degrees(), "leaves", verify(coeffs(E, [r, pos, t])))

    test(H, big, pos)
    test(low(H), pos, unit)
    test(K, small, (3, 1, 1, 0))
    for f in [1, -1]:
        test(L, small, (f, 48 * f, 8, 8))
        test(exact(L.compose(s, z, f * s * y), s * s), small, unit)
        test(exact(L.compose(s * y, z, f * y), y * y), unit, small)


if __name__ == "__main__":
    run()
