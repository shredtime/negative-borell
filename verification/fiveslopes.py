"""Integer proof of the two slope inequalities. Run with Python 3."""

from math import isqrt
from fractions import Fraction as F
from itertools import product

params = [(12, 18), (32, 38), (10, 60), (20, 50), (40, 30), (50, 20), (30, 20), (25, 25)]


def rows():
    for beta, t, (b, h) in product(
        (F(365, 1000), F(8, 10)),
        (0, F(7, 1000)),
        ((0, 0), (F(403, 200), 0), (F(403, 200), F(403, 200) ** 2)),
    ):
        r = 1 - beta
        theta = F(1, 5) + F(122, 1000) * t
        yield [
            beta * (F(9, 5) - F(73, 100) * t) - r * theta,
            r * theta,
            r * (F(7, 5) - F(7, 10) * t),
            r * (-F(8, 5) - 3 * b * F(1, 2) + h * F(1, 2)),
            r * (1 + t) * (F(11, 5) + (b - h) * F(1, 2)),
            -r * (1 + F(305, 200) * t),
            -(F(99, 100) + F(4, 5) * beta - r * b),
            0,
        ]
    yield [0] * 6 + [-F(996, 1000), 1]


def tail():
    for C in rows():
        a = sum(C)
        b, c = 0, 0
        for f, (k, j) in zip(C, params):
            alpha, beta = F(k, 20), F(j, 20)
            if f > 0:
                b -= f * max(beta, 1) * alpha
            else:
                b -= f * beta * alpha
                c += f * 3 * alpha * (alpha + 1)
        assert min(a, a + b / 128 + c / 128**2) > 0


D = 10**32


def rounds(a, b):
    return (a + b - 1) // b


def initial(k):
    # Enclose Gamma(k/20)*exp(1024) scaled by D.
    a = 20 * D // k
    b = rounds(20 * D, k)
    lo = a
    hi = b
    for n in range(1, 2049):
        a = a * 20480 // (k + 20 * n)
        b = rounds(b * 20480, k + 20 * n)
        lo += a
        hi += b
    root = isqrt((D * D) << k)
    return lo * root // D, rounds((hi + 2 * b) * (root + 1), D - 1)


def tables():
    I = {k: initial(k) for a, b in params for k in (b + 20, a + b + 20)}
    L = []
    U = []
    for a, b in params:
        v = I[b + 20]
        w = I[a + b + 20]
        l = [v[0] * D // w[1]]
        u = [rounds(v[1] * D, w[0])]
        assert 0 < l[0] <= u[0] <= D
        for n in range(1, 385):
            l.append(l[-1] * (b + 20 * n) // (a + b + 20 * n))
            u.append(rounds(u[-1] * (b + 20 * n), a + b + 20 * n))
        L.append(l)
        U.append(u)
    assert 1000 * L[2][0] >= 510 * D and 10 * L[7][0] >= 3 * D
    return L, U


def node(m, n, L, U):
    X = m * D**20 // n
    a, b = 0, 2 * D
    while b - a > 1:
        c = (a + b) // 2
        if c**20 <= X:
            a = c
        else:
            b = c
    l = [D]
    u = [D]
    for i in range(1, 385):
        l.append(l[-1] * m // (i * n))
        u.append(rounds(u[-1] * m, i * n))
    dl = sum(l)
    du = sum(u) + 2 * u[-1]
    lo = []
    hi = []
    for (q, _), A, B in zip(params, L, U):
        num = sum(map(int.__mul__, l, A))
        den = sum(map(int.__mul__, u, B)) + 2 * D * u[-1]
        lo.append(num * a**q // (du * D**q))
        hi.append(rounds(den * b**q, dl * D**q))
    return lo, hi


def grid(N=128):
    L, U = tables()
    den = 10**18
    R = []
    for row in rows():
        assert all((x * den).denominator == 1 for x in row)
        R.append([int(x * den) for x in row])
    lo, _ = node(1, 1024, L, U)
    low = 10**80
    for k in range(-10, 7):
        for j in range(1, N + 1):
            z = (N + j) << max(k, 0)
            d = N << max(-k, 0)
            nxt, hi = node(z, d, L, U)
            value = min(
                sum(c * (v if c > 0 else w) for c, v, w in zip(row, lo, hi)) for row in R
            )
            if value < low:
                low = value
                arg = (k, j)
            lo = nxt
    print(N, low * 10**8 // (den * D), arg)
    assert low * 10**8 >= 4958 * den * D


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    tail()
    grid()
