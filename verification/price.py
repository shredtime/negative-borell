"""Exact coefficient test for angular concavity."""

from fractions import Fraction as Q
from itertools import product
from math import comb, lcm

# (r,c,m,n) in thousandths
nodes = [
    (0, 0, 0, 0),
    (-22, 400, 109, 105),
    (-10, 460, 81, 193),
    (-3, 540, 76, 249),
    (17, 640, 50, 333),
    (50, 690, 15, 375),
]


def add(*rows):
    m = max(map(len, rows))
    return [sum(v[i] for v in rows if i < len(v)) for i in range(m)]


def mul(p, q):
    w = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            w[i + j] += a * b
    return w


def scale(t, p):
    return [t * x for x in p]


def derivative(p):
    return [i * p[i] for i in range(1, len(p))]


D = [100, 43, 75]
D2 = mul(D, D)
D3 = mul(D2, D)
D4 = mul(D, D3)
H = [100, 0, -75]


def diff(p, k):
    return add(mul(derivative(p), D), scale(-k, mul(p, derivative(D))))


def row(beta, X, v):
    r, c, m, n = [Q(t, 1000) for t in v]
    p = (
        Q(216, 100) * beta
        - Q(120002, 10000)
        + r
        - (1 - beta) * c
        + X * (Q(989, 1000) + Q(4, 5) * beta)
    )
    q = (1 - beta) * (3 + m - X) * Q(403, 2)
    h = -(1 - beta) * (1 - n) * Q(403, 2) ** 2
    N = add(scale(p, D4), scale(q, D3), scale(h, mul(H, H)))
    A = diff(N, 4)
    B = diff(A, 5)
    T = add(mul(N, D2), [0] + scale(5, mul(A, D)), [0, 0] + scale(2, B))
    t = lcm(*(x.denominator for x in T))
    return [int(-x * t) for x in T]


def check(p, depth=0):
    if min(p) > 0:
        return 1
    if depth > 24 or p[0] <= 0 or p[-1] <= 0:
        raise ValueError
    n = len(p) - 1
    L = [sum(p[j] * comb(n - j, i - j) for j in range(i + 1)) for i in range(n + 1)]
    R = [sum(p[j] * comb(j, i) for j in range(i, n + 1)) for i in range(n + 1)]
    return check(L, depth + 1) + check(R, depth + 1)


def main():
    counts = []
    for beta, X, v in product((Q(365, 1000), Q(8, 10)), (0, 5), nodes):
        co = row(beta, X, v)
        counts.append(check(co))
    print(len(counts), "vertices,", sum(counts), "terminal coefficient lists")


if __name__ == "__main__":
    main()
