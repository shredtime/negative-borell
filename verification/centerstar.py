"""Exact center check for output five. Standard Python, no packages."""

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
from fractions import Fraction as Q
from math import comb, factorial, lcm
from functools import lru_cache

# Gamma shapes and exponents in twentieths. Flag 1 for W=V_{1,2}/(4z).
# Rows G, V_{1,3/2}, V_{0,6/5}, V_{2,6/5}, V_{2,-1:3}, W.
params = [
    (10, 40, 0),
    (25, 25, 0),
    (12, 18, 0),
    (32, 38, 0),
    (10, 60, 0),
    (20, 50, 0),
    (30, 40, 0),
    (40, 30, 0),
    (50, 20, 0),
    (30, 20, 1),
]
R = 10**48
S = 10**22


def root20(n):
    x = 1 << ((n.bit_length() + 19) // 20)
    while True:
        y = (19 * x + n // x**19) // 20
        if y >= x:
            return x
        x = y


@lru_cache(None)
def gamma(e):
    x = Q(e, 20)
    h = Q(1)
    for i in range(1024, 0, -1):
        h = 1 + 256 * h / (x + i)
    return h * root20(256 * R**20) ** e / (x * R**e)


def poisson_table(a, b):
    n0 = gamma(20 + b) / gamma(20 + a + b)
    assert 0 < n0 <= 1
    tab = []
    for k in range(6):
        t = [int(n0 * R)]
        for j in range(1, 257):
            t.append(t[-1] * (b + 20 * j) // (a + 20 * k + b + 20 * j))
        tab.append(t)
        n0 *= Q(20, 20 * (k + 1) + a + b)
    return tab


def binom(x, n):
    p = Q(1)
    for j in range(n):
        p = p * (x - j) / (j + 1)
    return p


def derivatives(a, flag, small):
    p = Q(a, 20) - flag - Q(small, 2)
    alpha = Q(a, 20)
    return [
        [binom(p, i - k) * binom(-alpha, k) / (4**flag) for k in range(i + 1)]
        for i in range(7)
    ]


def values(m, d, small, tables):
    y = root20(m * R**20 // d)
    weights = [R]
    for j in range(1, 257):
        weights.append(weights[-1] * m // (d * j))
    total = sum(weights)
    out = []
    for (a, b, f), table in zip(params, tables):
        row = []
        for k, co in enumerate(table):
            val = sum(map(int.__mul__, weights, co))
            j = a + 20 * k - 10 * small - 20 * f
            row.append(val * y**j * S // (total * R ** (j + 1)))
        out.append(row)
    return out


def affine(v):
    d = lcm(*(a.denominator for a in v))
    return d, [int(a * d) for a in v]


@lru_cache(None)
def transforms(a, f, small, r):
    P = derivatives(a, f, small)
    err = sum(abs(q) for q in P[6])
    assert err <= 200
    mats = []
    for i in range(6):
        vec = [Q(0)] * 6
        for j in range(i + 1):
            s = Q(comb(i, j), comb(5, j) * r**j)
            for k, b in enumerate(P[j]):
                vec[k] += s * b
        assert sum(abs(v) for v in vec) < 2
        mats.append(affine(vec))
    return mats, 2 + int(S * err / r**6) + 2 * 10**4


def intermediate(tables):
    for j in range(-20, 6):
        small = int(j < 0)
        for i in range(64):
            r = 64 + i
            m, d = r << max(j, 0), 64 << max(-j, 0)
            vals = values(m, d, small, tables)
            rows = []
            errors = []
            for (a, b, f), v in zip(params, vals):
                mats, err = transforms(a, f, small, r)
                rows.append([sum(map(int.__mul__, p, v)) // q for q, p in mats])
                errors.append(err)
            for idx, row in enumerate(zip(*rows)):
                yield (j, i, idx), row, errors


def small_region(tables):
    rows = []
    errs = []
    for (a, b, f), tab in zip(params, tables):
        t = tab[0][0] * S // (R * 4**f * 2 ** (a - 10 - 20 * f))
        rows.append(t)
        errs.append((t // 2**20 if a == 10 + 20 * f else t) + 10000)
    yield (-21,), rows, errs


def large_region():
    # Remove the common constant vector and divide by y=1/z.
    rows = []
    errs = []
    for a, b, f in params:
        p = [Q(1)]
        for j in range(1, 14):
            p.append(p[-1] * Q((a + 20 * (j - 1)) * (20 * (j - 1) - b), 400 * j))
        row = [t / 4 for t in p[:12]] if f else p[1:13]
        rows.append(
            [
                sum(Q(comb(i, j), comb(11, j) * 64**j) * row[j] for j in range(i + 1))
                for i in range(12)
            ]
        )
        error = Q(16)
        for i in range(13 - f):
            error *= Q(a + 20 * i, 20 * 64)
        errs.append(int(S * error * (1 if f else 64)) + 2)
    for i, row in enumerate(zip(*rows)):
        if i == 0:
            yield (6, 0), [x * S for x in row], [0] * len(row)
        else:
            yield (6, i), [x * S // 1 for x in row], errs


def data():
    tables = [poisson_table(a, b) for a, b, f in params]
    yield from small_region(tables)
    yield from intermediate(tables)
    yield from large_region()


def conv(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def control(c):
    h = [200, c, 150]
    k = [200, 0, -150]
    g = conv(h, h)
    t = conv(g, g)
    p = conv(conv(g, h), [403, 0, 0])
    q = conv(conv(k, k), [403**2, 0, 0, 0, 0])
    return list(zip(t, p, q))


def positive(v):
    if min(v) >= 0:
        return True
    tab = [a * factorial(i) * factorial(8 - i) for i, a in enumerate(v)]

    def split(tab, depth):
        if min(tab) >= 0:
            return True
        if depth >= 14 or tab[0] < 0 or tab[-1] < 0:
            return False
        L = []
        R = []
        while tab:
            L.append(tab[0] << (len(tab) - 1))
            R.append(tab[-1] << (len(tab) - 1))
            tab = [a + b for a, b in zip(tab, tab[1:])]
        return split(L, depth + 1) and split(R[::-1], depth + 1)

    return split(tab, 0)


nodes = [
    (0, 0, 0, 0, 0),
    (270, -22, 400, 109, 105),
    (370, -10, 460, 81, 193),
    (490, -3, 540, 76, 249),
    (690, 17, 640, 50, 333),
    (850, 50, 690, 15, 375),
]
ctl = control(86)


def check(tag, row, errors):
    g, v1, v0, vc, t, r, p, q, y, w = row
    eg, ev1, ev0, evc, et, er, ep, eq, ey, ew = errors
    assert w > ew, tag
    J = min(Q(850), Q(((g - v1 - eg - ev1) * 4 - 9 * (w + ew)) * 1000, 6 * (w + ew)))
    assert J >= 0, (tag, J)
    i = next(i for i in range(1, len(nodes)) if nodes[i][0] >= J)
    L, H = nodes[i - 1 : i + 1]
    width = H[0] - L[0]
    _, f, k, m, n = [(H[0] - J) * a + (J - L[0]) * b for a, b in zip(L, H)]
    D = 1000 * width
    # radial row of P = M0 - g(u) M1 + a(u)^2 M2, scaled by 10.
    M0 = 7 * t - 16 * r + 36 * p - 22 * q + 5 * y
    M1 = 15 * r - 20 * p + 5 * q
    M2 = 5 * r - 10 * p + 5 * q
    E0 = 7 * et + 16 * er + 36 * ep + 22 * eq + 5 * ey
    E1 = 15 * er + 20 * ep + 5 * eq
    E2 = 5 * er + 10 * ep + 5 * eq
    # beta=1 and 73/200. Scale 10000 D.
    for B in [200, 73]:
        U = 200 - B
        C = (40000 - 108 * B) * D - 10000 * f + 50 * U * k
        A = 10000 * D * (g - v0 - eg - ev0) + C * w - abs(C) * ew
        if U == 0:
            assert A >= 0, (tag, J, A)
            continue
        A += 5 * U * D * (10 * vc - M0 - 10 * evc - E0)
        P = 5 * U * (D * (M1 - E1) - 10 * (3 * D + m) * (w + ew))
        Z = 5 * U * (10 * (D - n) * (w - ew) - D * (M2 + E2))
        poly = [a * A + b * P + c * Z for a, b, c in ctl]
        assert positive(affine(poly)[1]), (
            tag,
            J,
            min(poly),
            [float(u / (D * S * 10000)) for u in (A, P, Z)],
        )


if __name__ == "__main__":
    i = 0
    for tag, v, e in data():
        check(tag, v, e)
        i += 1
    print(i, "center vertices verified")
