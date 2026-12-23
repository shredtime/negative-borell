"""Angular comparison over all matrices.  See the paper for interpolation
and endpoint rounding. Run with IEEE binary64 arithmetic and assertions on."""

import numpy as np
from flint import arb, ctx
from functools import lru_cache
from enclose import I, dn, up, dec, Q

if not __debug__ or np.finfo(float).nmant != 52:
    raise RuntimeError("Use IEEE binary64 and enable assertions.")
np.seterr(divide="raise", over="raise", invalid="raise")
nodes = [
    [0, 0, 0, 0, 0],
    [0.27, -0.022, 0.4, 0.109, 0.105],
    [0.37, -0.01, 0.46, 0.081, 0.193],
    [0.49, -0.003, 0.54, 0.076, 0.249],
    [0.69, 0.017, 0.64, 0.05, 0.333],
    [0.85, 0.05, 0.69, 0.015, 0.375],
]


def quadr():
    """Chord weights of min(.989 chi_3^2,5)."""
    grid = [
        0,
        2,
        5,
        10,
        15,
        20,
        30,
        40,
        50,
        65,
        80,
        100,
        120,
        150,
        180,
        220,
        260,
        300,
        360,
        430,
        500,
    ]
    with ctx.workprec(160):
        c = arb(989) / 1000
        xx = [arb(j) / 100 for j in grid]
        a = [arb(0) for x in xx]
        F = H = arb(0)
        for i in range(1, len(xx)):
            y = (xx[i] / (2 * c)).sqrt()
            t = 2 * y * (-y * y).exp() / arb.pi().sqrt()
            g = y.erf() - t
            h = 3 * c * g - 2 * c * y * y * t
            b = (h - H - xx[i - 1] * (g - F)) / (xx[i] - xx[i - 1])
            a[i - 1] += g - F - b
            a[i] += b
            F, H = g, h
        a[-1] += 1 - F
        weights = [float(v.mid()) for v in a]
        for v, t in zip(a, weights):
            assert v > 0 and abs(v - arb(t)) < arb(1) / 10**15
    return grid, a


X, wt = quadr()


def coefficients(x):
    if x == 1:
        return arb(1), arb(2) / 5, -arb(1) / 35
    d = x * x - 1
    u = x.acos() / (-d).sqrt()
    return (
        3 * ((4 * x * x - 3) * u + 2 * x**3 - 3 * x) / (16 * d),
        3 * ((1 - 4 * x * x) * u + 2 * x**3 + x) / (8 * d**2),
        ((12 * x * x + 3) * u - 2 * x**3 - 13 * x) / (16 * d**3),
    )


def value(x, y, co):
    if y <= x:
        a, b, c = co
        return a + y * y * (b + y * y * c)
    R = (1 - x * x + y * y).sqrt()
    a, b, c = coefficients(y / R) if x != 1 else coefficients(arb(1))
    t = x * x / (R * R)
    return R * (a + t * (b + t * c))


@lru_cache(None)
def surface(k):
    x = [1.0]
    while x[-1] > 0:
        x.append(max(0.0, x[-1] - k * (1.03 - x[-1])))
    x = np.array(x[::-1])
    eps = np.maximum(np.diff(x, prepend=0), np.diff(x, append=1))
    y = [0.0]
    while y[-1] < 3:
        y.append(y[-1] + k * (0.024 + y[-1]))
    while y[-1] < 128:
        y.append(y[-1] * 1.1)
    y = np.array(y)
    assert x[0] == 0 and x[-1] == 1 and y[0] == 0
    assert min(np.diff(x)) > 0 and min(np.diff(y)) > 0
    Y = [arb(float(v)) for v in y]
    F = np.zeros((len(x), len(y)))
    for i, v in enumerate(x):
        a = arb(float(v))
        co = coefficients(a)
        for j, z in enumerate(Y):
            h = value(a, z, co)
            F[i, j] = float(h.mid()) + 2.0e-11
            assert arb(float(F[i, j])) > h
    print("Enclosed", F.size, "support values at mesh", k, flush=True)
    x = I(x[:, None])
    s = (4 + x.sq()).sqrt().inv()
    root = I(5.0).sqrt()
    assert np.all((I(F[:, [0]]) * s * root).h < 1.00000009)
    r = (I(F[:, 1:]) - I(F[:, :-1])) / (I(y[1:]) - I(y[:-1]))

    def pad(a):
        return np.c_[np.zeros(len(a)), a, np.ones(len(a))]

    b = I(pad(r.l), pad(r.h))
    assert np.all(b.l[:, 1:] > b.h[:, :-1])
    assert np.all(np.any((b.l > 0.01511) & (b.h < 0.01989), axis=1))
    g = (I(np.c_[F, F[:, -1]]) - b * I(np.r_[y, y[-1]])) * root * s
    assert np.all(g.l > 0)
    return x, I(up(eps[:, None])).sq(), s, b, g


@lru_cache(3)
def fixed(k, be, l):
    """Lower bounds at fixed mesh width k, beta=be and lambda=l.

    In Section 5 notation, f is g(u), g is the support bound from E.2,
    and D is alpha evaluated at xi=0. All six rows come from (5.2).
    """
    assert Q("0.365") <= Q(str(be)) <= Q("0.8") and 0 < Q(str(l)) <= Q("3.5")
    be, l = dec(be), dec(l)
    x, eps, s, b, g = surface(k)
    B = b.sq()
    u = (1 - be) * l * B
    den = 1 + 0.43 * u + 0.75 * u.sq()
    f = 2.015 / den
    a = 2.015 * (1 - 0.75 * u.sq()) / den.sq()
    J0 = 8 * (1 - B - g.sq()) - 2.6 * eps
    price = (0.989 + 0.8 * be - (1 - be) * f) * B
    assert (0.989 + 0.8 * be - (1 - be) * f).l.min() > 0
    rows = []
    for j, r, c, m, n in nodes:
        V = (
            J0
            + (
                2.16 * be
                - 4.0002
                + dec(r)
                + (1 - be) * (-dec(c) + (3 + dec(m)) * f - (1 - dec(n)) * a.sq())
            )
            * B
        )
        D = dec(2.2499) + 1.5 * dec(j)
        rr = 8 * D / (8 - D)
        coeff = []
        for v in X:
            D1 = D + 0.49 * I(float(v)) / 100
            q = 8 * D1 / (8 - D1) - rr
            assert D1.h < 6
            coeff.append((max(0.0, dn(v / 100)), max(0.0, q.l)))
        rows.append((V.l, D.l, rr.l, coeff))
    return price.l, rows


def evalcost(h, d, be, l, k=0.06, lo=0.0):
    """Evaluate (E.1) after the mesh loss at a single matrix corner.

    When lo is positive the small-mean argument covers b up to 0.02.
    The numerical part only needs the xi=0 entry in that case.
    """
    x, eps, s, b, g = surface(k)
    price, rows = fixed(k, be, l)
    H, E = (dec(h), dec(d)) if lo else (I(h), I(d))
    U = (x * H + 4 * E) * s / I(5.0).sqrt()
    W = np.maximum(0.0, (0.8 * ((H - x * E) * s).sq()).l)
    T = np.maximum(0.0, (g - U).sq().l)
    P = np.maximum(0.0, dn(price + dn(dec(0.49).l * T)))
    out = np.full(len(X), 1.0e5)
    for V, D, rr, coeff in rows:
        A = dn(dn(V + dn(D * T)) + dn(rr * W))
        assert np.isfinite(A).all() and np.isfinite(P).all()
        goal = (
            min(out[-1], (D + 2.45) * ((1 - h) ** 2 + 4 * (1 - d) ** 2) / 5 + 0.00001)
            if not lo
            else 1.0
        )
        mask = A <= goal
        if lo:
            mask &= b.h >= dec(0.015).l
        out = np.minimum(out, goal)
        if not mask.any():
            continue
        a0 = A[mask]
        if lo:
            out[0] = min(out[0], a0.min())
            continue
        w0 = np.broadcast_to(W, A.shape)[mask]
        p0 = P[mask]
        for i, (v, q) in enumerate(coeff):
            z = dn(dn(a0 + dn(v * p0)) + dn(q * w0))
            out[i] = min(out[i], z.min())
    assert np.isfinite(out).all()
    return sum(v * arb(float(a)) for v, a in zip(wt, out)), out


def params(v):
    beta = round(min(0.78, 0.365 + 0.4 * v + 0.7 * v * v), 4)
    return beta, round(min(3.5, 1.34 * 0.635 / (1 - beta)), 5)


def checkboxes():
    cnt = 0
    total = 0

    def box(h, d, dh, dd):
        nonlocal cnt, total
        assert dh >= 2.0**-16
        if Q(h) >= Q(995, 1000) or d + dd < h or Q(h) ** 2 + 4 * Q(d) ** 2 > 5:
            return
        gap = 1 - h
        if dh < 0.7 * gap and dh < 0.2:
            be, l = params(gap - dh / 2)
            k = (
                0.065
                if gap >= 0.15
                else (
                    0.04
                    if gap >= 0.06
                    else 0.024 if gap >= 0.025 else 0.013 if gap >= 0.012 else 0.007
                )
            )
            slack = Q(6, 5) * (Q(dh) ** 2 + 4 * Q(dd) ** 2) + Q(2, 10**7)
            ok = True
            for a in (h, h + dh):
                for z in (d, d + dd):
                    total += 1
                    v, _ = evalcost(a, z, be, l, k)
                    if not v > arb(slack.numerator) / slack.denominator:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                cnt += 1
                return
        for i in [0, 0.5]:
            for j in [0, 0.5]:
                box(h + i * dh, d + j * dd, dh / 2, dd / 2)

    box(0.0, 0.0, 1.0, 1.125)
    print("Angular comparison:", cnt, "accepted rectangles,", total, "corner tests.")


def near():
    # h in [.995,1], d in [.995,1.002]. Only X=0 needed.
    least = 1.0
    for i in range(995, 1001):
        for j in range(995, 1003):
            v, out = evalcost(i / 1000, j / 1000, 0.365, 1.34, 0.02, 0.015)
            least = min(least, float(out[0]))
            assert Q(float(out[0])) > Q(63, 10**7), (i, j, out[0])
    print("Near-orthogonal minimum, rounded down in units of 1e-10:", Q(least) * 10**10 // 1)


if __name__ == "__main__":
    ctx.prec = 180
    near()
    checkboxes()
