"""Closed intervals. Use IEEE binary64, gradual underflow, correctly rounded
basic operations and sqrt. Every arithmetic endpoint is widened by one ulp."""

import numpy as np
from fractions import Fraction as Q


def dn(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class I:
    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h

    def __neg__(x):
        return I(-x.h, -x.l)

    def __add__(x, y):
        y = box(y)
        return I(dn(x.l + y.l), up(x.h + y.h))

    __radd__ = __add__

    def __sub__(x, y):
        return x + -box(y)

    def __rsub__(x, y):
        return -x + box(y)

    def __mul__(x, y):
        y = box(y)
        if np.all(x.l >= 0) and np.all(y.l >= 0):
            return I(dn(x.l * y.l), up(x.h * y.h))
        a, b, c, d = x.l * y.l, x.l * y.h, x.h * y.l, x.h * y.h
        m, M = np.minimum, np.maximum
        return I(dn(m(m(a, b), m(c, d))), up(M(M(a, b), M(c, d))))

    __rmul__ = __mul__

    def inv(x):
        assert np.all(x.l > 0)
        return I(dn(1.0 / x.h), up(1.0 / x.l))

    def __truediv__(x, y):
        return x * box(y).inv()

    def __rtruediv__(x, y):
        return box(y) * x.inv()

    def sqrt(x):
        assert np.all(x.l >= 0)
        return I(dn(np.sqrt(x.l)), up(np.sqrt(x.h)))

    def sq(x):
        a, b = x.l * x.l, x.h * x.h
        lo = np.where((x.l <= 0) & (x.h >= 0), 0.0, dn(np.minimum(a, b)))
        return I(lo, up(np.maximum(a, b)))


def box(x):
    if isinstance(x, I):
        return x
    if type(x) == int:
        return I(float(x))
    return dec(x)


def dec(x):
    """Decimal constants are rationals, independent of the mesh."""
    r = Q(str(x))
    f = float(r)
    lo, hi = dn(f), up(f)
    assert Q(float(lo)) <= r <= Q(float(hi))
    return I(lo, hi)
