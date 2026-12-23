"""Exact scalar comparisons for output dimension five."""

from fractions import Fraction as F


def D(n):
    return F(2 * n + 4, 2 * n + 5)


def ratios(p, theta, first, last):
    r = F(int(first > 0))
    steps = []
    for n in range(first, last + 1):
        R = (n * r / p + D(n) - theta) / ((n + 2) * D(n))
        assert R > -1
        steps.append(R)
        r = R / (1 + R)
    return steps


if not __debug__:
    raise RuntimeError("Enable assertions.")
p0, p1 = F(4, 5), F(1961, 2000) ** 2
R = ratios(p1, p1, 0, 205)
assert R[-1] > F(1, 8000) and D(205) > p1
assert all(r < 0 for r in ratios(p0, 1, 0, 8))
for p, j, N in [(p0, 1, 12), (p1, 9, 81)]:
    R = ratios(p, 1, j + 1, N)
    assert all(r > 0 for r in R)
    assert R[-1] > F(1, N + 1) and N * (1 / p - 1) >= F(5, 2)
print("All scalar comparisons passed.")
