"""Integral checks for the three-range comparison in dimension five.
Only Python standard library.
"""

from fractions import Fraction as F

P = 10**12
S = 10**24


def angle():
    # After removing the denominator, degree <= 7. Evaluate at eight
    # integers and recover the coefficients by rational elimination.
    A = F(19, 5)

    def poly(x):
        B = F(9, 10) * x / (1 + x)
        q2 = (F(9, 10) - B) / F(889, 100)
        t = F(3, 10) + B / 5
        U = t * A * A / 5
        D = A + B
        e = (
            B * B
            - U
            + t / (1 - t) * D * D * q2
            + (A * B + U) ** 2 / (16 * D)
            + U * U / (2 * D)
        )
        return -e * D * (1 - t) * (1 + x) ** 7

    mat = [[F(i) ** j for j in range(8)] + [poly(F(i))] for i in range(8)]
    for j in range(8):
        pivot = mat[j][j]
        mat[j] = [x / pivot for x in mat[j]]
        for i in range(8):
            if i != j:
                mat[i] = [x - y * mat[i][j] for x, y in zip(mat[i], mat[j])]
    vals = [row[-1] * 1000 // 1 for row in mat]
    if vals != [342, 2678, 7130, 8426, 4286, 636, 139, 157]:
        raise ArithmeticError(vals)
    print("angular polynomial lower bounds (thousandths)", vals)


def mass(l, i, j):
    lo = hi = S
    a = b = c = 0
    for n in range(1001):
        if n < i:
            a += hi
        elif n < j:
            b += lo
        else:
            c += lo
        x = l * (n + 2) * (n + 3) * 2
        y = P * (n + 1) * (2 * n + 7)
        lo = lo * x // y
        hi = (hi * x + y - 1) // y
    return 32 * c >= 180 * a and 160 * c + 72 * b >= 1575 * a


def test(l, h, i, j, first, delete):
    r = 0
    prev_x = prev_y = 1
    theta = P if delete else h
    J = -1
    for n in range(1501):
        alpha = 38 if n < i else 20 if n < j else 32
        lam = 9 if n < i else 0 if n < j else -32
        if first:
            x, y = 40 * (n + 2) - alpha, 40 * (n + 2)
            cx = n * (2 * n + 5) * prev_x
            cy = 2 * (n + 2) * prev_y
            z = n + 3
        else:
            x, y = 40 * (n + 2) + lam, 20 * (2 * n + 5)
            cx = n * prev_x
            cy = 40 * (n + 1)
            z = n + 2
        p = l if r < 0 else h
        R = (cx * r * P * P * y + cy * p * S * (x * P - y * theta)) // (cy * p * P * z * x)
        prev_x, prev_y = x, y
        if R <= -S:
            if not delete or J >= 0:
                return None
            J = n
            r = S
            continue
        if n >= j and (
            not delete
            and R > 0
            and x * P > y * h
            or delete
            and J >= 0
            and R * (n + 1) > S
            and n * (P - h) >= 6 * h
        ):
            return J, n
        r = (R * S) // (S + R)
    return None


def cert(a, b, i, j):
    l = a * a
    h = b * b
    return (
        mass(l, i, j),
        *[
            test(l, h, i, j, first, delete)
            for first in (False, True)
            for delete in (False, True)
        ],
    )


if __name__ == "__main__":
    angle()
    a = 980500
    for b, i, j in [
        (985000, 5, 46),
        (987000, 5, 64),
        (988000, 5, 68),
        (989000, 6, 74),
        (990000, 8, 80),
        (991000, 11, 74),
        (991500, 10, 92),
        (992000, 12, 96),
        (992250, 12, 102),
        (992500, 13, 106),
        (992700, 14, 108),
        (992900, 14, 114),
        (993000, 14, 116),
        (993100, 14, 126),
    ]:
        result = cert(a, b, i, j)
        print(a, b, i, j, *result)
        if not all(result):
            raise ValueError((a, b, i, j))
        a = b
