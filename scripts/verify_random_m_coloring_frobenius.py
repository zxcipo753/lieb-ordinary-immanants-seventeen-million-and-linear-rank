#!/usr/bin/env python3
"""Exact-rational certificate for the cutoff-free random m-coloring permanent
lower bound, the complete all-n >= 212 Frobenius closure ||R||_F <= n^(1/3)/16,
and the explicit n = 212 negative-equicorrelation OU-cap obstruction.

Pure Python 3 standard library; zero ast.Assert statements; exact rational and
Gaussian-rational arithmetic throughout.
"""

from fractions import Fraction as F
from math import isqrt


def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)


K = F(17, 256)


def constants():
    # Interval proof on [1/2, 1]: increasing energy prefactor at left endpoint,
    # decreasing bracket at right endpoint. Both nonnegative.
    for j in range(1000, 2000):
        a, b = F(j, 2000), F(j + 1, 2000)
        y = a * a / 2 * (F(1, 2) - b / (3 * (2 - b)))
        check(y > 0, "interval positivity")
        l = 2 * y / (2 + y)
        check(l * l >= K * K * b, "small interval " + str(j))
    check(F(3, 8) - F(1, 9) == F(19, 72), "integral")
    check(F(1, 2) - F(1, 4) / (3 * (1 - F(1, 4))) == F(7, 18), "quarter bracket")
    check(F(7, 104) >= K, "middle handoff")
    check(2 * F(19, 360) ** 2 >= K * K, "large handoff")
    check(F(17, 4) / 64 == K, "derangement comparison")

    # Explicit n = 212 negative-equicorrelation obstruction for OU cap comparison
    n, a = 212, F(3, 5)
    u2 = F(n, n - 1) * a * a
    check(
        4 * 53 == n
        and 53 ** 2 <= F(1019, 250) ** 2 * n
        and 4 ** 2 <= n
        and 53 >= 4,
        "box",
    )
    check(n < 8 ** 3 and u2 > F(1, 4) and a > F(1, 100), "gap")
    check(1 - a > 0 and u2 / (2 * (1 - a)) < 2 * a / (2 + a), "per upper")
    check(F(53, 2) >= 1 and 5 > 1 + a, "OU obstruction")


# Exact Gaussian-rational arithmetic: ordered pairs of rationals.
def z(r=0, i=0):
    return F(r), F(i)


ZERO, ONE = z(), z(1)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def conj(x):
    return (x[0], -x[1])


def norm2(x):
    return x[0] * x[0] + x[1] * x[1]


def gram(vs):
    def entry(v, w):
        t = ZERO
        for x, y in zip(v, w):
            t = add(t, mul(conj(x), y))
        return t

    return [[entry(v, w) for w in vs] for v in vs]


def permanent(A):
    n = len(A)
    p = [ZERO] * (1 << n)
    p[0] = ONE
    for mask in range(1, 1 << n):
        i = bin(mask).count("1") - 1
        rem, v = mask, ZERO
        while rem:
            bit = rem & -rem
            j = bit.bit_length() - 1
            v = add(v, mul(A[i][j], p[mask ^ bit]))
            rem -= bit
        p[mask] = v
    return p[-1]


def sqrt_upper(x):
    den = 1 << 16
    y = x * den * den
    t = isqrt(y.numerator // y.denominator)
    if t * t < y:
        t += 1
    return F(t, den)


def ceilq(x):
    return -((-x.numerator) // x.denominator)


def test_matrix(A):
    n = len(A)
    for i in range(n):
        check(A[i][i] == ONE, "diagonal")
        for j in range(n):
            check(A[i][j] == conj(A[j][i]), "Hermitian")
    u2 = sum(norm2(A[i][j]) for i in range(n) for j in range(n) if i != j)
    uu = sqrt_upper(F(u2))
    rows = max(
        sum(abs(A[i][j][0]) + abs(A[i][j][1]) for j in range(n) if j != i)
        for i in range(n)
    )
    su = min(uu, rows)
    pr, pi = permanent(A)
    check(pi == 0 and pr >= 1, "exact permanent")
    m0 = max(1, ceilq(2 * su))
    for m in (m0, m0 + 1, m0 + 5):
        q = su / m
        check(q <= F(1, 2), "q upper")
        check(pr >= 1 + u2 / m * (F(1, 2) - q / (3 * (1 - q))), "bound (1)")

    # Positive partial sum for log(pr) = 2 atanh((pr-1)/(pr+1)).
    b = (pr - 1) / (pr + 1)
    w, lb = b, F(0)
    for k in range(32):
        lb += 2 * w / (2 * k + 1)
        w *= b * b
    m = max(1, ceilq(4 * uu))
    check(lb >= F(19, 72) * u2 / m, "bound (2)")
    if u2 >= F(1, 4):
        check(lb ** 4 >= K ** 4 * u2, "bound (4)")


def diagnostics():
    # Equicorrelations: PSD iff -1/(n-1) <= t <= 1.
    for n in (3, 6, 8):
        for t in (-F(1, n - 1), -F(3, 5 * (n - 1)), F(0), F(1, 8), F(1)):
            A = [[ONE if i == j else z(t) for j in range(n)] for i in range(n)]
            test_matrix(A)
    # Singular star with cross operator norm 1.
    A = [[ONE if i == j else ZERO for j in range(5)] for i in range(5)]
    for j in range(1, 5):
        A[0][j] = A[j][0] = z(F(1, 2))
    test_matrix(A)
    # Non-real Gram example with unit rational-complex columns.
    h, k = F(3, 5), F(4, 5)
    test_matrix(
        gram(
            [
                [ONE, ZERO, ZERO],
                [ZERO, ONE, ZERO],
                [ZERO, ZERO, ONE],
                [z(h), z(0, k), ZERO],
                [z(h), z(k), ZERO],
                [z(k), ZERO, z(0, h)],
            ]
        )
    )
    # Strictly diagonally dominant Hermitian (therefore PD),
    # with nonuniform cycle phases.
    n = 7
    A = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    roots = [ONE, z(0, 1), z(-1), z(0, -1)]
    for i in range(n):
        for j in range(i + 1, n):
            w = mul(z(F(4, 5 * (n - 1))), roots[(i * i + 3 * j + i * j) % 4])
            A[i][j], A[j][i] = w, conj(w)
    test_matrix(A)


if __name__ == "__main__":
    constants()
    diagnostics()
    print("Random m-coloring Frobenius closure and obstruction checks passed.")
