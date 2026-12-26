"""Enclose the capillary density with interval curvature and midpoint quadrature."""

from flint import arb as A, ctx

ctx.prec = 130


def F(x, y):
    return sum(((x - i) ** 2 + y * y).root(4) ** 3 for i in (0, 1)) - 1


def height(x):
    # Float iteration provides guesses only.
    u = float(x)
    y = 0.35
    for _ in range(8):
        r = [(u - i) ** 2 + y * y for i in (0, 1)]
        y -= (sum(a**0.75 for a in r) - 1) / (1.5 * y * sum(a ** (-0.25) for a in r))
    v = A(y)
    e = A(2) ** -42
    assert F(x, v - e) < 0 < F(x, v + e)
    return A(v, e)


def derivatives(x, y):
    terms = [(x - i, (x - i) ** 2 + y * y) for i in (0, 1)]
    c = A(3) / 2
    v = c * sum(y / r.root(4) for _, r in terms)
    assert v > 0
    p = -c * sum(u / r.root(4) for u, r in terms) / v
    pp = (
        -c
        * sum((1 + p * p - (u + y * p) ** 2 / (2 * r)) / r.root(4) for u, r in terms)
        / v
    )
    v1 = A(0)
    v2 = A(0)
    for u, r in terms:
        t = 2 * (u + y * p) / r
        b = 2 * (1 + p * p + y * pp) / r
        v1 += c * (p - y * t / 4) / r.root(4)
        v2 += c * (pp - p * t / 2 + y * (5 * t * t / 16 - b / 4)) / r.root(4)
    assert pp < 0
    return 1 / v, 2 * v1 * v1 / v**3 - v2 / v**2, p


def verify(n):
    h = A(1) / (4 * n)
    left = height(A(1) / 4)
    slope = derivatives(A(1) / 4, left)[2]
    assert slope > A("0.507") and slope < A("0.508")
    print("side height and slope", left, slope)
    total = A(0)
    for j in range(n):
        b = A(1) / 4 + h * (j + 1)
        mid = b - h / 2
        right = height(b)
        q = derivatives(mid, height(mid))[0]
        q2 = derivatives(A(mid, h / 2), left.union(right))[1]
        total += h * (q + A(0, abs(q2) * h * h / 24))
        left = right
    return 2 * total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    lam = verify(4096)
    print("density", lam)
    print("pair correction", A.pi() ** 4 / 24 - 1)
    assert A("0.35760510") < lam < A("0.35760512")
