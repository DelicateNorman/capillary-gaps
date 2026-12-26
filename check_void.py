"""Enclose the twist-averaged void for N=16 and width 3."""

from fractions import Fraction as Q
from flint import arb as A, ctx
from density import F

ctx.prec = 110
n = 16
m = 8192
scale = 2**37


def end(x, t):
    # x and t are exactly representable dyadic rationals.
    y = 0.35
    for _ in range(8):
        r = [(x - i) ** 2 + y * y for i in (0, 1)]
        y -= (sum(v**0.75 for v in r) - 1 - t) / (
            1.5 * y * sum(v ** (-0.25) for v in r)
        )
    k = round(scale * n * y)
    a = A(x)
    assert F(a, A(k - 1) / (scale * n)) < t < F(a, A(k + 1) / (scale * n))
    return k


def free(arcs):
    pieces = []
    for lo, hi in arcs:
        q = lo // scale
        a, b = lo - q * scale, hi - q * scale
        assert 2 < b - a < scale - 2
        pieces.append((a, min(b, scale)))
        if b > scale:
            pieces.append((0, b - scale))
    last = covered = 0
    for a, b in sorted(pieces):
        covered += max(0, b - max(a, last))
        last = max(last, b)
    return scale - covered


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    t = 3 / (2 * n * n)
    assert F(A(1) / 4, A(3) / 10) < -t and F(A(1) / 2, A(2) / 5) > t
    sm = 0
    for j in range(m):
        X = [(a + (j + 0.5) / m) / n for a in range(n // 4, 3 * n // 4)]
        arcs = [(end(x, -t), end(x, t)) for x in X]
        sm += free(arcs)
    center = Q(sm, m * scale)
    err = Q(n, 4 * m) + Q(n, scale)
    print("rational midpoint and error", center, err)
    print("enclosure approximately", float(center - err), float(center + err))
    assert Q(2865, 10000) < center - err < center + err < Q(2876, 10000)
