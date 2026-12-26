"""Deterministic check by intersecting two detuning curves.
This is numerical evidence only, using numpy and scipy.
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def surface(x, t):
    y = 0.36
    for _ in range(6):
        a, b = x * x + y * y, (1 - x) ** 2 + y * y
        y -= (a**0.75 + b**0.75 - 1 - t) / (1.5 * y * (a ** (-0.25) + b ** (-0.25)))
    a, b = x * x + y * y, (1 - x) ** 2 + y * y
    f, g = a ** (-0.25), b ** (-0.25)
    v = y * (f + g)
    s = -(x * f + (x - 1) * g) / v
    curvature = (
        f * (1 + s * s - (x + y * s) ** 2 / (2 * a))
        + g * (1 + s * s - (x - 1 + y * s) ** 2 / (2 * b))
    ) / v
    return y, s, 1 / (1.5 * v), curvature


def weight(x):
    _, s, j, k = surface(x, 0)
    u = 4 * np.abs(s)
    # PDF of a sum of four uniforms on [-1/8,1/8].
    density = (
        np.where(u >= 1, np.maximum(0, 2 - u) ** 3, (2 - u) ** 3 - 4 * (1 - u) ** 3)
        * 2
        / 3
    )
    return np.sqrt(k * density) / j


def baseline():
    return quad(
        lambda x: float(weight(x)) * surface(x, 0)[2],
        0.25,
        0.75,
        epsabs=1e-11,
        epsrel=1e-11,
        limit=300,
    )[0]


def intersections(n, order):
    # Ordered pairs, counting only a>0 then doubling by reversal.
    z, w = roots_legendre(order)
    # On this band both heights are in (.3,.4), so |b|<=n/2 more than suffices.
    h, m = np.meshgrid(np.arange(1, n // 2) / n, np.arange(-n // 2, n // 2 + 1) / n)
    h, m = h.ravel(), m.ravel()
    avg = 0.0
    for v, t in zip(z / (2 * n * n), w / 2):
        for u, d in zip(z / (2 * n * n), w / 2):
            maxdiff = surface(0.25 + h, v)[0] - surface(0.25, u)[0]
            mindiff = surface(0.75, v)[0] - surface(0.75 - h, u)[0]
            ok = (m > mindiff) & (m < maxdiff)
            shift, val = h[ok], m[ok]
            x = (1 - shift) / 2
            for _ in range(6):
                y2, s2, _, _ = surface(x + shift, v)
                y1, s1, _, _ = surface(x, u)
                x -= (y2 - y1 - val) / (s2 - s1)
            y2, s2, j2, _ = surface(x + shift, v)
            y1, s1, j1, _ = surface(x, u)
            assert np.max(abs(y2 - y1 - val)) < 1e-12
            assert np.min(x) > 0.25 - 1e-9 and np.max(x + shift) < 0.75 + 1e-9
            assert np.all(s1 > s2)
            total = np.sum(weight(x) * weight(x + shift) * j1 * j2 / (s1 - s2))
            avg += t * d * 2 * total / n**2
    return avg


if __name__ == "__main__":
    base = baseline() ** 2
    print("limiting weighted pair mean", base)
    for n in (32, 64, 128, 256, 512):
        approx = n * (intersections(n, 2) - base)
        print("n and rescaled excess", n, approx)
        if n == 64:
            print("at order 5", n * (intersections(n, 5) - base))
    assert abs(approx - (np.pi**4 / 24 - 1)) < 0.02
