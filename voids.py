"""Independent vertical-interval sweep for the unweighted void probability.
Integrates one of the two twist coordinates exactly up to roundoff.
"""

import numpy as np
from math import exp


def height(x, t):
    # Fixed bisection rather than the Newton solves in crossings.py.
    lo, hi = np.full_like(x, 0.25), np.full_like(x, 0.45)
    for _ in range(48):
        m = (lo + hi) * 0.5
        right = (x * x + m * m) ** 0.75 + ((x - 1) ** 2 + m * m) ** 0.75 - 1 > t
        hi = np.where(right, m, hi)
        lo = np.where(right, lo, m)
    return (lo + hi) * 0.5


def sweep(n, width, grid):
    assert n % 4 == 0 and grid % 128 == 0 and n >= 16
    shift = (np.arange(grid) + 0.5) / grid
    sums = np.zeros(3)
    delta = width / (2 * n * n)
    for batch in np.split(shift, grid // 128):
        x = (np.arange(n // 4, 3 * n // 4)[None, :] + batch[:, None]) / n
        lo = n * height(x, -delta)
        hi = n * height(x, delta)
        assert np.all((hi > lo) & (hi - lo < 1))
        a, b = lo % 1, hi % 1
        initial = (a > b).sum(axis=1, keepdims=True)
        edge = np.concatenate((a, b), axis=1)
        order = np.argsort(edge, axis=1)
        steps = np.where(order < n // 2, 1, -1)
        count = np.cumsum(steps, axis=1) + initial
        assert np.all(count >= 0)
        points = np.take_along_axis(edge, order, axis=1)
        length = np.diff(points, axis=1, append=points[:, :1] + 1)
        assert np.allclose((count * length).sum(axis=1), (hi - lo).sum(axis=1))
        for j, fun in enumerate((count == 0, count, count * (count - 1))):
            sums[j] += np.sum(length * fun)
    return sums / grid


if __name__ == "__main__":
    for w in (1, 3):
        mu = 0.35760510949524366 * w
        print("Poisson comparison: void, mean, factorial second", exp(-mu), mu, mu * mu)
        for n in (16, 32, 64, 128, 256):
            print("grid", n, sweep(n, w, 2048), sweep(n, w, 4096))
