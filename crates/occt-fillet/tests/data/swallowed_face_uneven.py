"""The uneven lid of tests/swallowed_face.rs, by quadrature.

Over a point of the plan at a depth d inside the plate's outline the round's surface is the lowest of
the balls': their centres are at the depth r all along the outline, at the height where they touch
the hollow round. What goes is what is between that and the old underside. (With x = 0 this gives
the closed form of swallowed_face_exact.py.)
"""
import sys

import numpy as np

R, r, out = 0.75, 0.4, 0.8
gx, gw = np.polynomial.legendre.leggauss(12)


def outside(p, x, a, b, c):
    """How far points are outside the rounded rectangle about (x, 0)."""
    dx, dy = np.abs(p[0] - x) - a, np.abs(p[1]) - b
    away = np.hypot(np.maximum(dx, 0), np.maximum(dy, 0))
    return away + np.minimum(np.maximum(dx, dy), 0) - c


def outline(s):
    """The plate's outline by its length, a quarter after another from (8, 0): point and normal."""
    s = np.mod(s, L)
    p, n = np.empty((2,) + s.shape), np.empty((2,) + s.shape)
    q = np.pi * 3 / 2
    ends = np.cumsum([3, q, 10, q, 6, q, 10, q, 3])
    start = 0.0
    corner = {1: (5, 3, 0), 3: (-5, 3, 1), 5: (-5, -3, 2), 7: (5, -3, 3)}
    line = {0: (8, 0, 0, 1), 2: (5, 6, -1, 0), 4: (-8, 3, 0, -1), 6: (-5, -6, 1, 0), 8: (8, -3, 0, 1)}
    for k, end in enumerate(ends):
        m = (s >= start) & (s <= end)
        t = s[m] - start
        if k in corner:
            x, y, turn = corner[k]
            f = t / 3 + turn * np.pi / 2
            n[0][m], n[1][m] = np.cos(f), np.sin(f)
            p[0][m], p[1][m] = x + 3 * np.cos(f), y + 3 * np.sin(f)
        else:
            x, y, dx, dy = line[k]
            p[0][m], p[1][m] = x + dx * t, y + dy * t
            n[0][m], n[1][m] = dy, -dx
        start = end
    return p, n


L = 32 + 6 * np.pi


def volume(x, cells):
    post = (x, 5 - x, 3 - x, 3 - out)

    def ball(s):
        p, n = outline(s)
        c = p - r * n
        e = outside(c, *post)
        # also how far from the post the ball touches the hollow round
        return c, -R + np.sqrt((R + r) ** 2 - (e - R) ** 2), R + R * (e - R) / (R + r)

    def over(s, f):
        """The plan's point at the depth r (1 - cos f), the lowest ball's height there, and how
        far the point is outside where that ball touches."""
        p, n = outline(s)
        p = p - r * (1 - np.cos(f)) * n

        def low(t):
            c, z, _ = ball(t)
            w2 = r * r - (p[0] - c[0]) ** 2 - (p[1] - c[1]) ** 2
            return np.where(w2 >= 0, z - np.sqrt(np.maximum(w2, 0)), z - 10 * w2)

        lo, hi = s - 0.12, s + 0.12
        g = 0.5 * (np.sqrt(5) - 1)
        for _ in range(45):
            u, v = hi - g * (hi - lo), lo + g * (hi - lo)
            left = low(u) < low(v)
            hi, lo = np.where(left, v, hi), np.where(left, lo, u)
        t = 0.5 * (lo + hi)
        e = outside(p, *post)
        return e, low(t), e - ball(t)[2]

    total = 0.0
    # pieces between the places where the plate's outline changes, each in cells
    q = np.pi * 3 / 2
    marks = np.concatenate([[0], np.cumsum([3, q, 10, q, 6, q, 10, q, 3])])
    for k, (a, b) in enumerate(zip(marks[:-1], marks[1:])):
        h = (b - a) / cells
        s = (a + h * (np.arange(cells)[:, None] + 0.5 + 0.5 * gx)).ravel()
        ws = np.tile(0.5 * h * gw, cells)
        near, far = np.zeros_like(s) + 0.1, np.zeros_like(s) + np.pi / 2
        for _ in range(45):
            m = 0.5 * (near + far)
            short = over(s, m)[2] > 0
            near, far = np.where(short, m, near), np.where(short, far, m)
        last = 0.5 * (near + far)
        # the old underside bends down on the way
        p, n = outline(s)
        near, far = np.zeros_like(s), last
        for _ in range(45):
            m = 0.5 * (near + far)
            flat = outside(p - r * (1 - np.cos(m)) * n, *post) > R
            near, far = np.where(flat, m, near), np.where(flat, far, m)
        bend = 0.5 * (near + far)
        for (f0, f1), xi, wi in ((ab, *g) for ab in ((0 * s, bend), (bend, last)) for g in zip(gx, gw)):
            f = f0 + (f1 - f0) * 0.5 * (1 + xi)
            d = r * (1 - np.cos(f))
            e, new, _ = over(s, f)
            old = np.where(e < R, -R + np.sqrt(np.maximum(R * R - (R - np.minimum(e, R)) ** 2, 0)), 0.0)
            around = 1 - d / 3 if k % 2 == 1 else 1.0
            total += wi * np.sum(0.5 * (f1 - f0) * ws * r * np.sin(f) * around * (new - old))
    return total


for x in (0.0, 0.1):
    print(x, *(f"{volume(x, n):.9f}" for n in (int(a) for a in sys.argv[1:] or ("20", "40"))))
