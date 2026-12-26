"""What a round of radius r adds at the foot of a half post near a plate's rounded rim (tests/tangent_chains.rs), by
quadrature.

The plate's top is z = 0 up to y = 0 and falls off from there on a cylinder of radius R about (y, z) = (0, -R). The post's
axis is x = 0, y = -C, its radius P, and P + r > C: on the way round, the ball's contact goes on to the rim and back.
A column over the plate fills up to where it first meets a ball, so the height is the least over the balls' undersides."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

R, P, r, C = 2.0, 3.0, 1.0, 3.9


def ball(f):
    """The centre seen from the post's axis at the angle f from the y axis, and its contact with the plate."""
    x, y = (P + r) * np.sin(f), (P + r) * np.cos(f) - C
    if y <= 0: return np.array([x, y, r]), np.array([x, y])
    return np.array([x, y, np.sqrt((R + r) ** 2 - y * y) - R]), np.array([x, y * R / (R + r)])


def plate(y):
    return 0.0 if y <= 0 else np.sqrt(R * R - y * y) - R


def height(f, d):
    x, y = (P + d) * np.sin(f), (P + d) * np.cos(f) - C
    def under(a):
        c = ball(a)[0]
        q = r * r - (c[0] - x) ** 2 - (c[1] - y) ** 2
        return c[2] - np.sqrt(q) if q > 0 else c[2] + 10 * (1 - q)
    m = minimize_scalar(under, bounds=(f - 0.2, f + 0.2), method="bounded", options={"xatol": 1e-10})
    return m.fun - plate(y)


def reach(f):
    """How far from the post the contact is on the ray at the angle f."""
    g = lambda a: np.arctan2(ball(a)[1][0], ball(a)[1][1] + C) - f
    a = brentq(g, f - 0.3, f + 0.3, xtol=1e-14)
    return np.hypot(ball(a)[1][0], ball(a)[1][1] + C) - P


if __name__ == "__main__":
    kink = np.arccos(C / (P + r))  # where the contact crosses on to the rim
    # and where rays that start on the plate end on the rim
    cuts = sorted({0.0, kink, *(kink + k * 0.05 for k in (1, 2, 4)), 0.6, np.pi / 2, *(kink * k for k in (0.5, 0.8))})
    G, W = np.polynomial.legendre.leggauss(16)
    tot = 0.0
    for a, b in zip(cuts, cuts[1:]):
        for g, w in zip(G, W):
            f = 0.5 * (a + b) + 0.5 * (b - a) * g
            e = reach(f)
            # d = e (1 - cos t), which takes the root out of the height at the post; and where the plate's edge is
            y0 = C / np.cos(f) - P if np.cos(f) > 1e-3 else np.inf
            ts = [0.0, np.pi / 2] if not 0 < y0 < e else [0.0, np.arccos(1 - y0 / e), np.pi / 2]
            for s, t in zip(ts, ts[1:]):
                for g2, w2 in zip(G, W):
                    u = 0.5 * (s + t) + 0.5 * (t - s) * g2
                    d = e * (1 - np.cos(u))
                    tot += w * w2 * 0.25 * (b - a) * (t - s) * height(f, d) * (P + d) * e * np.sin(u)
    print("the whole half: %.8f" % (2 * tot))
