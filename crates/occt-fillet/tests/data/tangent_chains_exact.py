"""What the round of radius R takes off the part of `round_along_a_spline_wall` (tests/tangent_chains.rs), by quadrature.

The top is a profile z = Z(x) swept across, the wall a plan curve y = Y(x) swept up, so the ball's centre is explicit: it
lies on the profile moved in by R and on the plan curve moved in by R. In each plane x = const the round is the points of
the ball's arcs with that x; the area between them and the part's own outline is integrated over x."""
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import brentq
from scipy.integrate import quad

R, H = 0.5, 0.5 ** 0.5
F = (10 + 5 * H, 11 - 5 * H)
XB = F[0] + 4 * H + (8 + 4 * H - F[1])
P = np.array([[0.0, 9.0], [3.0, 9.0], [9.0, 11.0], [20.0, 9.0], [27.0, 4.0], [30.0, 4.0]])
C = BSpline([0, 0, 0, 0, 0.2, 0.3, 1, 1, 1, 1], P, 3)
D, KNOTS = C.derivative(), [0.0, 0.2, 0.3, 1.0]


def top(x):
    """Z and the slope's angle."""
    if x < 10: return 6.0, 0.0
    if x < F[0]: return 11 - np.sqrt(25 - (x - 10) ** 2), np.arcsin((x - 10) / 5)
    if x < XB - 4 * H: return F[1] + x - F[0], np.pi / 4
    if x < XB: return 8 + np.sqrt(16 - (XB - x) ** 2), np.arcsin((XB - x) / 4)
    return 12.0, 0.0


def solve(f, a, b):
    fa, fb = f(a), f(b)
    return a if fa == 0 or fa > 0 else b if fb <= 0 else brentq(f, a, b, xtol=1e-15, rtol=1e-15)


def ball(u):
    """The centre and the two contact directions where the wall is touched at parameter u."""
    (x, y), (dx, dy) = C(u), D(u)
    l = np.hypot(dx, dy); nw = np.array([-dy / l, dx / l, 0.0])
    cx = x - R * nw[0]
    # the profile's point whose normal passes cx
    q = lambda s: s + R * np.sin(top(s)[1]) - cx
    s = solve(q, cx - R, cx + R) if 0 <= cx <= 30 else cx
    z, a = top(s)
    return np.array([cx, y - R * nw[1], z - R * np.cos(a)]), np.array([-np.sin(a), 0.0, np.cos(a)]), nw


def point(u, k):
    c, nt, nw = ball(u)
    w = np.arccos(np.clip(nt @ nw, -1, 1))
    return c + R * (np.sin((1 - k) * w) * nw + np.sin(k * w) * nt) / np.sin(w)


GK, GW = np.polynomial.legendre.leggauss(24)


def area(x):
    """Between the wall's line and the round, up from the wall's contact to the top's."""
    uw = solve(lambda u: C(u)[0] - x, 0.0, 1.0)
    y0 = C(uw)[1]
    pts = lambda k: point(solve(lambda u: point(u, k)[0] - x, 0.0, 1.0), k)
    # z(k) by its Chebyshev interpolant, whose derivative the integral needs
    n = 24; ch = np.polynomial.chebyshev
    kk = 0.5 - 0.5 * np.cos(np.pi * (np.arange(n) + 0.5) / n)
    q = np.array([pts(k) for k in kk])
    zc, yc = (ch.Chebyshev.fit(kk, q[:, i], n - 1, domain=[0, 1]) for i in (2, 1))
    k = 0.5 + 0.5 * GK
    return 0.5 * np.sum(GW * (y0 - yc(k)) * zc.deriv()(k))


if __name__ == "__main__":
    # break where the outline or the ball's path is less smooth
    br = sorted({0.0, 30.0, 10.0, F[0], XB - 4 * H, XB, *(C(k)[0] for k in KNOTS)})
    cuts = sorted({b + d for b in br for d in (-0.5, -0.36, -0.2, 0, 0.2, 0.36, 0.5) if 0 <= b + d <= 30})
    tot = 0.0
    for a, b in zip(cuts, cuts[1:]):
        g, w = np.polynomial.legendre.leggauss(6 if b - a < 1 else 12)
        tot += 0.5 * (b - a) * sum(wi * area(0.5 * (a + b) + 0.5 * (b - a) * gi) for gi, wi in zip(g, w))
    print("both sides: %.7f" % (2 * tot))
