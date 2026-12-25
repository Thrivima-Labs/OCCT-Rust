# Exact change of volume and area of the rounds R 2 on the four edges where a bar's roof meets a
# hub, x^2 + y^2 = 20^2. The bar runs along x between the walls y = -9 and y = 9; its roof is the
# plane z = 10 for y < 0 and falls away at 8 degrees for y > 0, so the two rounds on one side of the
# hub cross at 8 degrees over the sharp crease. B, on the flat, is a torus; A, on the slope, is the
# canal surface of a ball of closed-form centre. Both end flush with the walls.
#
# The flux integrals are taken about O = (0, 0, 10), on the crease: neither roof plane counts.
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

RH, r, Z0, YW, G = 20.0, 2.0, 10.0, 9.0, np.radians(8.0)
RB, T = RH + r, np.tan(G)
N = np.array([0.0, np.sin(G), np.cos(G)])
O = np.array([0.0, 0.0, Z0])

def quad(f, a, b, n):
    x, w = leggauss(n)
    return sum(0.5 * (b - a) * wi * f(a + 0.5 * (xi + 1) * (b - a)) for xi, wi in zip(x, w))

def A(cy, s):
    """The round on the slope: s = 0 on the hub, 1 on the slope. Its point and ball centre."""
    c = np.array([np.sqrt(RB**2 - cy * cy), cy, Z0 - T * cy + r / np.cos(G)])
    a, b = np.array([-c[0], -c[1], 0.0]) / RB, -N
    om = np.arccos(a @ b)
    return c + r * (np.sin((1 - s) * om) * a + np.sin(s * om) * b) / np.sin(om), c

def B(th, al):
    """The round on the flat: al = 0 on the hub, pi/2 on the flat."""
    e = np.array([np.cos(th), np.sin(th), 0.0])
    c = RB * e + np.array([0.0, 0.0, Z0 + r])
    return c - r * (np.cos(al) * e + np.sin(al) * np.array([0.0, 0.0, 1.0])), c

def crossing(s):
    """cy on A where it goes under B's round, coming from the wall."""
    f = lambda cy: np.hypot(np.hypot(*A(cy, s)[0][:2]) - RB, A(cy, s)[0][2] - Z0 - r) - r
    if s == 0.0:
        return r * (1 / np.cos(G) - 1) / T
    x = np.linspace(3.0, -3.0, 6001)
    v = [f(q) for q in x]
    k = next(i for i in range(6000) if v[i] * v[i + 1] <= 0)
    return brentq(f, x[k + 1], x[k], xtol=1e-15)

def b_coords(p):
    th = np.arctan2(p[1], p[0])
    return th, np.arctan2(Z0 + r - p[2], RB - np.hypot(p[0], p[1]))

def patch(S, lo, hi, a, b, n):
    """Area and flux of S(u, t) for t in [a, b], u in [lo(t), hi(t)]; the normal is to the ball."""
    x, w = leggauss(n)
    h, area, flux = 1e-5, 0.0, 0.0
    for xi, wi in zip(x, w):
        t = a + 0.5 * (xi + 1) * (b - a)
        l, m = lo(t), hi(t)
        for xj, wj in zip(x, w):
            u = l + 0.5 * (xj + 1) * (m - l)
            d = np.cross(S(u + h, t)[0] - S(u - h, t)[0], S(u, t + h)[0] - S(u, t - h)[0]) / (4 * h * h)
            q = 0.25 * wi * wj * (b - a) * (m - l) * np.linalg.norm(d)
            p, c = S(u, t)
            area, flux = area + q, flux + q * ((p - O) @ (c - p)) / r
    return area, flux

def wall_a(s):
    return brentq(lambda cy: A(cy, s)[0][1] - YW, 5.0, 14.0, xtol=1e-15)

def rounds(n):
    f1 = A(crossing(1.0), 1.0)[0]
    al1 = b_coords(f1)[1]
    assert al1 < np.pi / 2  # A reaches its plane first, which then bounds B up to the crease
    a_area, a_flux = patch(A, crossing, wall_a, 0.0, 1.0, n)
    b_wall = lambda al: -np.arcsin(YW / (RB - r * np.cos(al)))
    at = lambda s: b_coords(A(crossing(s), s)[0])
    def b_end(al):
        if al < al1:
            return at(brentq(lambda s: at(s)[1] - al, 0.0, 1.0, xtol=1e-15))[0]
        return brentq(lambda th: (B(th, al)[0] - O) @ N, -0.5, 0.2, xtol=1e-15)
    b1 = patch(B, b_wall, b_end, 0.0, al1, n)
    # Towards the flat the slope's plane cuts B along a curve with a square root in al.
    sq = lambda f: (lambda q: f(np.pi / 2 - q * q))
    q1 = np.sqrt(np.pi / 2 - al1)
    x, w = leggauss(n)
    b2 = np.zeros(2)
    for xi, wi in zip(x, w):
        q = 0.5 * q1 * (xi + 1)
        al = np.pi / 2 - q * q
        l, m = b_wall(al), b_end(al)
        ring = r * (RB - r * np.cos(al))
        flux = quad(lambda th: ((B(th, al)[0] - O) @ (B(th, al)[1] - B(th, al)[0])) / r, l, m, n)
        b2 += 0.5 * q1 * wi * 2 * q * ring * np.array([m - l, flux])
    xa = lambda y: np.sqrt(RB**2 - (y + r * np.sin(G))**2)
    def xb(y):
        rho = RB - np.sqrt(r * r - (r + T * y)**2)
        return np.sqrt(rho * rho - y * y)
    tri = quad(lambda q: 2 * q * (xb(-q * q) - xa(-q * q)), 0.0, np.sqrt(-f1[1]), n) / np.cos(G)
    slope = quad(lambda y: xa(y) - np.sqrt(RH**2 - y * y), 0.0, YW, n) / np.cos(G)
    flat = quad(lambda p: p * np.arcsin(YW / p), RH, RB, n)
    tw, th0 = np.arcsin(YW / RH), np.arcsin(crossing(0.0) / RB)
    hub = RH * (r * (tw + 0.0) + quad(lambda t: r + T * RH * np.sin(t), 0.0, th0, n)
                + quad(lambda t: r / np.cos(G) - T * r * np.sin(t), th0, tw, n))
    h = 1e-5
    wa = quad(lambda s: (A(wall_a(s), s)[0][2] - Z0 + T * YW)
              * (A(wall_a(s + h), s + h)[0][0] - A(wall_a(s - h), s - h)[0][0]) / (2 * h), 0.0, 1.0, n)
    xw = lambda al: np.sqrt((RB - r * np.cos(al))**2 - YW**2)
    wb = quad(lambda al: r * (1 - np.sin(al)) * r * np.sin(al) * (RB - r * np.cos(al)) / xw(al), 0.0, np.pi / 2, n)
    da = a_area + b1[0] + b2[0] + wa + wb + tri - slope - flat - hub
    dv = (a_flux + b1[1] + b2[1] + YW * (wa + wb) - RH * hub) / 3
    return 2 * dv, 2 * da

for n in (12, 24, 40):
    print("n = %d  dV = %.9f  dA = %.9f" % ((n,) + rounds(n)))
