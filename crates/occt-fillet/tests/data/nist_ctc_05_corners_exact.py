# Exact changes of volume and area that the hub roots of NIST CTC-05 make (R 6.35), where rounds
# meet over sharp corners. Independent of the kernel: every round is its ball's closed-form envelope,
# trimmed at crossings found by root finding, and integrated by Gauss-Legendre quadrature.
#
#   top    the four hub/crown edges and the two hub/flat arcs, ending flush with the bar's walls;
#   lower  the four upright hub/wall edges and the foot on the flange, the bar ending at x = 10.375 in;
#   all    both together: the crown rounds and the upright rounds cross over the bar's top edges.
#
# One quadrant is integrated (x, y > 0); the part has four alike.
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad as adaptive
from scipy.optimize import brentq

IN = 25.4
RH, RC, ZC, r = 6 * IN, 8 * IN, -5.75 * IN, 0.25 * IN   # hub, crown and its axis, rounds
YW, ZF, FT, XE = 2.75 * IN, 2.15 * IN, IN, 10.375 * IN  # wall, flat, flange top, bar end
O = np.array([0.0, 0.0, ZC])   # on the hub's and the crown's axis
RB, ZB = RH + r, ZF + r        # the flat's round is a torus: tube centre radius and height
YC = np.sqrt(RC**2 - (ZF - ZC)**2)   # the crease between crown and flat

def gauss(f, a, b, n):
    x, w = leggauss(n)
    return sum(0.5 * (b - a) * wi * f(a + 0.5 * (xi + 1) * (b - a)) for xi, wi in zip(x, w))

def slope(f, x, h=1e-5):
    return (f(x + h) - f(x - h)) / (2 * h)

def crown_z(y):
    return np.sqrt(RC**2 - y * y) + ZC

def A(cy, s):
    """Crown round: a ball on the hub (s = 0) and the crown (s = 1). Its point and centre."""
    c = np.array([np.sqrt(RB**2 - cy * cy), cy, np.sqrt((RC + r)**2 - cy * cy) + ZC])
    k = RC / (RC + r)
    a = (np.array([c[0] * RH / RB, c[1] * RH / RB, c[2]]) - c) / r
    b = (np.array([c[0], c[1] * k, ZC + (c[2] - ZC) * k]) - c) / r
    om = np.arccos(np.clip(a @ b, -1, 1))
    return c + r * (np.sin((1 - s) * om) * a + np.sin(s * om) * b) / np.sin(om), c

def B(th, al):
    """The flat's round: al = 0 on the hub, pi/2 on the flat."""
    e = np.array([np.cos(th), np.sin(th), 0.0])
    c = RB * e + np.array([0.0, 0.0, ZB])
    return c - r * (np.cos(al) * e + np.sin(al) * np.array([0.0, 0.0, 1.0])), c

def on_b(p):
    return np.arctan2(p[1], p[0]), np.arctan2(ZB - p[2], RB - np.hypot(p[0], p[1]))

def crease_end(s):
    """cy on A where it goes under B, coming from the wall."""
    f = lambda cy: np.hypot(np.hypot(*A(cy, s)[0][:2]) - RB, A(cy, s)[0][2] - ZB) - r
    if s < 1e-12:   # the balls are one there
        return np.sqrt((RC + r)**2 - (ZB - ZC)**2)
    x = np.arange(45.0, 20.0, -0.02)
    v = [f(q) for q in x]
    k = next(i for i in range(len(x) - 1) if v[i] * v[i + 1] <= 0)
    return brentq(f, x[k + 1], x[k], xtol=1e-14)

def wall_end(s):
    return brentq(lambda cy: A(cy, s)[0][1] - YW, 0.0, 90.0, xtol=1e-14)

def sheet(lo, hi, s0, s1, n, weigh):
    """Integrate weigh(point, centre, area normal) over A between cy = lo(s) and hi(s)."""
    x, w = leggauss(n)
    h, out = 1e-5, 0.0
    for xi, wi in zip(x, w):
        s = s0 + 0.5 * (xi + 1) * (s1 - s0)
        l, m = lo(s), hi(s)
        for xj, wj in zip(x, w):
            cy = l + 0.5 * (xj + 1) * (m - l)
            N = np.cross(A(cy + h, s)[0] - A(cy - h, s)[0], A(cy, s + h)[0] - A(cy, s - h)[0]) / (4 * h * h)
            p, c = A(cy, s)
            out = out + 0.25 * wi * wj * (s1 - s0) * (m - l) * weigh(p, c, N)
    return out

def top(n):
    flux = lambda p, c, N: np.linalg.norm(N) * np.array([1.0, (p - O) @ (c - p) / r])
    a = sheet(crease_end, wall_end, 0.0, 1.0, n, flux)
    # B, from y = 0 to the crossing, then to the crown carried on past the crease.
    at = lambda s: on_b(A(crease_end(s), s)[0])
    al1 = at(1.0)[1]
    def end(al):
        if al < al1:
            return at(brentq(lambda s: at(s)[1] - al, 0.0, 1.0, xtol=1e-15))[0]
        return brentq(lambda th: B(th, al)[0][2] - crown_z(B(th, al)[0][1]), 0.0, 0.5, xtol=1e-15)
    def ring(al):
        m = end(al)
        q = gauss(lambda th: (B(th, al)[0] - O) @ (B(th, al)[1] - B(th, al)[0]) / r, 0.0, m, n)
        return r * (RB - r * np.cos(al)) * np.array([m, q])
    b = gauss(ring, 0.0, al1, n) + gauss(ring, al1, np.pi / 2, n)
    # What the rounds cover of the hub, the crown and the flat, and what the crown and the wall gain.
    zc = lambda th: np.sqrt((RC + r)**2 - (RB * np.sin(th))**2) + ZC
    edge = lambda th: crown_z(RH * np.sin(th))
    tv, tw = np.arcsin(YC / RH), np.arcsin(YW / RH)
    tg = brentq(lambda t: zc(t) - ZB, 0.0, tw, xtol=1e-15)
    assert tg < tv
    hub = RH * (r * tg + gauss(lambda t: zc(t) - ZF, tg, tv, n) + gauss(lambda t: zc(t) - edge(t), tv, tw, n))
    pc, pw = np.arcsin(YC / RC), np.arcsin(YW / RC)
    xa = lambda p: np.sqrt(RB**2 - ((RC + r) * np.sin(p))**2)
    crown = gauss(lambda p: RC * (xa(p) - np.sqrt(RH**2 - (RC * np.sin(p))**2)), pc, pw, n)
    def xb(p):
        y, z = RC * np.sin(p), RC * np.cos(p) + ZC
        return np.sqrt((RB - np.sqrt(max(r * r - (z - ZB)**2, 0.0)))**2 - y * y)
    pq = brentq(lambda p: xb(p) - xa(p), pc - 0.01, pc, xtol=1e-15)
    past = gauss(lambda p: RC * (xb(p) - xa(p)), pq, pc, n)
    flat = gauss(lambda q: q * np.arcsin(YC / q), RH, RB, n)
    P = lambda s: A(wall_end(s), s)[0]
    wall = gauss(lambda s: (P(s)[2] - crown_z(YW)) * slope(lambda q: P(q)[0], s, 1e-6), 0.0, 1.0, n)
    da = a[0] + b[0] + wall + past - hub - crown - flat
    dv = (a[1] + b[1] + YW * wall + RC * past - RH * hub - RC * crown - (ZF - ZC) * flat) / 3
    return np.array([dv, da])

# The upright round: a cylinder about (CX, CY).
CY = YW + r
CX = np.sqrt(RB**2 - CY**2)
T0, T1 = np.arcsin(YW / RH), np.arctan2(CY, CX)   # wall and contact on the hub
XW, Y1 = RH * np.cos(T0), RH * np.sin(T1)
exact = lambda f, a, b: adaptive(f, a, b, epsabs=1e-13, epsrel=1e-13, limit=500)[0]
width = lambda y: CX - np.sqrt(max(r * r - (y - CY)**2, 0.0)) - np.sqrt(RH**2 - y * y)
over = exact(lambda y: width(y) * RC / np.sqrt(RC**2 - y * y), YW, Y1)   # crown over the round

def lower():
    turn = np.pi / 2 - np.arctan2(CY, CX)
    q = [(CX, CY), (CX, YW), (XW, YW), (RH * np.cos(T1), Y1)]
    poly = abs(sum(q[i][0] * q[(i + 1) % 4][1] - q[(i + 1) % 4][0] * q[i][1] for i in range(4))) / 2
    corner = poly - 0.5 * RH**2 * (T1 - T0 - np.sin(T1 - T0))
    def layer(z):
        rho = np.sqrt(max(r * r - (z - FT - r)**2, 0.0))
        e = r - rho
        return 0.5 * ((RH + e)**2 - RH**2) * (np.pi / 2 - T1) + e * (XE - CX) + corner - 0.5 * rho**2 * turn
    dv = exact(lambda y: width(y) * (crown_z(y) - FT - r), YW, Y1) + exact(layer, FT, FT + r)
    a0 = -np.pi / 2 - turn
    new = (exact(lambda a: r * (crown_z(CY + r * np.sin(a)) - FT - r), a0, -np.pi / 2)
           + (np.pi / 2 - T1) * exact(lambda a: r * (RB - r * np.cos(a)), 0.0, np.pi / 2)
           + np.pi / 2 * r * (XE - CX) + r * r * turn + over + r * r * (1 - np.pi / 4))
    old = (exact(lambda t: RH * (crown_z(RH * np.sin(t)) - FT), T0, T1) + RH * r * (np.pi / 2 - T1)
           + (crown_z(YW) - FT) * (CX - XW) + r * (XE - CX)
           + 0.5 * (RB**2 - RH**2) * (np.pi / 2 - T1) + r * (XE - CX) + corner)
    return np.array([dv, new - old])

def shared(n):
    """What the two fills add together over the wall: behind A and behind the upright round."""
    P = lambda s: A(wall_end(s), s)[0]
    s1 = brentq(lambda s: P(s)[0] - CX, 1e-6, 1.0, xtol=1e-15)   # A at the upright round's wall contact
    f = lambda c, s: np.hypot(A(c, s)[0][0] - CX, A(c, s)[0][1] - CY) - r
    up = lambda s: brentq(lambda c: f(c, s), wall_end(s), CY, xtol=1e-15)
    a = sheet(wall_end, up, 0.0, s1, n,
              lambda p, c, N: np.array([abs(N[2]) * (p[2] - crown_z(p[1])), np.linalg.norm(N)]))
    G = lambda s: A(up(s), s)[0]
    ang = lambda s: np.arctan2(G(s)[1] - CY, G(s)[0] - CX)
    v = gauss(lambda s: r * (G(s)[2] - crown_z(G(s)[1])) * abs(slope(ang, s, min(1e-5, 0.4 * s, 0.4 * (s1 - s)))), 0.0, s1, n)
    wall = gauss(lambda s: (P(s)[2] - crown_z(YW)) * abs(slope(lambda q: P(q)[0], s)), 0.0, s1, n)
    hub = gauss(lambda t: RH * (np.sqrt((RC + r)**2 - (RB * np.sin(t))**2) + ZC - crown_z(RH * np.sin(t))), T0, T1, n)
    return np.array([a[0], a[1] + v - wall - hub - over])

l = 4 * lower()
for n in (24, 48, 96):
    t, s = 4 * top(n), 4 * shared(n)
    for name, q in (("top", t), ("lower", l), ("all", t + l + s)):
        print("n = %d  %-5s  dV = %.9f  dA = %.9f" % (n, name, *q))
