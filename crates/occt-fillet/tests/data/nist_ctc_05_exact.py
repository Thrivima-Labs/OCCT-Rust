# Independent exact evaluation of NIST CTC-05 mode 7: one R 6.35 round on the hub/crown edge (q1),
# cut back to the bar wall (y = 69.85) and the flat (z = 54.61). The ball centre runs on the
# intersection of two cylinders, so the round is closed form: S(cy, s) = C + r slerp(a, b, s).
import numpy as np
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
IN = 25.4
RH = 6 * IN            # hub radius, axis z
RC = 8 * IN            # crown radius, axis x at z = -5.75 in
ZC = -5.75 * IN
r = 0.25 * IN
YW = 2.75 * IN         # bar wall
ZF = 2.15 * IN         # flat
O = np.array([0.0, 0.0, ZC])   # on both axes: x.n is constant on hub and crown

def centre(cy):
    cx = np.sqrt((RH + r) ** 2 - cy * cy)
    cz = np.sqrt((RC + r) ** 2 - cy * cy) + ZC
    return np.array([cx, cy, cz])

def contacts(cy):
    c = centre(cy)
    p1 = np.array([c[0] * RH / (RH + r), c[1] * RH / (RH + r), c[2]])
    k = RC / (RC + r)
    p2 = np.array([c[0], c[1] * k, ZC + (c[2] - ZC) * k])
    return c, p1, p2

def S(cy, s):
    c, p1, p2 = contacts(cy)
    a = (p1 - c) / r
    b = (p2 - c) / r
    om = np.arccos(np.clip(a @ b, -1, 1))
    u = (np.sin((1 - s) * om) * a + np.sin(s * om) * b) / np.sin(om)
    return c + r * u, c

def dS(cy, s, h=1e-5):
    su = (S(cy + h, s)[0] - S(cy - h, s)[0]) / (2 * h)
    sv = (S(cy, s + h)[0] - S(cy, s - h)[0]) / (2 * h)
    return su, sv

def lo_hi(s):
    lo = brentq(lambda cy: S(cy, s)[0][2] - ZF, 0.0, 69.0, xtol=1e-14)
    hi = brentq(lambda cy: S(cy, s)[0][1] - YW, 0.0, 90.0, xtol=1e-14)
    return lo, hi

def round_terms(n):
    xs, ws = leggauss(n)
    area = 0.0
    flux = 0.0
    for xi, wi in zip(xs, ws):
        s = 0.5 * (xi + 1)
        lo, hi = lo_hi(s)
        for xj, wj in zip(xs, ws):
            cy = lo + 0.5 * (xj + 1) * (hi - lo)
            su, sv = dS(cy, s)
            nv = np.cross(su, sv)
            da = np.linalg.norm(nv)
            p, c = S(cy, s)
            nout = (c - p) / r          # out of the added material, towards the ball
            w = 0.5 * wi * 0.5 * wj * (hi - lo)
            area += w * da
            flux += w * da * ((p - O) @ nout)
    return area, flux

def gauss(f, a, b, n):
    xs, ws = leggauss(n)
    return sum(0.5 * (b - a) * w * f(a + 0.5 * (x + 1) * (b - a)) for x, w in zip(xs, ws))

def hub_strip(n):
    # hub (theta, z): from the crown edge up to min(p1 line, flat), theta from V to the wall
    th_w = np.arcsin(YW / RH)
    yv = np.sqrt(RC ** 2 - (ZF - ZC) ** 2)       # crease y
    th_v = np.arcsin(yv / RH)
    def zedge(th):
        return np.sqrt(RC ** 2 - (RH * np.sin(th)) ** 2) + ZC
    def zp1(th):
        cy = (RH + r) * np.sin(th)
        return np.sqrt((RC + r) ** 2 - cy * cy) + ZC
    th_h = brentq(lambda t: zp1(t) - ZF, th_v, th_w, xtol=1e-15)
    a1 = gauss(lambda t: RH * (ZF - zedge(t)), th_v, th_h, n)
    a2 = gauss(lambda t: RH * (zp1(t) - zedge(t)), th_h, th_w, n)
    return a1 + a2

def crown_strip(n):
    # crown (x, phi), y = RC sin phi: from the edge on the hub out to the p2 line
    ph_c = np.arcsin(np.sqrt(RC ** 2 - (ZF - ZC) ** 2) / RC)
    ph_w = np.arcsin(YW / RC)
    def xedge(ph):
        return np.sqrt(RH ** 2 - (RC * np.sin(ph)) ** 2)
    def xp2(ph):
        cy = (RC + r) * np.sin(ph)
        return np.sqrt((RH + r) ** 2 - cy * cy)
    return gauss(lambda p: RC * (xp2(p) - xedge(p)), ph_c, ph_w, n)

def section_curve(fix, val, n):
    # points of the round on y = val (fix 1) or z = val (fix 2), s in [0, 1], with ds weights
    xs, ws = leggauss(n)
    pts = []
    for x, w in zip(xs, ws):
        s = 0.5 * (x + 1)
        cy = brentq(lambda c: S(c, s)[0][fix] - val, 0.0, 90.0, xtol=1e-14)
        pts.append((s, 0.5 * w, cy))
    return pts

def wall_ext(n):
    # area on y = YW between z = crown(YW) and the round's section, by Green: A = -int (z - z0) dx
    z0 = np.sqrt(RC ** 2 - YW ** 2) + ZC
    tot = 0.0
    for s, w, cy in section_curve(1, YW, n):
        h = 1e-6
        def P(ss):
            c = brentq(lambda c: S(c, ss)[0][1] - YW, 0.0, 90.0, xtol=1e-15)
            return S(c, ss)[0]
        p = P(s)
        dp = (P(s + h) - P(s - h)) / (2 * h)
        tot += w * (p[2] - z0) * dp[0]
    return abs(tot)

def flat_ext(n):
    # region on z = ZF: hub arc V..H, round section H..K, crease K..V; shoelace by Green
    yv = np.sqrt(RC ** 2 - (ZF - ZC) ** 2)
    def P(ss):
        c = brentq(lambda c: S(c, ss)[0][2] - ZF, 0.0, 90.0, xtol=1e-15)
        return S(c, ss)[0]
    h = 1e-6
    # round section from s=0 (H on hub) to s=1 (K on crown at crease)
    xs, ws = leggauss(n)
    g_round = 0.0
    for x, w in zip(xs, ws):
        s = 0.5 * (x + 1)
        p = P(s)
        dp = (P(s + h) - P(s - h)) / (2 * h)
        g_round += 0.5 * w * 0.5 * (p[0] * dp[1] - p[1] * dp[0])
    H = P(0.0)
    K = P(1.0)
    V = np.array([np.sqrt(RH ** 2 - yv ** 2), yv, ZF])
    # crease K -> V (straight)
    g_crease = 0.5 * (K[0] * V[1] - K[1] * V[0])
    # hub arc V -> H (counterclockwise in theta)
    tv = np.arctan2(V[1], V[0]); th = np.arctan2(H[1], H[0])
    g_arc = 0.5 * RH * RH * (th - tv)
    return abs(g_round + g_crease + g_arc), H, K

for n in (60, 120):
    ar, fl = round_terms(n)
    ah = hub_strip(n); ac = crown_strip(n); aw = wall_ext(n); (af, H, K) = flat_ext(n)
    dA = ar - ah - ac + aw + af
    dV = (fl - RH * ah - RC * ac + YW * aw + (ZF - ZC) * af) / 3.0
    print(f"n={n} round {ar:.9f} hub {ah:.9f} crown {ac:.9f} wall {aw:.9f} flat {af:.9f}")
    print(f"      dA {dA:.9f} dV {dV:.9f}  H {H} K {K}")
