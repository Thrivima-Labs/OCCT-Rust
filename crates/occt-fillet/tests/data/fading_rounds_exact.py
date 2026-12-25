"""What tests/fading_rounds.rs compares with.

1. The block [0,10]x[0,8]x[0,6] with its edges along x and y at the origin rounded by R = 1, each by
itself, so that the two rounds meet in a mitre; then the crease from the block's upright edge down
the mitre rounded by r = 0.6, which ends in the point (1, 1, 0) of the floor. What that takes away is
the integral of p.n / 3 over its boundary: the strips of the two rounds between the mitre and the
ball's contacts, and the ball's envelope.

2. The cylinder of radius 10 about z over a floor (z = 0) and a ramp (z = x tan 0.6), up to z = 12,
all its edges rounded by 1. It is convex, so that is E + (unit ball) for the part E at least 1
inside, whose volume and area follow from E's volume, area and mean curvature (Steiner).

3. An upright post on a plate, its outline C a rectangle of straight sides 12 and 8 with quarters of
an ellipse (half axes 3 and 2) for corners, the ring where they meet rounded by r = 1. The ball's
centre runs on C's parallel curve at r; at a height h over the plate the round fills what is between
C and its parallel curve at r - sqrt(r^2 - (r - h)^2) (Steiner again, for C of length L).
"""
import numpy as np

x, w = np.polynomial.legendre.leggauss(60)


def quad(f, a, b, n=8):
    h = (b - a) / n
    return sum(0.5 * h * wi * f(a + h * (i + 0.5 + 0.5 * xi)) for i in range(n) for xi, wi in zip(x, w))


# --- 1
r, R, corner = 0.6, 1.0, 1 - np.pi / 4
q = R - r


def ball(f):
    c = np.array([R - q * np.cos(f), R - q * np.cos(f), R - q * np.sin(f)])
    dc = np.array([q * np.sin(f), q * np.sin(f), -q * np.cos(f)])
    a, da = np.array([0, -np.cos(f), -np.sin(f)]), np.array([0, np.sin(f), -np.cos(f)])
    return c, dc, a, da


def arc(f, t):
    """The envelope's point, its two derivatives and the direction to it from the ball's centre."""
    c, dc, a, da = ball(f)
    b, db = a[[1, 0, 2]], da[[1, 0, 2]]
    u = (1 - t) * a + t * b
    du = (1 - t) * da + t * db
    ut = b - a
    n = np.linalg.norm(u)
    e = u / n
    unit = lambda d: (d - e * (d @ e)) / n
    return c + r * e, dc + r * unit(du), r * unit(ut), e


def env(f, what):
    def g(t):
        p, pf, pt, e = arc(f, t)
        k = np.linalg.norm(np.cross(pf, pt))
        return k if what == "area" else -(p @ e) * k / 3

    return quad(g, 0, 1, 2)


strip = lambda f: r * np.cos(f) * (1 - np.cos(f) - np.sin(f)) / 3
gone = 2 * quad(strip, 0, np.pi / 2) + quad(lambda f: env(f, "volume"), 0, np.pi / 2) + corner * r * r / 3
gone += 5 * corner * r * r
strips = 2 * quad(lambda f: r * np.cos(f), 0, np.pi / 2) + 2 * 5 * r + corner * r * r
area = quad(lambda f: env(f, "area"), 0, np.pi / 2) + 5 * r * np.pi / 2
print("crease: volume %.12f less, area %.12f less" % (gone, strips - area))
V = 480 - corner * (10 + 8)
# (the corner both rounds would take)
V += quad(lambda z: (1 - np.sqrt(1 - (1 - z) ** 2)) ** 2, 0, 1)
print("solid: volume %.12f" % (V - gone))

# --- 2
a, H, r0 = 0.6, 12.0, 9.0
t, c = np.tan(a), np.cos(a)
z0, top = 1.0, H - 1.0
ramp = lambda x: x * t + 1 / c
xe = (z0 - 1 / c) / t  # the edge between floor and ramp
half = lambda x: np.sqrt(r0 * r0 - x * x)
# x = r0 sin(s) keeps the square roots smooth
s0, s1 = np.arcsin(xe / r0), np.pi / 2
ds = lambda f, a, b: quad(lambda s: f(r0 * np.sin(s)) * r0 * np.cos(s), a, b)
low = lambda x: z0 if x < xe else ramp(x)
floor_area = ds(lambda x: 2 * half(x), -s1, s0)
ramp_plan = ds(lambda x: 2 * half(x), s0, s1)
vol = np.pi * r0**2 * top - z0 * floor_area - ds(lambda x: 2 * half(x) * ramp(x), s0, s1)
wall = 2 * (quad(lambda s: r0 * (top - z0), -s1, s0) + quad(lambda s: r0 * (top - ramp(r0 * np.sin(s))), s0, s1))
S = vol, floor_area + ramp_plan / c + np.pi * r0**2 + wall
# the integral of the mean curvature: of the wall, and half the angle turned through along edges
M = wall / (2 * r0) + 0.5 * (np.pi / 2) * 2 * np.pi * r0 + 0.5 * (np.pi / 2) * 2 * r0 * (s0 + s1)
M += 0.5 * a * 2 * half(xe)


def ellipse(s):
    # wall normal (sin s, cos s, 0), ramp normal downwards (sin a, 0, -cos a)
    return 0.5 * np.arccos(np.sin(s) * np.sin(a)) * r0 * np.sqrt(1 + (np.cos(s) * t) ** 2)


M += 2 * quad(ellipse, s0, s1)
print("drum: volume %.12f, area %.12f" % (S[0] + S[1] + M + 4 * np.pi / 3, S[1] + 2 * M + 4 * np.pi))

# --- 3
r = 1.0
L = 2 * 12 + 2 * 8 + 4 * quad(lambda t: np.hypot(3 * np.sin(t), 2 * np.cos(t)), 0, np.pi / 2)
dv = L * r**2 * (1 - np.pi / 4) + np.pi * r**3 * (5 / 3 - np.pi / 2)
da = L * r * np.pi / 2 + 2 * np.pi * r**2 * (np.pi / 2 - 1) - (2 * L * r + np.pi * r**2)
print(f"post: ring adds volume {dv:.12f}, area {da:.12f}")
