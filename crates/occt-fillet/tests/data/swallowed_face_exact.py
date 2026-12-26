"""What tests/swallowed_face.rs compares with.

A plate whose outline is a rectangle with rounded corners stands out by 0.8 all round over a post,
with a round of 0.75 in the hollow between them. What a round of 0.4 along the plate's lower edge
takes away has the same profile all round: the ball touches the plate's side and the hollow round,
past the strip 0.05 wide that is left of the plate's underside. At a depth d from the side the way
round is L - 2 pi d (Steiner), L the outline's length.
"""
import numpy as np

x, w = np.polynomial.legendre.leggauss(40)


def quad(f, a, b):
    return 0.5 * (b - a) * sum(wi * f(a + 0.5 * (b - a) * (1 + xi)) for xi, wi in zip(x, w))


out, R, r = 0.8, 0.75, 0.4
L = 2 * 10 + 2 * 6 + 2 * np.pi * 3
hollow = np.array([out - R, -R])
ball = np.array([r, -R + np.sqrt((R + r) ** 2 - (r - hollow[0]) ** 2)])
touch = ball - hollow
at = np.arctan2(touch[1], touch[0])


def arc(c, rad, a, b, f):
    """The integral of f(d) dz along an arc."""
    return quad(lambda t: f(c[0] + rad * np.cos(t)) * rad * np.cos(t), a, b)


def around(f):
    """The integral of f'(d) over the profile (Green)."""
    return -f(0.0) * ball[1] + arc(hollow, R, np.pi / 2, at, f) + arc(ball, r, at - np.pi, -np.pi, f)


volume = L * around(lambda d: d) - 2 * np.pi * around(lambda d: d**2 / 2)


def swept(c, rad, a, b):
    return quad(lambda t: (L - 2 * np.pi * (c[0] + rad * np.cos(t))) * rad, a, b)


strip = quad(lambda d: L - 2 * np.pi * d, 0, hollow[0])
area = swept(ball, r, -np.pi, at - np.pi) - L * ball[1] - strip - swept(hollow, R, at, np.pi / 2)
print(f"volume {volume:.12f} less, area {-area:.12f} less")
