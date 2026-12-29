"""Chain-rule unit test. The prescribed paths are not NS trajectories."""

from math import cos, log, sin

import numpy as np
from scipy.integrate import quad, quad_vec


def weight(t):
    return 1 / (1 + log(max(1, 1 + t * (t - 1))))


def primitive(t):
    return t if t <= 1 else 1 + quad(weight, 1, t)[0]


def rates(t, right=False):
    # Z = 1+t(t-1), M = max(1,Z), F = .4+.2Z+M. Jump F'(1+) - F'(1-) = 1.
    z = 1 + t * (t - 1)
    f = 0.4 + 0.2 * z + max(1, z)
    slope = 1.2 if (t > 1 or (t == 1 and right)) else 0.2
    fp = slope * (2 * t - 1)
    fpp = 2 * slope
    G = np.array([2.0 + 0.2 * t, 0.3 * t**2, 0.2 * sin(5 * t)])
    v = np.array([0.2, 0.6 * t, cos(5 * t)])
    j = np.array([0.0, 0.6, -5 * sin(5 * t)])
    g = np.linalg.norm(G)
    assert g > f
    e = G / g
    gp = e @ v
    b = 0.7
    ell = log((g + b) / (f + b))
    h = (g - f) / (f + b)
    ang = ell / g * np.linalg.norm(v - gp * e) ** 2
    q = gp**2 / (g + b) + ang
    m = gp * fp / (f + b)
    rel = (gp - (g + b) * fp / (f + b)) ** 2 / (g + b) + ang
    a = gp * ell
    r = a - fp * h
    w, W = weight(t), primitive(t)
    return np.array(
        [
            w * r,
            -W * (ell * (e @ j) + q - m) - w * fp * h,
            -W * (ell * (e @ j) + rel - h * fpp),
            W * a,
            W * r,
            W * h,
        ]
    )


if __name__ == "__main__":
    atom = rates(1)[5]
    for T in (0.25, 0.75, 1, 1.15):
        lhs, jf2, joint = quad_vec(
            lambda s: rates(s)[:3], 0, T, points=[1] if T > 1 else []
        )[0]
        rhs = jf2 + rates(T)[3]
        left_trace = joint + rates(T)[4] + (atom if T > 1 else 0)
        right_trace = joint + rates(T, True)[4] + (atom if T >= 1 else 0)
        print(T, lhs, rhs - lhs, left_trace - lhs, right_trace - lhs)
        np.testing.assert_allclose(
            [rhs, left_trace, right_trace], lhs, atol=5e-14, rtol=0
        )
        if T == 1:
            print("Right trace without endpoint atom:", joint + rates(T, True)[4] - lhs)
            assert abs(joint + rates(T, True)[4] - lhs + atom) < 5e-14
