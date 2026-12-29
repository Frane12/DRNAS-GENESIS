"""Scalar regression checks for the signed tail argument. No NS orbit assumed."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def theta(y, X):
    return np.log1p(np.sqrt(y**3/(X**0.4*(1+min(y, X**0.2)))))/(1+np.log(X))


def storage(y, X):
    return quad(lambda r: theta(np.exp(r), X), np.log(y), np.log(X),
                points=[0.2*np.log(X)], epsabs=1e-12)[0]


def check_trough():
    # log y descends from log X, then rises to the same contact. Check both
    # directions and stop at an incomplete return below the cap switch too.
    X = 100.0
    low = np.log(0.25)
    top = np.log(X)
    mid = 0.2*top
    for end in (np.log(0.9), top):
        correction = sum(quad(lambda r: theta(np.exp(r), X), a, b,
                              points=[mid])[0] for a, b in ((top, low), (low, end)))
        np.testing.assert_allclose(correction, -storage(np.exp(end), X), atol=1e-12)

    # At fixed X and U0/U vary y and check the coefficient of (log y)'.
    c1, c2, b, r = 0.045, 0.035, 0.03, 1.4
    cap = c1*X**0.4*(1+X**0.2) + c2*r**0.25

    def threshold(log_y):
        y = np.exp(log_y)
        f1, f2 = c1*X**0.4*(1+y), c2*(1+y)**1.25*r**0.25
        F = f1 + f2
        xi = (f1 + 1.25*f2)*y/((1+y)*(b+F)) if F < cap else 0
        return F, np.log(b+min(F, cap)), xi

    switch = brentq(lambda l: threshold(l)[0]-cap, low, top)
    if not low < switch < mid:
        raise AssertionError("switch outside expected range")
    for ell in (low, switch-0.01, switch+0.01, top):
        slope = (threshold(ell+1e-6)[1]-threshold(ell-1e-6)[1])/2e-6
        np.testing.assert_allclose(slope, threshold(ell)[2], atol=2e-9)


def check_levels():
    # Piecewise constant signed tail D. At a knot the primitive is continuous.
    # The maxima of its value and of its running mean occur at knots or zero.
    knots = np.array([0., 0.1, 0.7, 1.5, 2., 4.])
    rng = np.random.default_rng(501)
    for D in [np.zeros(5), -np.ones(5), np.ones(5), *rng.normal(size=(500, 5))]:
        primitive = np.cumsum(D*np.diff(knots))
        m = max(0., np.max(primitive/knots[1:]))
        h = max(0., np.max(primitive))
        b_plus_C = 0.03
        net = D @ np.diff(np.log(b_plus_C+knots))
        upper = m*np.log1p(h/(b_plus_C*m)) if m else 0.
        # On each affine segment split exactly at the zero if there is one.
        # The constant continuation beyond the last knot matters here.
        negative = max(-primitive[-1], 0)/(b_plus_C+knots[-1])
        for x, y, d, v in zip(knots, knots[1:], D, np.r_[0, primitive[:-1]]):
            cuts = [x, y]
            if d and x < x-v/d < y:
                cuts.insert(1, x-v/d)
            for l, r in zip(cuts, cuts[1:]):
                if v+d*((l+r)/2-x) < 0:
                    negative += quad(lambda t: -(v+d*(t-x))/(b_plus_C+t)**2, l, r)[0]
        if net > upper-negative+2e-12:
            raise AssertionError((D, net, upper, negative))


def check_scaling():
    # Uniform log estimate after division by max(1,a). Probe a~1/r^2 too.
    R = np.logspace(-10, 10, 201)
    a = np.logspace(-20, 20, 401)[:, None]
    lhs = (a**0.25+np.sqrt(a))*np.log1p(R**2*a)
    rhs = 4*np.maximum(1, a)*np.log1p(R)
    if np.any(lhs > rhs*(1+1e-13)):
        raise AssertionError("log bound")


if __name__ == "__main__":
    check_trough()
    check_levels()
    check_scaling()
    print("trough, cap derivative, signed level bound and scaling passed")
