"""Check the NS25 correction bound and the canonical global-data estimate."""
import argparse
import json
import platform
from pathlib import Path


def verify_equal(sympy, actual, expected):
    if sympy.simplify(actual - expected) != 0:
        raise AssertionError((actual, expected))


def symbolic():
    import sympy as s

    x, y, z, time = s.symbols("x y z s", real=True)
    r, h, q, nu = s.symbols("r h q nu", positive=True)
    half = s.Rational(1, 2)
    coords = (x, y, z)
    pos = s.Matrix(coords)
    qx = pos.dot(pos)
    X = s.Matrix([-y, x, 0])
    f = 1/(qx-time)
    U = X*f
    psi = (1-q)**3
    eta = (h-1)**3*(2-h)**3
    phi = psi.subs(q, qx)*eta.subs(h, -time)*X
    lap = lambda vec: vec.applyfunc(lambda component: sum(s.diff(component, c, 2) for c in coords))
    grad_phi = phi.jacobian(coords)
    advective = U.jacobian(coords)*U
    residual = U.diff(time)+advective-nu*lap(U)
    fac = (1+2*nu)/(qx-time)**2-8*nu*time/(qx-time)**3
    verify_equal(s, s.trace(grad_phi), 0)
    verify_equal(s, phi.dot(residual)-phi.dot(X)*fac, 0)
    verify_equal(s, -(s.diff(advective[0], z)-s.diff(advective[2], x)).subs(y, 0),
                 -4*x*z/(x*x+z*z-time)**3)
    deltap = 4*q*s.diff(psi, q, 2)+10*s.diff(psi, q)
    expected_lap = eta.subs(h, -time)*deltap.subs(q, qx)*X
    verify_equal(s, (lap(phi)-expected_lap).dot(lap(phi)-expected_lap), 0)
    k = eta.subs(h, -time)*psi.subs(q, qx)
    gradient_k = s.Matrix([s.diff(k, c) for c in coords])
    cross = (grad_phi+grad_phi.T)*U-f*X.dot(X)*gradient_k
    verify_equal(s, cross.dot(cross), 0)

    angular2, angular4 = 8*s.pi/3, 32*s.pi/15
    weight = r**4*psi.subs(q, r*r)
    time_mass = s.integrate(eta, (h, 1, 2))
    space_mass = s.integrate(weight, (r, 0, 1))
    mean_h = s.integrate(h*eta, (h, 1, 2))/time_mass
    mean_h2 = s.integrate(h*h*eta, (h, 1, 2))/time_mass
    mean_q = s.integrate(r*r*weight, (r, 0, 1))/space_mass
    mean_d, mean_d_weighted = mean_h+mean_q, mean_h2/mean_h+mean_q
    verify_equal(s, mean_d, s.Rational(49, 26))
    verify_equal(s, mean_d_weighted, s.Rational(668, 351))
    j0 = s.integrate(eta**2, (h, 1, 2))
    j1 = s.integrate(s.diff(eta, h)**2, (h, 1, 2))
    k0 = angular2*s.integrate(r**4*psi.subs(q, r*r)**2, (r, 0, 1))
    k1 = angular2*s.integrate(r**4*deltap.subs(q, r*r)**2, (r, 0, 1))
    k2 = 4*angular4*s.integrate(r**8*s.diff(psi, q).subs(q, r*r)**2, (r, 0, 1))
    for computed, expected in zip(
        (time_mass, space_mass, j0, j1, k0, k1, k2),
        (s.Rational(1, 140), s.Rational(16, 1155), s.Rational(1, 12012), s.Rational(1, 770),
         8192*s.pi/765765, 4096*s.pi/429, 16384*s.pi/182325),
    ):
        verify_equal(s, computed, expected)

    d = angular2*time_mass*space_mass*((1+2*nu)/mean_d**2+8*nu*mean_h/mean_d_weighted**3)
    a2 = j1*k0+j0*(nu**2*k1+k2)
    b = s.Rational(1, 144)
    pi_lower, pi_upper = s.Rational(157, 50), s.Rational(22, 7)
    d_lower = s.cancel(d.subs(nu, 1)/s.pi)*pi_lower
    a2_upper = s.cancel(a2.subs(nu, 1)/s.pi)*pi_upper
    gap = d_lower-b/625
    if not (gap > 0 and gap*gap > a2_upper/625):
        raise AssertionError("rational 1/25 threshold")
    eps = 2*d/(s.sqrt(a2)+s.sqrt(a2+4*b*d))

    def atan_bracket(value):
        z = (value-1)/(value+1)
        return pi_lower/4+z-z**3/3, pi_upper/4+z-z**3/3+z**5/5

    mass_terms, gradient_terms = [], []
    for radius in (s.Rational(8, 5), s.Integer(2)):
        low, high = atan_bracket(radius)
        mass_terms.append(radius-s.Rational(3, 2)*low+radius/(2*(1+radius**2)))
        gradient_terms.append(half*(high-radius/(1+radius**2)))
    mass_bound = 8*pi_upper/3*(3*mass_terms[0]+mass_terms[1])/4
    core_gradient_bound = 2*pi_upper*(3*gradient_terms[0]+gradient_terms[1])
    cutoff_gradient_bound = (8*pi_upper/3)*s.Rational(16, 25)*s.Rational(8, 3)
    if not (mass_bound < s.Rational(16, 5) and core_gradient_bound < 8
            and cutoff_gradient_bound < 15 and 5*pi_lower**2/4 > 12):
        raise AssertionError("rational canonical H1 small-data bounds")
    return {
        "status": "PASS",
        "sympy": s.__version__,
        "weak_residual_lower_at_nu_1": float(d.subs(nu, 1)),
        "linear_norm_upper_at_nu_1": float(s.sqrt(a2.subs(nu, 1))),
        "quadratic_norm_upper": str(b),
        "correction_lower_at_nu_1": float(eps.subs(nu, 1)),
        "certified_rational_correction_lower_at_nu_1": "1/25",
        "canonical_initial_l2_squared_upper": str(mass_bound),
        "canonical_bulk_gradient_squared_upper": str(core_gradient_bound),
        "canonical_cutoff_gradient_squared_upper": str(cutoff_gradient_bound),
        "canonical_product_upper": 12,
    }


def numeric(symbolic_report):
    import numpy as np
    from numpy.polynomial.legendre import leggauss

    def quadrature(order, a, b):
        nodes, weights = leggauss(order)
        return (a+b)/2+(b-a)/2*nodes, (b-a)/2*weights

    def X(point):
        return np.stack((-point[..., 1], point[..., 0], np.zeros(point.shape[:-1])), axis=-1)

    def core(t, point):
        return X(point)/(np.sum(point**2, axis=-1)-t)[..., None]

    def test(t, point):
        q = np.sum(point**2, axis=-1)
        eta = np.maximum((-t-1)*(2+t), 0)**3
        return (eta*np.maximum(1-q, 0)**3)[..., None]*X(point)

    def derivatives(field, t, point, step):
        value = field(t, point)
        offsets = step*np.eye(3)
        gradient = []
        lap = np.zeros_like(value)
        for offset in offsets:
            mm, m = field(t, point-2*offset), field(t, point-offset)
            p, pp = field(t, point+offset), field(t, point+2*offset)
            gradient.append((mm-8*m+8*p-pp)/(12*step))
            lap += (-mm+16*m-30*value+16*p-pp)/(12*step**2)
        dt = (field(t-2*step, point)-8*field(t-step, point)
              +8*field(t+step, point)-field(t+2*step, point))/(12*step)
        return dt, np.stack(gradient, axis=-1), lap

    def bump(s):
        positive = s > 0
        result = np.zeros_like(s)
        result[positive] = np.exp(-1/s[positive])
        return result

    def initial(_, point):
        q = np.sum(point**2, axis=-1)
        s = (q-1)/3
        b = bump(1-s)
        return (b/(b+bump(s))/(1+q))[..., None]*X(point)

    def dot(a, b):
        return np.sum(a*b, axis=-1)

    rows = []
    for order, step in ((12, 4e-4), (24, 2e-4), (48, 1e-4)):
        t, tw = quadrature(order, -2, -1)
        r, rw = quadrature(order, 0, 1)
        mu, mw = quadrature(order, -1, 1)
        t, r, mu = t[:, None, None], r[None, :, None], mu[None, None, :]
        # Axisymmetry permits a meridian evaluation with the full spherical measure.
        point = np.stack((r*np.sqrt(1-mu**2), np.zeros_like(r*mu), r*mu), axis=-1)
        weights = 2*np.pi*r**2*tw[:, None, None]*rw[None, :, None]*mw[None, None, :]
        U = core(t, point)
        ut, uj, ulap = derivatives(core, t, point, step)
        test_dt, test_j, test_lap = derivatives(test, t, point, step)
        res = ut+np.einsum("...ij,...j->...i", uj, U)-ulap
        cross = np.einsum("...ij,...j->...i", test_j+test_j.swapaxes(-2, -1), U)
        linear = test_dt+test_lap+cross
        d = float(np.sum(weights*dot(res, test(t, point))))
        a = float(np.sqrt(np.sum(weights*dot(linear, linear))))
        mass, gradient = 0., 0.
        for left, right in ((0, 1), (1, 1.5), (1.5, 2)):
            rr, r_weights = quadrature(order, left, right)
            rr = rr[:, None]
            points = np.stack((rr*np.sqrt(1-mu[0]**2), np.zeros_like(rr*mu[0]),
                               rr*mu[0]), axis=-1)
            ww = 2*np.pi*rr**2*r_weights[:, None]*mw[None, :]
            _, jac, _ = derivatives(initial, 0., points, step)
            values = initial(0., points)
            mass += float(np.sum(ww*dot(values, values)))
            gradient += float(np.sum(ww*np.sum(jac**2, axis=(-2, -1))))
        rows.append({
            "quadrature_order": order, "fd_step": step, "weak_residual": d, "linear_norm": a,
            "initial_l2_squared": mass, "initial_gradient_l2_squared": gradient,
            "initial_l2_times_gradient_l2": float(np.sqrt(mass*gradient)),
        })
    last, previous = rows[-1], rows[-2]
    for key in ("weak_residual", "linear_norm", "initial_l2_squared",
                "initial_gradient_l2_squared", "initial_l2_times_gradient_l2"):
        if abs(last[key]-previous[key]) > 1e-6:
            raise AssertionError(f"quadrature refinement for {key}: {previous[key]}, {last[key]}")
    if not (last["weak_residual"] >= symbolic_report["weak_residual_lower_at_nu_1"]
            and last["linear_norm"] <= symbolic_report["linear_norm_upper_at_nu_1"]
            and last["initial_l2_times_gradient_l2"] < symbolic_report["canonical_product_upper"]):
        raise AssertionError("independent Cartesian quadrature contradicted the bounds")
    return {"status": "PASS", "numpy": np.__version__, "nu": 1, "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic-only", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = {"module": "NS25", "python": platform.python_version(), "symbolic": symbolic()}
    if not args.symbolic_only:
        results["numeric"] = numeric(results["symbolic"])
    report = json.dumps(results, indent=2)+"\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
