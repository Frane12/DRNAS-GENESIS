"""DRNAS 4.0. All spectral balances are multiplied by nu^2 for conditioning."""

from pathlib import Path
import json
import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
NS = HERE.parents[2]
SAT = NS / "ns_sat_optimal_recharge"
DYN = SAT / "dynamic_reciprocal"
CUT = DYN / "causal_segment10/extreme_regeneration/doubling_cut"
OUT = HERE / "results"


def save(name, obj):
    (OUT / name).write_text(
        json.dumps(obj, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n"
    )


def spectral(u, n, l, weight, nu, M, z0):
    """Arrays component first. n = projected convection with minus sign."""
    m = np.sum(abs(u) ** 2, axis=0) * weight
    p = np.sum((u.conj() * n).real, axis=0) * weight
    Z = np.sum(l * m)
    A = np.sum(l * l * m)
    P = np.sum(l * p)
    rho = np.sqrt(l)
    k = M / nu**2
    x = (rho / k) ** 3
    soft = rho * np.exp(-np.log1p(x) / 3)
    beta = soft + rho * x / 3
    cost = -rho * x * np.expm1(-4 * np.log1p(x) / 3)
    loss = nu * l * m
    J = 2 * np.sum(beta * (p - loss))
    D = np.sum(cost * m)
    V = np.sum(beta * m)
    a = nu**4 * A / M**3
    B = np.sum(weight * np.sum(abs(n) ** 2, axis=0))
    assert (
        np.sum(rho * m) <= V + 1e-12 * V
        and V <= np.sum(rho * m) + nu**2 * a / 3 + 1e-12 * V
    )
    assert 0 <= D <= nu**2 * a * (1 + 1e-12)
    return dict(
        U=m.sum(),
        Z=Z,
        A2=A,
        P=P,
        Zp=2 * (P - nu * A),
        M=M,
        k=k,
        r=Z / M,
        ell=np.log(M / z0),
        aM=a,
        half=np.sum(rho * m),
        V=V,
        D=D,
        J=J,
        Jsoft=2 * np.sum(soft * (p - loss)),
        J4=2 / 3 * np.sum(rho * x * (p - loss)),
        costSoft=np.sum(rho * x * np.exp(-4 * np.log1p(x) / 3) * m),
        transfer=2 * np.sum(beta * p),
        visc=2 * np.sum(beta * loss),
        phase=P / np.sqrt(A * B) if A * B > 0 else 0.0,
        B=B,
    )


def ledger(rows, nu):
    """Contact panels only or piecewise monotone M with events inserted."""
    x = {
        key: np.array([r[key] for r in rows])
        for key in rows[0]
        if key in "t ell V J Jsoft D J4 costSoft Z U aM M r".split()
    }
    t, e = x["t"], x["ell"]
    assert np.all(np.diff(t) > 0) and np.all(np.diff(e) >= -1e-14)
    out = {}
    for method, rule in [("trap", np.trapezoid), ("simpson", simpson)]:

        def dt(key):
            return rule(x[key], x=t)

        def dl(key):
            # Simpson only on strictly increasing record pieces.
            p = np.flatnonzero(np.diff(e) > 0)
            return sum(
                rule(x[key][g[0] : g[-1] + 2], x=e[g[0] : g[-1] + 2])
                for g in np.split(p, np.flatnonzero(np.diff(p) > 1) + 1)
                if g.size
            )

        J, D = dt("J"), dl("D")
        delta = x["V"][-1] - x["V"][0]
        a4 = nu**2 * (x["aM"][-1] - x["aM"][0]) / 3
        z0 = x["M"][0] / np.exp(e[0])
        price = rule(x["r"] * np.exp(-e) * x["M"] ** 2 / nu**3, x=t)
        out[method] = dict(
            J=J,
            D=D,
            theta_half=J - 0.5 * D,
            delta=delta,
            residual=delta - J + D,
            soft_net=dt("Jsoft") + dl("costSoft"),
            J4=dt("J4"),
            delta4=a4,
            quartic_residual=a4 + nu**2 * dl("aM") - dt("J4"),
            energy_residual=x["U"][-1] - x["U"][0] + 2 * nu * dt("Z"),
            price=price,
            energy_price=z0 * (x["U"][0] - x["U"][-1]) / (2 * nu**4),
            sigma=rule(x["M"] ** 2 / nu**3, x=t),
        )
    return out
