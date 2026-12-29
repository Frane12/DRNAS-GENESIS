"""Audit conclusions from a second formulation, including adverse checks."""

from fractions import Fraction
import hashlib
from common import *


def physical(tag, sign, nu, n):
    # Direct real trigonometric inputs. Tensor layout (..., component, derivative).
    x, y, z = np.indices((n,) * 3) * 2 * np.pi / n
    wave = lambda a, v: a[..., None] * np.array(v)
    a, b, c, d = (
        [(0, 1, -1), (-1, -1, 1), (-1, 0, 1), (1, 1, -1)]
        if tag == "PDF"
        else [(-1, -2, 1), (0, -1, 1), (1, 0, 0), (-2, -2, 2)]
    )
    u = (
        wave(np.cos(x - y - z), a)
        + wave(np.cos(y + z), b)
        + wave(np.cos(y), c)
        + wave(sign * np.cos(x - y), d)
        - wave(0.1 * np.sin(x - 2 * y - 2 * z), (0, 1, -1))
    )
    k = np.stack(np.meshgrid(*[np.fft.fftfreq(n, 1 / n)] * 3, indexing="ij"), axis=-1)
    l = (k * k).sum(-1)
    f = lambda a: np.fft.fftn(a, axes=(0, 1, 2), norm="forward")
    inv = lambda a: np.fft.ifftn(a, axes=(0, 1, 2), norm="forward").real
    grad = lambda a: inv(1j * f(a)[..., None] * k[..., None, :])
    L = lambda a: inv(l[..., None] * f(a))
    mv = lambda a, b: np.einsum("...ij,...j->...i", a, b)
    ip = lambda a, b: np.mean((a * b).sum(-1))
    A = grad(u)
    g = mv(A, u)
    p = f(np.einsum("...ij,...ji->...", A, A)) / np.maximum(l, 1)
    p[0, 0, 0] = 0
    K = inv(-p[..., None, None] * k[..., None, :] * k[..., None])
    v = -g - inv(1j * k * p[..., None]) - nu * L(u)
    S = (A + A.swapaxes(-1, -2)) / 2
    om = np.stack(
        [
            A[..., 2, 1] - A[..., 1, 2],
            A[..., 0, 2] - A[..., 2, 0],
            A[..., 1, 0] - A[..., 0, 1],
        ],
        axis=-1,
    )
    sw = mv(S, om)
    # Material vorticity and strain, no time differences or second velocity jet.
    Pdot = (
        ip(sw, sw)
        - ip(om, mv(K, om))
        - nu * (2 * ip(L(om), sw) + ip(om, mv(grad(L(u)), om)))
    )
    zpp = 2 * (Pdot - 2 * nu * ip(L(u), L(v)))
    assert abs(ip(sw, om) + ip(L(u), g)) < 2e-12
    assert np.max(abs(np.trace(grad(v), axis1=-1, axis2=-2))) < 1e-10
    return (
        dict(
            Zpp=zpp,
            Pp=Pdot,
            pressureHessian=-ip(om, mv(K, om)),
            stretch=ip(sw, sw),
            full_ut2=ip(v, v),
        ),
        abs(p) ** 2,
    )


def costs():
    # Dimensionless price per unit of d ell. Check by independent quadrature
    # on broad discrete probability laws incl. the non-convex branch.
    rng = np.random.default_rng(20261229)

    def f(s):
        return s * (-np.expm1(-4 * np.log1p(s**1.5) / 3))

    def lower(s):
        return f(s) if s <= 1 else s - 2 ** (-4 / 3)

    for i in range(1000):
        s = np.exp(rng.uniform(-15, 8, 10) - (i % 4))
        w = rng.dirichlet(np.ones(10))
        a = w @ s
        assert lower(a) <= w @ f(s) + 1e-13 * a
    assert (f(2) + f(4)) / 2 < f(3)
    return dict(tests=1000, mean_price=(f(2) + f(4)) / 2, wrong_bound=f(3))


def review(write=True):
    a = json.loads((OUT / "exact.json").read_text())
    out = dict(jets={}, prices=costs(), N320={}, runs={})
    for key in a:
        for n in (24, 32, 48):
            fields = []
            for sign, s in [(1, "plus"), (-1, "minus")]:
                ref = a[key][s]
                num, p = physical(key, sign, float(Fraction(ref["nu"])), n)
                fields.append(p)
                err = abs(num["Zpp"] - float(Fraction(ref["Zpp"])))
                assert (
                    err < 1e-10
                    and abs(num["full_ut2"] - float(Fraction(ref["ut2"]))) < 1e-11
                )
                out["jets"][key + s + str(n)] = dict(error=err, **num)
            if key == "NEMESIS":
                assert np.max(abs(fields[0] - fields[1])) < 1e-12
            else:
                assert np.max(abs(fields[0] - fields[1])) > 1e-4
    for key, data in json.loads((OUT / "transition.json").read_text()).items():
        rows = data["samples"]
        legacy = json.loads((CUT / (key + "-480.json")).read_text())
        assert len(rows) == len(legacy["rows"]) == 15
        for a, b in zip(rows, legacy["rows"]):
            assert a["sha"] == b["sha"] and a["t"] == b["t"]
            np.testing.assert_allclose(
                [a[k] for k in ("P", "U", "Z", "Zp", "A2")],
                [b[k] for k in ("P", "U", "Z", "Zp", "A2")],
                rtol=1e-10,
                atol=1e-9,
            )
        assert abs(data["B"] / legacy["B_native"] - 1) < 1e-11 and not data["fast"]
        out["N320"][key] = dict(
            max_projection_difference=max(r["rhs_error"] for r in rows),
            max_leak=max(r["relative_leak"] for r in rows),
        )
    for name, p in json.loads((OUT / "predictions.json").read_text()).items():
        data = json.loads((OUT / (name + "_space.json")).read_text())
        rows = data["rows"]
        nu = data["nu"]
        for r in rows:
            assert r["Z"] <= r["M"] + 1e-11
            assert np.isclose(r["J"], r["J4"] + r["Jsoft"], rtol=1e-12, atol=1e-10)
            assert np.isclose(
                r["D"] + r["costSoft"], nu**2 * r["aM"], rtol=1e-11, atol=0.0
            )
            # Time change and energy normalization, checked pointwise
            assert np.isclose(
                r["r"] * np.exp(-r["ell"]) * nu * r["k"] ** 2,
                r["Z"] * rows[0]["Z"] / nu**3,
                rtol=1e-12,
            )
        for e in data["events"]:
            if e["kind"] == "double":
                z = np.load(OUT / e["profile"])
                l = np.sum(z["q"] ** 2, axis=0)
                assert abs(np.sum(abs(z["uh"]) ** 2 * l) - e["Z"]) < 1e-10
                assert abs(e["Z"] / rows[0]["Z"] - 2) < 1e-10
        t = data["turns"][0] if data["turns"] else None
        pred = p["predicted"]
        out["runs"][name] = dict(
            predicted=pred,
            actual=t,
            existence_match=(pred is None) == (t is None),
            abs_error=abs(t - pred) if pred and t else None,
            initial_orthogonal=rows[0]["orthogonal"],
            final_orthogonal=rows[-1]["orthogonal"],
            max_div=max(r["div"] for r in rows),
        )
    mem = json.loads((OUT / "memory-physics-first.json").read_text())
    assert (
        hashlib.sha256((OUT / "results.json").read_bytes()).hexdigest()
        == mem["summary"]["results_sha256"]
    )
    if write:
        save("verification.json", out)
    return out


if __name__ == "__main__":
    review()
