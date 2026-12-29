"""Regression checks independent of the full-field loop and SciPy integration."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def weights(t):
    # Interpolate time moments on each irregular triple by solving for weights.
    ans = np.zeros_like(t)
    for i in range(0, len(t) - 1, 2):
        width = t[i + 2] - t[i]
        x = (t[i : i + 3] - t[i]) / width
        ans[i : i + 3] += width * np.linalg.solve(
            np.vander(x, 3, increasing=True).T, [1, 0.5, 1 / 3]
        )
    return ans


def compare():
    book = json.loads((HERE / "report.json").read_text())
    old = json.loads((HERE.parent / "combined_audit" / "common.json").read_text())
    gate = json.loads(
        (
            HERE.parents[1] / "NEMESIS_REFINED_FIRST_DOUBLING_STRICT_MATCHED.json"
        ).read_text()
    )
    assert gate["gate"] and gate["selfgate"]
    for name, lane in book["lanes"].items():
        raw = json.loads((HERE / (name + ".json")).read_text())
        rows = raw["rows"]
        if lane["n"] == 480:
            for prev, r in zip(old[lane["lane"]], rows, strict=True):
                assert r["sha"] == prev["sha"]
                for key, source in (
                    ("level", "F"),
                    ("v", "v_F"),
                    ("E", "E"),
                    ("q", "flux"),
                    ("Dr", "Dr"),
                    ("Da", "Da"),
                ):
                    np.testing.assert_allclose(
                        r["F"][key], prev[source], atol=1.0e-10, rtol=1.0e-12
                    )
        w = weights(np.array([r["t"] for r in rows]))

        def integral(f, w=w, rows=rows):
            return w @ np.array([f(r, r["F"]) for r in rows])

        total = lane["simpson"]["total"]
        signed = integral(lambda r, f: r["signed"])
        s = integral(lambda r, f: r["w"] * (f["q"] - 0.75 * f["Da"] - f["v"] - f["m"]))
        price = integral(
            lambda r, f: r["w"] * (f["Dr"] + 0.25 * f["Da"] - f["m"]) - r["wp"] * f["E"]
        )
        np.testing.assert_allclose(
            [signed, s, price + lane["edge"]],
            [total[key] for key in ("input", "gamma", "balance")],
            rtol=2e-13,
        )
        assert (
            abs(
                raw["fresh2"]
                + raw["cross"] / 2
                - raw["signed_endpoint"] * np.sqrt(raw["Zb"])
            )
            < 1e-8
        )
        assert lane["signed_endpoint"] > lane["minimum"]
        assert lane["dense"]["max_p_a"] < lane["threshold"] and lane["min_ratio"] > 1.5
        assert not lane["fast"] and lane["simpson"]["rest"]["clock"] == 0
        assert (
            abs(lane["dense"]["growth"] - 0.5 * np.log(raw["Zb"] / rows[0]["Z"])) < 1e-9
        )
        assert abs(total["stable_defect"]) < 1e-7
        assert all(r["pressure_norm"] > 0 for r in rows)
    print("four quadratures, pressures, controls and endpoint projections checked")


def centered():
    rng = np.random.default_rng(591)
    # Construct h with the prescribed projection, no approximation to the NS trajectory.
    for _ in range(300):
        u, L, v, h = rng.normal(size=(4, 9))
        if u @ L >= 0:
            L = -L
        h -= u * (u @ h) / (u @ u)
        if h @ L <= 0:
            h = -h
        U, Z, A = u @ u, -u @ L, L @ L
        k = Z**2 / (U * A)
        r = 1 + rng.uniform(0, 20)
        nu = (h @ L) / (A * r)
        beta = (1 - k) / r
        ht = h - nu / beta * (L + Z / U * u)
        T = rng.normal()
        D = T + nu * (L @ v)
        Q = h @ v
        # The model for -2 L_f is u.V, with no sign claim for random data.
        stable = (1 - beta) * Q + nu * Z / U * (u @ v) + beta * (ht @ v)
        np.testing.assert_allclose(stable, Q + T - D, atol=1e-12)
        assert max(abs(ht @ u), abs(ht @ L)) < 1e-11
    print("300 independent centered projection identities checked")


def increments():
    """Compare (18) in physical increments and FFT differentiation on a torus."""
    rng = np.random.default_rng(42)
    n = 9
    shape = (n, n, n)
    axes = (1, 2, 3)
    k = np.array(np.meshgrid(*([np.fft.fftfreq(n, 1 / n)] * 3), indexing="ij"))
    k2 = (k * k).sum(axis=0)
    coeff = np.fft.fftn(rng.normal(size=(3, *shape)), axes=axes)
    coeff *= np.max(abs(k), axis=0) <= 2
    coeff -= k * (k * coeff).sum(axis=0) / np.maximum(k2, 1)

    def back(c):
        return np.fft.ifftn(c, axes=axes).real

    u = back(coeff)
    G = sum(u[i] * back(1j * k[i] * coeff) for i in range(3))
    # No alias into any tested mode from the cubic product, 3*2 < 9.
    for lag in (0.001, 0.1, 0.5):
        mu = k2**2 * np.exp(-2 * lag * k2)
        direct = -(G * back(mu * coeff)).sum() / n**3
        kernel = back(1j * k * mu)  # includes the averaging factor for the shift sum
        cubic = 0.0
        for shift in np.ndindex(*shape):
            du = np.roll(u, tuple(-i for i in shift), axis=axes) - u
            m3 = (du * (du * du).sum(axis=0)).mean(axis=axes)
            cubic -= kernel[(slice(None), *shift)] @ m3 / 4
        assert abs(direct) > 1e-6
        np.testing.assert_allclose(cubic, direct, atol=1e-13, rtol=1e-12)
    print("three nonzero signed cubic increment tests checked")


def clocks():
    """Synthetic piecewise log-linear clocks, not velocity fields."""
    rng = np.random.default_rng(318)
    lam = np.log(2)
    for _ in range(250):
        # Split one doubling into record pieces separated by complete drawdowns.
        growth = rng.dirichlet(np.ones(7)) * lam
        d = rng.uniform(0.001, 0.1, 7)
        dtau = growth / (2 * d)
        B = dtau.sum()
        assert growth[d >= lam / (4 * B)].sum() >= lam / 2 - 1e-14
        assert dtau[d <= lam / B].sum() >= B / 2 - 1e-14
        # Jensen step in (19) with C_S = 1.
        assert (
            growth @ (d ** (4 / 3)) >= 2 * (lam / 2) ** (7 / 3) * B ** (-4 / 3) - 1e-14
        )
        # Backwards from U_end >= 1/2, in units nu = Z_j = C_S = 1.
        Zbeg = np.exp(np.cumsum(growth) - growth)
        U = 0.5 + rng.uniform()
        on, debit = 0.0, 0.0
        for i in reversed(range(len(growth))):
            # -U' dt = 2 dτ/Z. Integrate with piecewise constant d on each rise.
            loss = -np.expm1(-growth[i]) / (d[i] * Zbeg[i])
            on += 0.5 * np.log1p(loss / U)
            debit += loss
            U += loss
            if i:
                U += rng.exponential()  # arbitrary additional loss off records
        assert on <= 0.5 * np.log1p(2 * debit) + 1e-14
        assert debit <= 2 * B + 1e-14
    print("250 disconnected scalar record tests checked")


if __name__ == "__main__":
    compare()
    centered()
    increments()
    clocks()
