"""Independent check of a DRNAS Rekordi ZIP. Usage: python audit.py RUN.zip
Requires Python >=3.10, NumPy >=2.0. No extraction. For larger grids allow RAM.
"""

import csv, hashlib, io, json, sys, zipfile
from pathlib import Path
import numpy as np


def audit(source):
    z = zipfile.ZipFile(source) if str(source).lower().endswith(".zip") else None

    def read(name):
        if "/" in name or "\\" in name or name in (".", ".."):
            raise ValueError("filename")
        return z.read(name) if z else (Path(source) / name).read_bytes()

    if z:
        names = z.namelist()
        assert len(set(names)) == len(names)
        expected = {}
        for line in read("SHA256SUMS").decode().splitlines():
            sha, name = line.split("  ", 1)
            assert name not in expected
            expected[name] = sha
        assert set(expected) == set(names) - {"SHA256SUMS"}
        for name, sha in expected.items():
            assert hashlib.sha256(read(name)).hexdigest() == sha

    def table(name):
        return list(csv.DictReader(io.StringIO(read(name + ".csv").decode())))

    def numbers(name):
        return np.genfromtxt(
            io.BytesIO(read(name + ".csv")), delimiter=",", names=True, ndmin=1
        )

    def parameters(name):
        return dict(
            line.split("=", 1)
            for line in read(name + ".txt").decode().splitlines()
            if "=" in line
        )

    p = parameters("parameters")
    summary = parameters("summary")
    K, n, nu = int(p["K"]), int(p["N"]), float(p["nu"])
    assert K == (n - 1) // 3 and 16 <= n <= 160 and 0 < nu < 1
    h = numbers("history")
    b = numbers("bands").reshape((-1, 7))
    records = numbers("records")
    assert (
        len(records) == 1 + int(summary["records"])
        and len(h) == int(summary["steps"]) + 1
    )
    assert np.all(np.diff(h["t"]) > 0) and h["t"][0] == 0
    assert summary["status"] in {"COMPLETE", "STOPPED"}
    if summary["status"] == "COMPLETE":
        assert abs(h["t"][-1] - float(p["target"])) < 2e-13
    np.testing.assert_array_equal(h["k"], np.arange(len(h)))
    np.testing.assert_array_equal(b["band"], np.tile(np.arange(7), (len(h), 1)))
    np.testing.assert_array_equal(b["t"], np.repeat(h["t"][:, None], 7, axis=1))
    np.testing.assert_allclose(np.diff(h["t"]), h["dt"][1:], atol=1e-14)
    np.testing.assert_allclose(h["Z"] / h["Z"][0], h["Z_ratio"], atol=1e-12)
    np.testing.assert_allclose(
        records["target_Z"], h["Z"][0] * 2.0 ** np.arange(len(records)), atol=1e-12
    )
    expected_fields = ["record_%d.f64" % j for j in range(len(records))] + ["end.f64"]
    assert [r["file"] for r in table("fields")] == expected_fields
    np.testing.assert_array_equal(numbers("fields")["k"], [*records["k"], len(h) - 1])
    np.testing.assert_array_equal(np.flatnonzero(h["record"] >= 0), records["k"])
    for s in records[1:]:
        assert s["lo_Z"] < s["target_Z"] <= s["hi_Z"]
        assert s["lo_t"] < s["hi_t"] and s["hi_t"] == s["t"]
        assert np.max(h["Z"][: int(s["k"])]) < s["target_Z"]
    np.testing.assert_allclose(h["Y"], 2 * (h["P"] - h["D"]), atol=2e-10)
    np.testing.assert_allclose(h["N2"] - h["R2"], 2 * nu * h["Y"], atol=2e-10)
    for k, j in [
        ("N2", "N2"),
        ("R2", "R2"),
        ("F", "energy_flux"),
        ("U", "U"),
        ("Z", "Z"),
        ("Zdot", "Y"),
    ]:
        np.testing.assert_allclose(b[k].sum(axis=1), h[j], atol=1.0e-10)
    # Work on a grid of length 3K+1. Recompute the signed
    # nonlinearity by differentiation of the conservative flux u_i u_j.
    g = np.arange(-K, K + 1)
    kz, ky, kx = np.meshgrid(g, g, np.arange(K + 1), indexing="ij", sparse=True)
    k = [kx, ky, kz]
    l = kx**2 + ky**2 + kz**2
    mult = np.where(kx == 0, 1.0, 2.0)
    a = 3 * K + 1
    ix = np.ix_(g % a, g % a, np.arange(K + 1))
    axes = (0, 1, 2)

    def phys(x):
        arr = np.zeros((a, a, a // 2 + 1), complex)
        arr[ix] = x
        return np.fft.irfftn(arr, s=(a,) * 3, axes=axes, norm="forward")

    def convection(x, v=None):
        out = np.zeros_like(x)
        u = [phys(t) for t in x]
        if v is not None:
            w = [phys(t) for t in v]
        for i in range(3):
            for j in range(i + 1):
                product = u[i] * u[j] if v is None else u[i] * w[j] + u[j] * w[i]
                r = -1j * np.fft.rfftn(product, norm="forward")[ix]
                out[i] += k[j] * r
                if i != j:
                    out[j] += k[i] * r
        p = -1j * sum(m * t for m, t in zip(k, out)) / np.maximum(l, 1)
        for i in range(3):
            out[i] -= 1j * k[i] * p
        return out, p

    def ip(x, y, weight=1):
        return (np.sum((x.conj() * y).real, axis=0) * mult * weight).sum()

    checked = []
    stages = []
    previous = None
    # Only one representative of each conjugate pair for the donor list.
    selected = (kx > 0) | ((kx == 0) & ((ky > 0) | ((ky == 0) & (kz > 0))))

    def leaders(u, N):
        transfer = 2 * np.sum((u.conj() * N).real, axis=0)

        def pick(sign):
            merit = np.where(selected, sign * transfer, -np.inf)
            loc = np.argsort(merit.ravel())[-6:][::-1]
            return [
                dict(k=[int(x), int(y - K), int(z - K)], transfer=transfer[z, y, x])
                for z, y, x in zip(*np.unravel_index(loc, merit.shape))
                if merit[z, y, x] > 1e-13
            ]

        return dict(donors=pick(-1), receivers=pick(1))

    def transition(x, y, duration):
        decay = np.exp(-nu * duration * l)
        F = y - decay * x
        inherited = ip(decay * x, decay * x, l)
        new = ip(F, F, l)
        cross = 2 * ip(decay * x, F, l)
        assert abs(inherited + new + cross - ip(y, y, l)) < 1e-8
        X, Y = ip(x, x), ip(y, y)
        overlap = np.sum(mult * np.abs(np.sum(x.conj() * y, axis=0)))
        alpha = np.arccos(min(1.0, overlap / np.sqrt(X * Y)))
        arc = (
            nu * (ip(y, y, l) - ip(x, x, l))
            + (Y * alpha**2 + 2 * (np.sqrt(X) - np.sqrt(Y)) ** 2) / duration
        )
        return dict(
            inherited_Z=inherited,
            renewal_Z=new,
            cross_Z=cross,
            angle_lower=alpha,
            action_arc_lower=arc,
        )

    def field(name):
        v = np.frombuffer(read(name), "<c16").reshape(2 * K + 1, 2 * K + 1, K + 1, 4)
        return np.moveaxis(v, -1, 0)

    for file in table("fields"):
        row = h[int(file["k"])]
        spec = field(file["file"])
        u = spec[:3]
        np.testing.assert_allclose(
            spec[:, ::-1, ::-1, 0], spec[:, :, :, 0].conj(), atol=1.0e-11
        )
        assert float(file["t"]) == row["t"] and float(file["Z"]) == row["Z"]
        np.testing.assert_allclose(sum(m * t for m, t in zip(k, u)), 0, atol=1e-10)
        np.testing.assert_allclose(spec[:, K, K, 0], 0, atol=1e-12)
        N, P = convection(u)
        np.testing.assert_allclose(P, spec[3], atol=1.0e-10)
        v = N - nu * l * u
        dN, dp = convection(u, v)
        j = dN - nu * l * v
        R = N - 2 * nu * l * u
        for band in range(7):
            mask = (l >= (4**band if band else 0)) & (l < 4 ** (band + 1))
            output = b[int(row["k"]), band]
            # Rebuild all seven shell observables on each stored state.
            physical = [
                ip(u, u, mask),
                ip(u, u, l * mask),
                ip(u, N, mask),
                ip(N, N, mask),
                ip(R, R, mask),
                ip(v, N, mask) + ip(u, dN, mask),
                2 * ip(u, v, l * mask),
            ]
            keys = ("U", "Z", "F", "N2", "R2", "Fdot", "Zdot")
            np.testing.assert_allclose(
                physical, [output[key] for key in keys], atol=1e-10, rtol=1e-8
            )
        Q4 = 2 * (ip(N, N, l) + ip(u, convection(u, N)[0], l))
        y2 = 2 * (ip(v, v, l) + ip(u, j, l))
        obs = np.array([ip(u, u), ip(u, u, l), 2 * ip(u, v, l), y2, ip(N, N)])
        np.testing.assert_allclose(
            obs, [row[x] for x in ("U", "Z", "Y", "Zpp", "N2")], rtol=1e-8, atol=1.0e-9
        )
        if file["file"].startswith("record_"):
            if previous is not None:
                stages.append(transition(previous, u, row["t"] - previous_t))
            previous, previous_t = u, row["t"]
        checked.append(
            dict(
                file=file["file"],
                **leaders(u, N),
                Z=obs[1],
                Zpp=y2,
                Q4=Q4,
                pressure_error=float(np.max(abs(P - spec[3]))),
                pressure_derivative_rms=float(np.sqrt(np.sum(mult * abs(dp) ** 2)))
            )
        )
    out = []
    rows = table("pairs")
    assert len(rows) == 7 * max(0, len(records) - 2)
    for r in range(2, len(records)):
        u, x, y = [field("record_%d.f64" % j)[:3] for j in [r - 2, r - 1, r]]
        i, j, m = records["k"][r - 2 : r + 1].astype(int)
        t = h["t"][i : m + 1]
        D, H = h["t"][j] - h["t"][i], h["t"][m] - h["t"][j]
        tent = np.minimum((t - t[0]) / D, (t[-1] - t) / H)
        for band in range(7):
            mask = (l >= (4**band if band else 0)) & (l < 4 ** (band + 1))
            J = ip(x, (x - u) / D - (y - x) / H, mask)
            q = (ip(x - u, x - u, mask) / D + ip(y - x, y - x, mask) / H) / 2

            def integrate(v):
                return np.trapezoid(v, t)

            d = (
                J
                - q
                + nu
                * (
                    np.trapezoid(b["Z"][j : m + 1, band], h["t"][j : m + 1]) / H
                    - np.trapezoid(b["Z"][i : j + 1, band], h["t"][i : j + 1]) / D
                )
            )
            W = d + integrate(tent * b["R2"][i : m + 1, band])
            direct = integrate(
                tent
                * (
                    2 * nu * b["Zdot"][i : m + 1, band]
                    - b["Fdot"][i : m + 1, band]
                    + b["R2"][i : m + 1, band]
                )
            )
            row = rows[(r - 2) * 7 + band]
            np.testing.assert_allclose(
                [J, q, W, direct],
                [float(row[key]) for key in ("J", "q", "W_three", "W_tangent")],
                atol=1.0e-10,
            )
            out.append(
                dict(
                    record=r, band=band, W_three=W, W_tangent=direct, defect=W - direct
                )
            )
    if int(p["scene"]) in (2, 3):
        expect = 4425750980653 / 754654231800 + (9 if p["scene"] == "2" else -9)
        np.testing.assert_allclose(h["Zpp"][0], expect, atol=1.0e-10, rtol=0.0)
    if int(p["scene"]) == 5:
        np.testing.assert_allclose(h["Z"], 0.5 * np.exp(-2 * nu * h["t"]), atol=1e-9)
    if z:
        z.close()
    return dict(
        status=summary["status"],
        N=n,
        nu=nu,
        records=records["t"].tolist(),
        measurements=len(h),
        fields=checked,
        pairs=out,
        stages=stages,
        max_energy_residual=float(abs(h["energy_balance"]).max()),
        max_divergence=float(h["div_l2"].max()),
        max_tail=float(h["outer_Z_fraction"].max()),
        label="NUMERICAL_ONLY",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for arg in sys.argv[1:]:
        print(json.dumps(audit(arg), indent=2, allow_nan=False))
