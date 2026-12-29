"""Post-lock MIX: signed remainder of the failed forecast, no refit."""

from evolve import Grid, F, inv, cross
from common import OUT, np, json, save, simpson


def measure(n, steps):
    g = Grid(n, 0.02)
    a = g.begin("MIX")
    initial = a.copy()
    k, l = g.k, g.l
    h = 0.4 / steps
    src = json.loads((OUT / "predictions.json").read_text())["MIX"]
    # Untruncated mode outputs of the first three derivatives fit in 48^3
    # at t=0 (initial component cutoff 3, at third order <=12).
    omega = lambda b: inv(1j * cross(k, b))

    def jets(a, full=False):
        proj = lambda b: (b - k * np.sum(k * b, axis=0) * g.inv) * (
            1 if full else g.mask
        )
        u = inv(a)
        o = omega(a)
        v = proj(F(cross(u, o))) - g.nu * l * a
        w = inv(v)
        z = omega(v)
        j = proj(F(cross(w, o) + cross(u, z))) - g.nu * l * v
        b = (
            proj(F(cross(inv(j), o) + 2 * cross(w, z) + cross(u, omega(j))))
            - g.nu * l * j
        )
        first = g.zp(a, v)
        second = g.zp(a, j) + 2 * g.Z(v)
        third = g.zp(a, b) + 3 * g.zp(v, j)
        return v, np.array([first, second, third])

    rows = []
    full0 = jets(a, True)[1].tolist() if n >= 32 else None
    for i in range(steps + 1):
        t = i * h
        v, jet = jets(a)
        # Compare actual P and viscous cost to their frozen linear trends.
        nv = v + g.nu * l * a
        P = np.vdot(l * a, nv).real
        loss = g.nu * np.vdot(l * a, l * a).real
        loss_prime = 2 * g.nu * np.vdot(l * a, l * v).real
        if not i:
            P0 = P
            Pp = jet[1] / 2 + loss_prime
            L0 = loss
            Lp = loss_prime
            np.testing.assert_allclose(jet[:2], [src["Zp"], src["Zpp"]], atol=1e-12)
        pred = src["Zp"] + src["Zpp"] * t
        old = initial * np.exp(-g.nu * l * t)
        pdef = 2 * (P - P0 - Pp * t)
        ddef = -2 * (loss - L0 - Lp * t)
        assert abs(pdef + ddef - (jet[0] - pred)) < 1e-11
        rows.append(
            dict(
                t=t,
                Z=g.Z(a),
                Zp=jet[0],
                Zpp=jet[1],
                Zppp=jet[2],
                prediction=pred,
                signed_P=pdef,
                signed_visc=ddef,
                old=g.Z(old),
                fresh=g.Z(a - old),
                interaction=g.zp(old, a - old),
            )
        )
        if i < steps:
            a = g.step(a, h, v)
    r = np.array([v["Zppp"] for v in rows])
    t = np.array([v["t"] for v in rows])
    for i, row in enumerate(rows):
        value = simpson((row["t"] - t[: i + 1]) * r[: i + 1], x=t[: i + 1])
        row.update(remainder=value, defect=row["Zp"] - row["prediction"] - value)
    tc = src["predicted"]
    root_integral = simpson(
        (tc - np.r_[t[t < tc], tc]) * np.r_[r[t < tc], np.interp(tc, t, r)],
        x=np.r_[t[t < tc], tc],
    )
    return dict(
        n=n,
        steps=steps,
        unrestricted_initial=full0,
        Zp_at_predicted_root=np.interp(tc, t, [a["Zp"] for a in rows]),
        remainder_at_predicted_root=root_integral,
        max_Zp=max(a["Zp"] for a in rows),
        rows=rows,
    )


if __name__ == "__main__":
    data = {}
    for n, s in [(24, 40), (24, 80), (32, 80), (48, 80)]:
        row = measure(n, s)
        prior = {(24, 40): "base", (24, 80): "half", (32, 80): "space"}.get((n, s))
        if prior:
            saved = json.loads((OUT / ("MIX_" + prior + ".json")).read_text())
            np.testing.assert_allclose(
                [r["Zp"] for r in row["rows"]],
                [r["Zp"] for r in saved["rows"]],
                atol=1e-12,
            )
        data[str((n, s))] = row
        print(n, s, row["rows"][-1], row["Zp_at_predicted_root"], flush=True)
    save("mix_remainder.json", data)
