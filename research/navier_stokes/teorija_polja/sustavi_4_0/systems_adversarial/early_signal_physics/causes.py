"""Two exact readings of the same instantaneous rate, without evolving a state."""

from compare import check, keys, load
from histories import DATA, dump


def source_splits():
    a = load("fields.csv").sort_values(keys).reset_index(drop=True)
    b = a[["run", "case", "j", "t", "F", "D", "Y", "Fp", "Dp", "Yp", "Lp"]].copy()
    # I + O + S is a split along a material trajectory. No normalization at zeros.
    b["omega_intensity"] = (
        2 * a.Fp_parallel + (a.Fp_nu_omega - a.rot_nu) + (a.Fp_cut_omega - a.rot_cut)
    )
    b["omega_turn"] = a.orientation
    b["material_strain"] = (
        -a.Fp_parallel - a.Fp_turn + a.Fp_pressure + a.Fp_nu_strain + a.Fp_cut_strain
    )
    b["longitudinal"] = a.Fp_pressure
    b["transverse"] = a.Tp_pressure
    b["V"] = a.Dp_strain
    b["B"] = a.Dp_transport
    b["diffusion"] = a.Dp_diffusion
    check(b.omega_intensity + b.omega_turn + b.material_strain, b.Fp)
    check(b.V + b.B + b.diffusion, b.Dp)
    b.to_csv(DATA / "material.csv", index=False, float_format="%.16g")
    w = b.groupby(["run", "case"]).shift(-1)
    out = b.loc[:, keys].copy()
    out["lo"] = b.t
    out["hi"] = w.t
    for name in ("Lp", "Yp", "Y", "Fp"):
        out[name + "_down"] = (b[name] > 1e-9) & (w[name] < -1e-9)
    for name in (
        "F",
        "D",
        "Y",
        "Fp",
        "Dp",
        "Yp",
        "omega_intensity",
        "omega_turn",
        "material_strain",
        "longitudinal",
        "transverse",
        "V",
        "B",
        "diffusion",
    ):
        out["delta_" + name] = w[name] - b[name]
    use = (b.F > 1.0e-9) & (w.F > 1.0e-9)
    x = out.loc[use].copy()
    left = b.loc[use]
    right = w.loc[use]
    for k in ("F", "D"):
        p = k + "p"
        x["rate_" + k + "_change"] = right[p] / right[k] - left[p] / left[k]
        x["rate_" + k + "_numerator"] = x["delta_" + p] / right[k]
        x["rate_" + k + "_denominator"] = -left[p] / left[k] * x["delta_" + k] / right[k]
        check(
            x["rate_" + k + "_change"],
            x["rate_" + k + "_numerator"] + x["rate_" + k + "_denominator"],
        )
    x.to_csv(DATA / "rate_changes.csv", index=False, float_format="%.16g")
    r = x.loc[x.Lp_down]
    assert len(r) == 21 and sum(r.delta_omega_turn < 0) == 21
    print(
        "L changes with rising Fp, Dp, Yp, omega intensity and strain contributions:",
        [
            (k, int((r["delta_" + k] > 0).sum()))
            for k in ("Fp", "Dp", "Yp", "omega_intensity", "material_strain")
        ],
    )
    print(
        r[r.run == "n48d1"][
            [
                "case",
                "delta_omega_intensity",
                "delta_omega_turn",
                "delta_material_strain",
                "delta_Fp",
                "delta_Dp",
                "delta_Yp",
            ]
        ].to_string(index=False)
    )


def known_taylor():
    from json import loads

    q = loads((DATA / "original.json").read_text())
    a = load("original_turns.csv")
    result = []
    for run in ("tg32", "tg48"):
        zmax = q[run]["z_sample_peak"]
        for r in a[(a.run == run) & (a.id == 16)].itertuples():
            # Cauchy applied to omega and -Delta omega. Upper bound on Z at nodes.
            qmin = r.D**2 / zmax
            vb = r.Dp + qmin
            assert vb > 0 and r.Dp > 0
            result.append(
                dict(
                    run=run,
                    t=r.lo,
                    source="turns",
                    diffusion_magnitude_min=qmin,
                    gradient_source_min=vb,
                    at_least_one_channel_min=vb / 2,
                )
            )
    t = q["rounded_text_only"][1]
    qmin = t["D_approx"] ** 2 / q["tg48"]["z_sample_peak"]
    vb = t["Dp_approx"] + qmin
    result.append(
        dict(
            run="tg48",
            t=t["t"],
            source="rounded_text_approx",
            diffusion_magnitude_min=qmin,
            gradient_source_min=vb,
            at_least_one_channel_min=vb / 2,
        )
    )
    dump(DATA / "original_gradient_sources.json", result)


if __name__ == "__main__":
    source_splits()
    known_taylor()
