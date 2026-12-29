"""Recompute the finite panels, earlier jets, all 60 N320 cuts and controls."""

import csv, subprocess, sys
from fractions import Fraction as Q
from common import *
from scipy.integrate import trapezoid


def run(path, *args):
    return subprocess.check_output(
        [sys.executable, "-B", str(path), *args], cwd=path.parent, text=True
    )


def inherited():
    from importlib.util import module_from_spec, spec_from_file_location

    spec = spec_from_file_location("older", CUT / "jerk/check.py")
    old = module_from_spec(spec)
    spec.loader.exec_module(old)
    a = [
        r
        for name in old.NAMES
        for rule in (simpson, np.trapezoid)
        for r in old.prefixes(name, rule)
    ]
    ref = list(csv.DictReader((CUT / "jerk/prefixes.csv").open()))
    assert len(a) == len(ref) == 60
    for v, w in zip(a, ref):
        for k in w:
            if str(v[k]) != w[k]:
                np.testing.assert_allclose(
                    float(v[k]), float(w[k]), rtol=1e-12, atol=1e-20
                )
    old_controls = old.controls()
    ctrl = list(csv.DictReader((CUT / "jerk/controls.csv").open()))
    assert len(old_controls) == len(ctrl)
    for v, w in zip(old_controls, ctrl):
        for k in w:
            if str(v[k]) != w[k]:
                np.testing.assert_allclose(
                    float(v[k]), float(w[k]), rtol=1e-12, atol=1e-20
                )
    return dict(
        cuts=len(a),
        controls=len(ctrl),
        jump=run(CUT / "jerk/jump.py"),
        finals=[
            {
                k: row[k]
                for k in [
                    "Gamma_direct",
                    "Gamma_storage",
                    "Gamma_JF2",
                    "Gamma_joint",
                    "W_direct",
                    "W_JF4",
                ]
            }
            for row in a[14::15]
        ],
    )


def p4():
    guard = Q(1, 16000) - Q(1, 10**9)
    attempts = [
        Q(12522747777, 2 * 10**14),
        Q(62534367563, 10**15),
        Q(15623692483, 25 * 10**13),
    ]
    assert [x < guard for x in attempts] == [False, False, True]
    head = guard - Q(62494816933, 10**15)
    assert head == Q(4183067, 10**15)
    p = DYN / "causal_segment7/P4_SIGNED_2273_EXACT_AUDIT_ARCHIVE.md"
    audit = json.loads(p.read_text().split("```json")[1].split("```")[0])
    assert audit["verified_prefix_rows"] == 2270
    return dict(
        signed_prefix=audit["chain_terminal"],
        before=[str(guard - x) for x in attempts],
        headroom=str(head),
        tagged_t=str(Q(2273, 10000) + Q(1, 40000)),
    )


def history():
    data = json.loads(
        (NS.parent / "DRNAS_EXTREME_RELATIVE_HISTORY_2026-12-26.json").read_text()
    )
    out = {}
    for tag in ["N384-primary", "N384-half", "N448-spatial"]:
        s = data[tag]["summary"]
        vals = []
        for r in [s["first"], s["last"]]:
            u, z, a, b = 2 * r["E"], r["Z"], r["A"], r["B"]
            g = u * a - z**2
            ell = (u * b - z * a) / g
            j = r["GA"] - ell * r["P"]
            np.testing.assert_allclose(
                [j, 2 * g * j, -j / (ell * r["P"])],
                [r["J"], r["Gamma"], r["r"]],
                rtol=1e-10,
            )
            vals.append([r["t"], -j / (ell * r["P"])])
        out[tag] = vals
    mac = json.loads((SAT / "dynamic-analysis/same-flow-delta.json").read_text())
    for r in mac:
        nu = r["nu"]
        P, D, Z, B, E = [r[k] for k in ["P", "D", "Z", "B", "E"]]
        C = D / nu - Z**2 / (2 * E)
        res = 1 - 4 * nu * P / B + 4 * nu**2 * C / B
        np.testing.assert_allclose(
            [res, P - D, r["P"] / E - 2 * nu * C / (2 * E)],
            [r["delta"], r["H"], r["mprime"]],
            rtol=1e-8,
            atol=1e-12,
        )
    out["MAC"] = [
        dict(t=r["t"], H=r["H"], delta=r["delta"], source=r["source"])
        for r in mac
        if "zip" in r["source"]
    ]
    return out


def tao():
    path = SAT / "tao_structural"
    # Structural control ONLY. Never insert F in an NS trajectory.
    from importlib.util import module_from_spec, spec_from_file_location

    spec = spec_from_file_location("ctrl", path / "tao_table1_discrimination.py")
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    data = {}
    for key in ["mixed_N64_full", "mixed_N80_fixed_h0_full"]:
        d = json.loads((path / (key + ".json")).read_text())
        assert len(m.coefficients(1.2, 0.25, 1.4)) == 16
        assert set(m.symbolic_audit().values()) == {"0"}
        if "symbolic_cubic_audit" in d:
            assert m.symbolic_audit() == d["symbolic_cubic_audit"]
        assert m.audit(m.coefficients(1.2, 0.25, 1.4)) == d["coeff_audit"]
        assert m.audit(m.coefficients(1.2, 0.25, 1.4, True)) == d["literal_table_audit"]
        vals = []
        for r in d["runs"]:
            a = r["diagnostics"]

            def arr(k):
                return np.array([s[k] for s in a])

            def q(k):
                return trapezoid(arr("w") * arr(k), x=arr("t"))

            b = trapezoid(arr("memcoeff"), x=np.log(arr("M") / a[0]["Z"]))
            work = q("Fcritical") if r["model"] == "TAO" else 0
            net = q("P") - b - q("D3h") + q("GalCorr") + q("viscDef") + work
            err = a[-1]["w"] * a[-1]["S"] - a[0]["S"] - net
            np.testing.assert_allclose(
                [err, work],
                [r["storage_closure_defect"], r["F_work_weighted"]],
                atol=1e-17,
            )
            vals.append([r["model"], r["dt"], work, err])
        assert d["runs"][0]["initial_sha"] == d["runs"][1]["initial_sha"]
        data[key] = vals
    return data


if __name__ == "__main__":
    out = dict(
        LYAP=run(NS / "lyap02/lyap02_ns_test.py"),
        P4=p4(),
        jerk=inherited(),
        history=history(),
        tao=tao(),
    )
    for script, ref in [
        ("optimal_recharge", "panel"),
        ("quadratic_panel", "quadratic_panel"),
    ]:
        a = json.loads(run(SAT / (script + ".py")))
        b = json.loads((SAT / (ref + ".json")).read_text())
        assert a == b
        out[ref] = dict(
            cases=len(a["cases"]), verdicts=[c["verdict"] for c in a["certificates"]]
        )
    if "--check" in sys.argv:
        prior = json.loads((OUT / "replay.json").read_text())
        for data in (out, prior):
            data["LYAP"] = data["LYAP"].split("elapsed seconds")[0]
        assert json.loads(json.dumps(out)) == prior
        print("PASS: inherited panels, signs, all archived cuts and controls.")
    else:
        save("replay.json", out)
