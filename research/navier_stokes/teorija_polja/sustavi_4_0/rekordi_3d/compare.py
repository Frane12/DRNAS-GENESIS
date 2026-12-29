"""Check the replication against the saved runs. Tolerances are for regression only."""

import json
from pathlib import Path
import sys
import zipfile, io
import numpy as np


def summarize(base, name):
    s = json.loads((base / (name + ".zip.audit.json")).read_text())
    if s["status"] != "COMPLETE":
        raise RuntimeError(name)
    data = {"Zpp_initial": s["fields"][0]["Zpp"], "Z_end": s["fields"][-1]["Z"]}
    if name.startswith("control_"):
        return data
    a, b = s["fields"][1:3]

    def flux(f, sign):
        return next(
            r["transfer"]
            for r in f["donors"] + f["receivers"]
            if r["k"] == [1, 2 * sign, 0]
        )

    with zipfile.ZipFile(base / (name + ".zip")) as z:
        records = np.genfromtxt(
            io.BytesIO(z.read("records.csv")), names=True, delimiter=","
        )
    for sign in (-1, 1):
        if not (flux(a, sign) > 0 > flux(b, sign)):
            raise ValueError(f"{name}: transfer change not observed")
    if len(s["records"]) != 3 or not (
        s["pairs"][2]["W_three"] < 0 and s["pairs"][2]["W_tangent"] < 0
    ):
        raise ValueError(f"{name}: record or work regression")
    data.update(
        times=s["records"],
        Zpp_hits=[a["Zpp"], b["Zpp"]],
        Q4_hits=[a["Q4"], b["Q4"]],
        pressure_rate_rms_hits=[
            a["pressure_derivative_rms"],
            b["pressure_derivative_rms"],
        ],
        F_120=[flux(a, 1), flux(b, 1)],
        F_1m20=[flux(a, -1), flux(b, -1)],
        W_4_8=[s["pairs"][2]["W_three"], s["pairs"][2]["W_tangent"]],
        max_W_defect=max(abs(r["defect"]) for r in s["pairs"]),
        max_energy_residual=s["max_energy_residual"],
        max_divergence=s["max_divergence"],
        max_outer_Z_fraction=s["max_tail"],
        action=records["integral_N2"][1:].tolist(),
        reverse_action=records["integral_R2"][1:].tolist(),
    )
    for k in s["stages"][0]:
        data[k] = [r[k] for r in s["stages"]]
    return data


def measurements(base):
    return {
        f.name.split(".")[0]: summarize(base, f.name.split(".")[0])
        for f in sorted(base.glob("*.zip.audit.json"))
        if f.name.startswith(("control_", "shear_"))
    }


if __name__ == "__main__":
    ref = json.loads(Path(__file__).with_name("reference.json").read_text())
    if sys.argv[2] == "quick":
        ref = {
            k: v
            for k, v in ref.items()
            if k.startswith("control_") or k == "shear_32_1"
        }
    for name, measured in ref.items():
        new = summarize(Path(sys.argv[1]), name)
        for key in measured:
            np.testing.assert_allclose(
                new[key], measured[key], rtol=2e-6, atol=1e-8, err_msg=name + " " + key
            )
        print(name, "PASS")
