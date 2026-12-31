"""Audit the archived native 80 half-step pressure split at the same time nodes."""

import numpy as np

from fields import DATA, sha, write
from histories import dump
from stress import src


def run():
    archive = {}
    for lane in ("n80half", "signed80half", "signed80split"):
        path = src / lane / "history.csv"
        archive[lane] = np.genfromtxt(path, delimiter=",", names=True)
    b = archive["signed80split"]
    for other in archive.values():
        for name in other.dtype.names:
            np.testing.assert_array_equal(other[name], b[name])
    assert len(b) == 333
    conv, press, visc, iso, dev, dp, fp, yp = [
        b[k]
        for k in (
            "Pdot_conv_cut",
            "Pdot_pressure",
            "Pdot_visc",
            "Pdot_pressure_iso",
            "Pdot_pressure_dev",
            "Ddot",
            "Pdot",
            "Ydot",
        )
    ]
    np.testing.assert_allclose(iso + dev, press, rtol=1.0e-12)
    np.testing.assert_allclose(conv + press + visc - dp, yp, rtol=1.0e-13)
    # Endpoint differences. Each difference retains the native cutoff convention.
    x = dict(
        advective=conv,
        pressure=press,
        pressure_trace=iso,
        pressure_deviatoric=dev,
        viscosity_on_F=visc,
        minus_Dp=-dp,
        Fp=fp,
        Yp=yp,
    )
    d = {k: np.diff(v) for k, v in x.items()}
    closure = d["advective"] + d["pressure"] + d["viscosity_on_F"] + d["minus_Dp"] - d["Yp"]
    assert np.abs(closure).max() < 1.0e-6
    m = int(yp.argmin())
    assert np.all(d["Yp"][:m] < 0) and np.all(d["Yp"][m:] > 0)
    assert np.all(d["advective"][m:] > 0)
    for k in ("pressure", "viscosity_on_F", "minus_Dp"):
        assert np.all(d[k] < 0)
    nodes = dict(
        conv_min=int(conv.argmin()), Fp_min=int(fp.argmin()), Yp_min=m, dev_max=int(dev.argmax())
    )
    times = {k: b["t"][v] for k, v in nodes.items()}
    assert list(nodes.values()) == [63, 165, 166, 177]
    totals = {k: v[-1] - v[m] for k, v in x.items()}
    out = dict(
        sha256={k: sha((src / k / "history.csv").read_bytes()) for k in archive},
        nodes=nodes,
        times=times,
        changes_after_minimum=totals,
        post_min_intervals=len(yp) - m - 1,
        max_defect=abs(closure).max(),
    )
    dump(DATA / "stress_feedback.json", out)
    write(
        DATA / "stress_feedback.csv",
        [
            dict(
                i=i,
                lo=b["t"][i],
                hi=b["t"][i + 1],
                **{k: v[i] for k, v in d.items()},
                error=closure[i],
            )
            for i in range(len(yp) - 1)
        ],
    )
    print("Signed pressure changes", out["post_min_intervals"], times)


if __name__ == "__main__":
    run()
