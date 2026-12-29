"""Compare the later independent activation audit with the frozen measurements."""

import sys
import subprocess
from common import OUT, HERE, json, np, save, Path

if __name__ == "__main__":
    a = HERE.parent / "activation_audit"

    def run(script, *args):
        return subprocess.check_output(
            [sys.executable, "-B", str(a / script), *args], cwd=a, text=True
        )

    stats = json.loads(
        run(
            "audit_n320_spectral.py",
            str(Path(sys.argv[1]).resolve() / "N320-primary.zip"),
        )
    )
    jet = json.loads(run("blind_rational.py").split("EXACT ")[-1])
    locked = json.loads((a / "blind_lock.json").read_text())
    np.testing.assert_allclose(
        jet["Zjets_normalized"],
        locked["Z_derivatives_0_through_5"],
        rtol=1e-11,
        atol=0.0,
    )
    d = json.loads((OUT / "transition.json").read_text())["N320-primary"]
    for p, r in zip(stats["rows"], d["samples"], strict=True):
        np.testing.assert_allclose(
            [r[k] for k in ["t", "Z", "half", "D", "transfer", "visc"]],
            [p[i] for i in [0, 1, 3, 5, 6, 7]],
            rtol=1e-10,
            atol=0.0,
        )
    s = d["hits"][-1]["memory"]["simpson"]
    np.testing.assert_allclose(
        [stats["nu2_int_Ddell_ell_quad"], stats["nu2_net"]],
        [s["D"], s["J"]],
        rtol=1e-11,
        atol=0.0,
    )
    save("audit_49f96b9.json", dict(archive=stats, jet=jet))
