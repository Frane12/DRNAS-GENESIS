"""Small independent and split-run checks for the adversarial experiment."""
import contextlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
import reference
import refine
from compare_fields import compare
from snapshot import projection_loss


class Checks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        s = reference.Grid(24)
        self.v, _ = reference.optimize(s, 3, 144, .0005, 2)
        np.savez(self.root / "initial.npz", v=self.v, n=24)

    def simulate(self, name, precision="f64", source=None, **extra):
        data = dict(n=32,nu=.0005,cfl=.25,T=.022,workers=1,precision=precision,minutes=5,
                    initial=self.root / "initial.npz",out=self.root / name,
                    resume=self.root / source if source else None)
        with contextlib.redirect_stdout(io.StringIO()):
            return refine.run(SimpleNamespace(**{**data,**extra}))

    def test_off_grid_and_legacy_restart(self):
        for precision in ("f64","f32"):
            full = self.simulate("full",precision)
            # Stop after three ordinary steps, without shortening an RK4 step.
            with patch.object(refine,"step",wraps=refine.step) as steps:
                with patch.object(refine.time,"monotonic",side_effect=lambda: 60.*steps.call_count):
                    half = self.simulate("partial",precision,minutes=2.5)
            self.assertEqual((half["status"],half["steps"]),("PARTIAL_TIME_BUDGET",3))
            self.assertLess(half["t"],.01)
            part = self.root / "partial"
            file = part / "checkpoint.npz"
            if precision == "f64":
                # Old archives store the four fields only, with trace.json alongside.
                with np.load(file) as f:
                    data = {k:f[k] for k in ("v","n","t","nu")}
                np.savez(file,**data)
                del half["field_sha256"]
                (part / "trace.json").write_text(json.dumps(half))
            else:
                # An interrupted external trace does not invalidate an embedded one.
                (part / "trace.json").write_text("{")
            resumed = self.simulate("resumed",precision,"partial")
            self.assertEqual((resumed["status"],resumed["steps"]),("COMPLETED",full["steps"]))
            self.assertEqual(resumed["rows"][2:],full["rows"][1:])
            np.testing.assert_array_equal(np.load(self.root/"full/checkpoint.npz")["v"],
                                          np.load(self.root/"resumed/checkpoint.npz")["v"])
            self.assertEqual(compare(self.root/"full",self.root/"resumed")["common_cube"]["relative_u_L2"],0.)
            for changes in (dict(cfl=.125),dict(n=34),dict(nu=.001),dict(T=half["t"])):
                with self.assertRaises(ValueError):
                    self.simulate("invalid",precision,"partial",**changes)

    def test_on_grid_and_corruption(self):
        self.simulate("full")
        self.simulate("first",T=.01)
        self.simulate("final",source="first")
        self.assertEqual(compare(self.root/"full",self.root/"final")["common_cube"]["relative_grad_u_L2"],0.)
        with self.assertRaises(ValueError):
            compare(self.root/"first",self.root/"final")
        path = self.root/"first/checkpoint.npz"
        with np.load(path) as f:
            state = dict(f)
        state["v"][1,1,1,1] *= -1
        np.savez(path,**state)
        with self.assertRaisesRegex(ValueError,"checksum"):
            self.simulate("invalid",source="first")

    def test_shared_modes(self):
        for n in (24,32):
            path = self.root/str(n)
            path.mkdir()
            g = refine.Grid(n,"f64",1)
            v = g.pad(self.v,reference.Grid(24))
            if n==32:
                v[0,0,-9,2] = 100.  # outside the common cube
            np.savez(path/"checkpoint.npz",n=n,nu=.0005,t=.12,v=v)
            (path/"trace.json").write_text(json.dumps(dict(n=n,t=.12,nu=.0005,initial_sha256="same")))
        error = compare(self.root/"24",self.root/"32")
        self.assertAlmostEqual(error["common_cube"]["relative_grad_u_L2"],0.,places=14)

    def test_padding_and_lower_estimate(self):
        g = refine.Grid(32,"f64",1)
        v = g.pad(self.v,reference.Grid(24))
        for _ in range(12):
            a,_ = g.rhs(v,.0005)
            v = refine.step(g,v,.0005,.001,a)
        full = projection_loss(v,g,1)["omitted_l2_fraction"]
        independent = reference.tangent(reference.Grid(32),v,.0005)["nonlinear_residual_relative"]
        self.assertAlmostEqual(full,independent,places=12)
        self.assertLessEqual(g.residual(v)["residual_fraction_lower_estimate"],full+2e-12)

    def test_uneven_hermite(self):
        rows = [dict(t=t,E=2-t-t**4/4,G=1+t**3,Gdot=3*t*t) for t in (0.,.2,.73,1.)]
        checks = refine.balance(rows,1.)
        self.assertGreater(checks["energy_balance_relative"],1e-4)
        self.assertLess(checks["energy_balance_hermite_relative"],2e-16)


if __name__ == "__main__":
    unittest.main()
