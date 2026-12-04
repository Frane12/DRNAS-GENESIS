"""Independent finite arithmetic and negative controls for CRITICAL-POINT01."""
import copy
import hashlib
import itertools
import json
import math
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

from ns_r3_critical_point01 import analyze, benchmarks, evaluate_catalog, gaussian_case, mass_bounds, sample


class CriticalPointTests(unittest.TestCase):
    def test_gaussian_norms_by_cartesian_moments(self):
        field = [[(1,(1,0,0)),(-1,(1,0,2))], [(1,(0,1,0)),(-1,(0,1,2))],
                 [(1,(2,0,1)),(1,(0,2,1)),(-2,(0,0,1))]]

        def derivative(poly, axis):
            terms = []
            for coefficient, powers in poly:
                plus = list(powers)
                plus[axis] += 1
                terms.append((-coefficient, plus))
                if powers[axis]:
                    minus = list(powers)
                    minus[axis] -= 1
                    terms.append((coefficient*powers[axis], minus))
            return terms

        def moment(k):
            return 0 if k % 2 else F(math.prod(range(1, k, 2)), 2**(k//2))

        def norm(poly):
            return sum(c*d*math.prod(moment(i+j) for i,j in zip(p,q))
                       for c,p in poly for d,q in poly)

        self.assertEqual(sum(norm(p) for p in field), F(7,4))
        self.assertEqual(sum(norm(derivative(p,i)) for p in field for i in range(3)), F(63,8))
        divergence = [term for i,p in enumerate(field) for term in derivative(p,i)]
        self.assertEqual(norm(divergence), 0)

    def test_gaussian_prefix(self):
        # Independent arithmetic for Y0 < 44 using pi < 22/7 and Young's maximum.
        self.assertLess(F(63, 8)**2 * F(22, 7)**3, 44**2)
        self.assertEqual(2 * F(27, 256) / 36, F(3, 512))
        self.assertEqual(1 - 2*F(3, 512)*44**2*F(4, 121), F(1, 4))
        report = analyze(dict(benchmarks())["gaussian"])
        self.assertEqual([F(hi) for _, hi in report["centers"][0]["D_bounds"]],
                         [F(11, 2**(j+1)) for j in range(9)])
        self.assertEqual(report["universal_regularity"], "UNKNOWN")

    def test_full_time_gate_and_scaling(self):
        def case(a, b=1, nu=1):
            return gaussian_case({"nu":nu, "amplitude":a, "concentration":b})
        self.assertEqual(case("1/2")["estimate_scope"], "ALL_TIME_FOR_THIS_DATUM")
        self.assertEqual(case(1)["method"], "ENERGY_ENSTROPHY_QUOTIENT")
        self.assertEqual(case(1)["D_upper_per_unit_radius"], "4224/41")
        self.assertIsNone(case(1)["prefix_end"])
        self.assertEqual(case(2)["prefix_end"], str(F(144,176**2)))
        self.assertEqual(case(0)["D_upper_per_unit_radius"], "0")
        self.assertEqual(case(-1)["initial_product_over_nu4_upper"], case(1)["initial_product_over_nu4_upper"])
        # NS similarity at lambda=4 corresponds to b=4 and a divided by 2.
        self.assertEqual(case("1/2",4)["initial_product_over_nu4_upper"], case(1)["initial_product_over_nu4_upper"])
        self.assertEqual(F(case(1,4)["prefix_end"]), F(case(2)["prefix_end"])/16)
        with self.assertRaises(ValueError):
            case(1,0)
        data = {"schema":"DRNAS_CRITICAL_POINT_CATALOG_V1","entries":[
            {"id":"a","kind":"gaussian","nu":1,"amplitude":1,"concentration":1}]}
        data["entries"] *= 2
        with self.assertRaises(ValueError):
            evaluate_catalog(json.dumps(data).encode())

    def test_projected_constant_and_quotient(self):
        # Angular average of |P(n)e_z|^2 equals (1/2) integral_(−1)^1 (1−z²) dz.
        angular = 1 - F(1, 3)
        c4 = angular**2 / 36   # conservative use of pi >= 3
        k = 2*F(27,256)*c4
        self.assertEqual(c4, F(1,81))
        self.assertEqual(k, F(1,384))
        for U, Y, nu in itertools.product((F(1,3),F(2),F(44)), (F(1,4),F(3),F(11)), (F(1,2),F(1),F(2))):
            L = 1 - U*Y/(768*nu**4)
            if L <= 0:
                continue
            Udot = -2*nu*Y
            for Ydot in (0, -Y, k*Y**3/nu**3):
                Ldot = -(Udot*Y + U*Ydot)/(768*nu**4)
                self.assertGreaterEqual(Ldot, k*Y**2*L/nu**3)
                self.assertLessEqual(Ydot*L-Y*Ldot, 0)
        self.assertEqual(1-2*k*144, F(1,4))

    def test_blocks_and_hidden_tail(self):
        report = analyze(dict(benchmarks())["scalar_controls"])
        burst, plateau, hidden = report["centers"]
        self.assertEqual(burst["observed_blocks"][0]["worst_D_multiplier_upper"], "3/2")
        self.assertEqual(burst["observed_blocks"][1]["worst_D_multiplier_upper"], "3/4")
        self.assertEqual([F(a) for a, _ in plateau["D_bounds"]], [1]*9)
        self.assertEqual([F(a) for a, _ in hidden["D_bounds"]][4:], [F(1, 16)]*5)
        self.assertEqual(report["possible_maxima_at_finest_sampled_radius"],
                         [{"x": ["1","0","0"], "t": "1"}])
        self.assertEqual(report["infinite_scale_contraction"], "UNKNOWN")

    def test_nested_interval_closure_by_enumeration(self):
        intervals = list(itertools.combinations_with_replacement(range(3), 2))
        for chain in itertools.product(intervals, repeat=3):
            feasible = [v for v in itertools.product(range(3), repeat=3)
                        if v[0] >= v[1] >= v[2] and
                        all(a <= n <= b for n, (a, b) in zip(v, chain))]
            pairs = list(map(list, chain))
            if feasible:
                self.assertEqual(mass_bounds(pairs),
                                 ([min(c) for c in zip(*feasible)], [max(c) for c in zip(*feasible)]))
            else:
                with self.assertRaises(ValueError):
                    mass_bounds(pairs)

    def test_zero_ambiguity_and_invariance(self):
        data = sample("fixture", [[[0,1],[0,1]], [[0,0],[0,0]]])
        report = analyze(data)
        self.assertEqual(len(report["possible_maxima_at_finest_sampled_radius"]), 2)
        self.assertFalse(report["centers"][0]["observed_blocks"][0]["all_observed_windows_contract"])
        self.assertEqual(report["centers"][1]["D_bounds"][-1], ["0","0"])
        scaled = copy.deepcopy(data)
        scaled["r0"] = "1/3"
        for c in scaled["centers"]:
            c["x"] = [str(F(x, 3) + 7) for x in c["x"]]
            c["t"] = "1/9"
            c["bounds"] = [[str(F(n, 3)) for n in pair] for pair in c["bounds"]]
        for a,b in zip(report["centers"], analyze(scaled)["centers"]):
            self.assertEqual(a["D_bounds"], b["D_bounds"])
            self.assertEqual(a["observed_blocks"], b["observed_blocks"])

    def test_reject_invalid_measurements(self):
        data = sample("fixture", [[[1,2],[1,1]]])
        for key, value in [("nu", 0), ("r0", 0), ("domain","T3"), ("forcing","gravity"),
                           ("source",""), ("mass","enstrophy"), ("nu", True), ("r0", 1.0)]:
            with self.assertRaises(ValueError):
                analyze(dict(data, **{key:value}))
        for modification in [{"bounds":[[1,2],[3,4]]}, {"t":"1/2"},
                             {"x":[1,2]}, {"bounds":[[-1,1],[0,0]]}]:
            with self.assertRaises(ValueError):
                analyze(dict(data, centers=[dict(data["centers"][0], **modification)]))
        with self.assertRaises(ValueError):
            analyze(dict(data, centers=data["centers"]*2))
        with self.assertRaises(ValueError):
            analyze(dict(data, centers=data["centers"]+[{"x":[1,0,0], "t":1, "bounds":[[0,1]]*3}]))


def replay(folder):
    if (folder / "catalog_input.json").is_file():
        expected = evaluate_catalog((folder / "catalog_input.json").read_bytes())
        if json.loads((folder / "catalog_report.json").read_text()) != expected:
            raise ValueError("catalog report mismatch")
    for name, data in benchmarks():
        raw = (folder / (name + "_input.json")).read_bytes()
        report = json.loads((folder / (name + "_report.json")).read_text())
        if json.loads(raw) != data or report.pop("input_sha256") != hashlib.sha256(raw).hexdigest():
            raise ValueError("benchmark input mismatch")
        if report != analyze(data):
            raise ValueError("report mismatch")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--replay":
        replay(Path(sys.argv[2]))
        del sys.argv[1:]
    unittest.main()
