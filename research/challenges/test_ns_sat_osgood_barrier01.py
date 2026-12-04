#!/usr/bin/env python3
"""Boundary and evidence tests for the research-only Osgood adapter."""
import copy
import unittest
from fractions import Fraction as Q

import ns_sat_osgood_barrier01 as producer
import ns_sat_osgood_replay01 as replay


class OsgoodBoundaryTests(unittest.TestCase):
    def test_log_brackets_at_dyadic_boundaries(self):
        for n in range(1, 40):
            for delta in (Q(-1, 3), Q(0), Q(1, 3)):
                z = Q(2)**n-1+delta
                k, lo, hi = producer.log_bracket(z)
                self.assertLessEqual(Q(2)**k, 1+z)
                self.assertLess(1+z, Q(2)**(k+1))
                self.assertEqual(lo, 1+Q(2*k, 3))
                self.assertEqual(hi, k+2)
        self.assertEqual(producer.log_bracket(Q(0)), (0, Q(1), Q(2)))
        with self.assertRaises(ValueError):
            producer.log_bracket(Q(-1))

    def test_finite_clock_does_not_close_superlinear_osgood(self):
        self.assertTrue(replay.continuation_gate(1, Q(10**9), Q(1), Q(2)))
        self.assertTrue(replay.continuation_gate(2, Q(1, 4), Q(1), Q(2)))
        self.assertFalse(replay.continuation_gate(2, Q(1, 2), Q(1), Q(2)))
        self.assertFalse(replay.continuation_gate(2, Q(1), Q(1), Q(2)))
        self.assertEqual(replay.clock_controls()["finite_endpoint"], "1/2")

    def test_invalid_clock_inputs_rejected(self):
        for args in ((3, Q(1), Q(1), Q(2)), (1, Q(-1), Q(1), Q(2)),
                     (1, Q(1), Q(-1), Q(2)), (1, Q(1), Q(1), Q(0))):
            with self.assertRaises(ValueError):
                replay.continuation_gate(*args)

    def test_signed_stretching_and_source_tamper(self):
        base = replay.source_moments()
        positive = producer.initial(base, 16, Q(1), 1)
        negative = producer.initial(base, 16, Q(1), -1)
        self.assertEqual(positive["E"], negative["E"])
        self.assertEqual(positive["D"], negative["D"])
        self.assertLess(Q(negative["clock_rate"]), 0)
        replay.point(negative, base, 16, Q(1), -1)
        forged = copy.deepcopy(negative)
        forged["clock_rate"] = positive["clock_rate"]
        with self.assertRaises(ValueError):
            replay.point(forged, base, 16, Q(1), -1)


if __name__ == "__main__":
    unittest.main()
