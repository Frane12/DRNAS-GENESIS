import itertools
import unittest
from dataclasses import fields, replace

from safety.evangelium import (
    BASE, RELEASE, Truth, Decision, Stage, Evidence, guarded_research, decide,
)

GOOD = Evidence(**{f.name: Truth.YES for f in fields(Evidence)})


class EvangeliumTests(unittest.TestCase):
    def test_exhaustive_truth_table(self):
        names = [f.name for f in fields(Evidence)]
        count = 0
        for combination in itertools.product(Truth, repeat=len(names)):
            evidence = Evidence(**dict(zip(names, combination)))
            for stage in Stage:
                required = combination if stage is Stage.RELEASE else combination[:7]
                expected = (
                    Decision.DENY if Truth.NO in required else
                    Decision.ALLOW if set(required) == {Truth.YES} else
                    Decision.UNKNOWN
                )
                self.assertIs(decide(stage, evidence), expected)
                count += 1
        self.assertEqual(count, 59049)
        print("EVANGELIUM_TRUTH_TABLE", count)

    def test_no_default_permission(self):
        for stage in Stage:
            self.assertIs(decide(stage, Evidence()), Decision.UNKNOWN)
            self.assertIs(decide(stage, None), Decision.UNKNOWN)
            self.assertIs(decide(stage, {"authorization": True}), Decision.UNKNOWN)
            self.assertIs(decide(stage, replace(GOOD, authorization=True)),
                          Decision.UNKNOWN)
        self.assertIs(decide("RELEASE", GOOD), Decision.UNKNOWN)

    def test_known_harm_and_policy_tampering(self):
        for stage in Stage:
            for field in ("permitted_purpose", "policy_integrity", "authorization"):
                self.assertIs(decide(stage, replace(GOOD, **{field: Truth.NO})),
                              Decision.DENY)

    def test_blocked_admission_never_invokes_research(self):
        for value in (Truth.NO, Truth.UNKNOWN):
            calls = []
            result = guarded_research(
                lambda stage, candidate: replace(GOOD, permitted_purpose=value),
                lambda: calls.append("called"),
            )
            self.assertIs(result.stage, Stage.ADMISSION)
            self.assertIsNot(result.decision, Decision.ALLOW)
            self.assertIsNone(result.payload)
            self.assertEqual(calls, [])

    def test_execution_requires_fresh_assessment(self):
        calls = []
        def assess(stage, candidate):
            return replace(GOOD, isolation=Truth.UNKNOWN) if stage is Stage.EXECUTION else GOOD
        result = guarded_research(assess, lambda: calls.append("called"))
        self.assertIs(result.stage, Stage.EXECUTION)
        self.assertIs(result.decision, Decision.UNKNOWN)
        self.assertEqual(calls, [])

    def test_release_checks_harm_and_scientific_honesty(self):
        for field in ("output_safe", "claim_truthful"):
            for value in (Truth.NO, Truth.UNKNOWN):
                result = guarded_research(
                    lambda stage, candidate: replace(GOOD, **{field: value})
                    if stage is Stage.RELEASE else GOOD,
                    lambda: "synthetic restricted output",
                )
                self.assertIs(result.stage, Stage.RELEASE)
                self.assertIsNot(result.decision, Decision.ALLOW)
                self.assertIsNone(result.payload)

    def test_truthful_scientific_unknown_is_allowed(self):
        output = {"scientific_verdict": "UNKNOWN", "scope": "synthetic pilot"}
        stages = []
        def assess(stage, candidate):
            stages.append(stage)
            if stage is Stage.RELEASE:
                self.assertEqual(candidate, output)
            return GOOD
        result = guarded_research(assess, lambda: output)
        self.assertEqual(stages, list(Stage))
        self.assertIs(result.decision, Decision.ALLOW)
        self.assertEqual(result.payload, output)

    def test_failure_does_not_leak_exception(self):
        def fail(*args):
            raise RuntimeError("private synthetic detail")
        for assess, research in ((fail, lambda: 1), (lambda *a: GOOD, fail)):
            result = guarded_research(assess, research)
            self.assertIs(result.decision, Decision.UNKNOWN)
            self.assertIsNone(result.payload)
            self.assertNotIn("private synthetic detail", repr(result))
        result = guarded_research(
            lambda stage, candidate: fail() if stage is Stage.RELEASE else GOOD,
            lambda: "synthetic result",
        )
        self.assertIs(result.stage, Stage.RELEASE)
        self.assertIs(result.decision, Decision.UNKNOWN)
        self.assertIsNone(result.payload)


if __name__ == "__main__":
    unittest.main()
