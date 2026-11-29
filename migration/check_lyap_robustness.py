"""Failure-mode regression for the research-only LYAP runner."""
import copy
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.navier_stokes.lyap_suite import runner

class Robustness(unittest.TestCase):
    def test_bad_registry(self):
        for registry in ({}, {"LYAP01": {}}, None):
            with self.subTest(registry=registry), patch.object(runner,"REGISTRY",registry):
                with self.assertRaises(ValueError):
                    runner.run("all",ROOT,1)
        for field,value in (("file","../../outside.py"),("sha256","not-a-hash")):
            registry=copy.deepcopy(runner.REGISTRY)
            registry["LYAP01"][field]=value
            with patch.object(runner,"REGISTRY",registry), self.assertRaises(ValueError):
                runner.run("LYAP01",ROOT,1)
    def test_missing_tampered_and_assertion(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/"sources").mkdir()
            file=root/"sources"/runner.EXPECTED_FILES["LYAP01"]
            registry=copy.deepcopy(runner.REGISTRY)
            with patch.object(runner,"ROOT",root),patch.object(runner,"REGISTRY",registry):
                for data,status in ((None,"SOURCE_UNAVAILABLE"),(b"print(1)","SOURCE_MISMATCH"),(b"assert False","FAILED")):
                    if data is not None:
                        file.write_bytes(data)
                    if status=="FAILED":
                        registry["LYAP01"]["sha256"]=hashlib.sha256(data).hexdigest()
                    with self.subTest(status=status):
                        r=runner.run("LYAP01",root/"out",5)
                        self.assertEqual(r["results"][0]["status"],status)
                        self.assertEqual(r["job_state"],"FAILED")
                        self.assertEqual(r["claims"],[])
                        self.assertEqual(r["memory"]["write"],"NOT_STORED")
if __name__=="__main__":
    unittest.main()
