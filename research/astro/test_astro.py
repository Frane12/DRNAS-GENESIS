import tempfile
import unittest
from pathlib import Path
from research.astro.runner import run

class AstroTest(unittest.TestCase):
    def test_research_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            r=run({},Path(tmp),60)
            self.assertEqual(r["verdict"],"RESEARCH_ONLY")
            self.assertFalse(r["physical_validation"])
            self.assertEqual(r["claims"],[])
            self.assertTrue(r["candidates"])
            self.assertTrue(any(x["earth_years"]==7 and x["asteroid_revolutions"]==6 for x in r["candidates"]))
            self.assertTrue((Path(tmp)/"astro01_candidates.csv").is_file())
    def test_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            for p in ({"years":True},{"years":51},{"b_min_km":60000},{"bad":1}):
                with self.assertRaises(ValueError):
                    run(p,Path(tmp))
if __name__=="__main__":
    unittest.main()
