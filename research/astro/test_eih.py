import unittest
from research.astro.eih import generate,score,TRAIN,HOLDOUT
class EIHTest(unittest.TestCase):
    def test_registry(self):
        self.assertEqual({m for m,_ in generate()},set(range(8)))
        self.assertEqual(len(generate()),8)
        self.assertFalse(set(TRAIN)&set(HOLDOUT))
        self.assertEqual(score({"a":3,"b":3},("a","b")),3)
