"""Independent algebraic controls for the field-network campaign."""
import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research.navier_stokes.field_network import proposal, energy, transfer


def add(rows):
    result = Counter()
    for r in rows:
        result.update(r["a"])
    return {k: v for k, v in result.items() if v}


def value(row, point):
    return sum(a * point.get(k, 0) for k, a in row["a"].items())


class FieldNetwork(unittest.TestCase):
    def test_exact_conservation_and_cuts(self):
        for blocks in (2, 3):
            task = proposal(blocks)["task"]
            rows = task["premises"]
            nodes = {n["id"]: n for n in task["obligations"]}
            balances = [r for r in rows if r["sense"] == "="]
            total = add(balances)
            self.assertEqual(total, nodes["energy_balance_upper"]["conclusion"]["a"])
            self.assertEqual({k: -v for k, v in total.items()},
                             nodes["energy_balance_lower"]["conclusion"]["a"])
            # Removing nonnegative terminal energies and all dissipations
            # from total yields the asserted regional energy inequality.
            remove = set(total) - set(nodes["regional_energy"]["conclusion"]["a"])
            self.assertEqual(add(balances + [{"a": {k: -1}} for k in remove]),
                             nodes["regional_energy"]["conclusion"]["a"])
            complement = [r for r in balances
                          if any(r["a"].get(energy(i, t)) == 1
                                 for i in (1, 2) for t in range(1, blocks+1))]
            cut = nodes["net_cut_transfer"]["conclusion"]["a"]
            difference = set(add(complement)) - set(cut)
            self.assertEqual(add(complement + [{"a": {k: -1}} for k in difference]), cut)

    def test_exact_countermodels(self):
        for blocks in (2, 3):
            task = proposal(blocks)["task"]
            nodes = {n["id"]: n for n in task["obligations"]}
            cycle = {energy(0, t): 1 for t in range(blocks+1)}
            cycle.update({transfer(0,1,1): 10, transfer(1,2,1): 10,
                          transfer(0,2,1): -10})
            excitation = {energy(0,0): 1, transfer(0,1,1): 1}
            excitation.update({energy(1,t): 1 for t in range(1,blocks+1)})
            for point, target in ((cycle, "edge_transfer_cap"),
                                  (excitation, "local_excitation_cap")):
                for r in task["premises"]:
                    if r["sense"] == "=":
                        self.assertEqual(value(r, point), 0)
                    else:
                        self.assertLessEqual(value(r, point), 0)
                self.assertGreater(value(nodes[target]["conclusion"], point), 0)

    def test_input_scope(self):
        for bad in (0, 1, 4, True, 2.0):
            with self.assertRaises(ValueError):
                proposal(bad)


if __name__ == "__main__":
    unittest.main()
