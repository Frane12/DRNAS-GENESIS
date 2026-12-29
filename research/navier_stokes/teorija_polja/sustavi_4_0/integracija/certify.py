"""Re-use the repository engines on *new* polynomial consequences only."""

import sys
from pathlib import Path
import sympy as sp

engine = Path(__file__).resolve().parents[2] / "ns_research/engine"
sys.path.insert(0, str(engine))
import theory, genesis, nhc
import json
from common import save

OUT = Path(__file__).resolve().parent / "results"


def run():
    # r=Delta V, s=Delta soft, q=Delta(a_M/3), a=int a_M dl,
    # c=int costSoft dl, d=int D dl, j=int J, b=int Jsoft, f=int J4
    src = [
        dict(r=1, j=-1, d=1),
        dict(j=1, b=-1, f=-1),
        dict(f=1, q=-1, a=-1),
        dict(d=1, a=-1, c=1),
    ]
    rows = [{(k, 0, 0): v for k, v in row.items()} for row in src]
    gen = genesis.Engine(rows, ["r", "b", "q", "c"], axes=(), max_order=0, budget=20000)
    rel, how = gen.discover()
    assert rel and genesis.verify(rows, rel)
    result = {k[0]: int(v / rel.row["r", 0, 0]) for k, v in rel.row.items()}
    assert result == dict(r=1, b=-1, c=-1, q=-1)
    x = sp.symbols("x")
    tests = {}
    # t=(1+x^3)^(-1/3) in [0,1], resp. y in [0,1] and [0,5/2]
    for key, p, hi in [
        ("beta", 3 * x**4 - 4 * x**3 + 1, 1),
        ("Dfactor", 1 - x**4, 1),
        ("convex", 10 - 4 * x, "5/2"),
        ("false_global_convexity", 10 - 4 * x, 4),
    ]:
        obj = theory.attack(sp.Poly(p, x), 0, hi)
        r = nhc.assess("reasoning", obj["task"], [obj["candidate"]])
        assert r == obj["receipt"] and r["status"] == "PASS"
        verdict = obj["candidate"]["status"]
        assert verdict == (
            "CERTIFIED_COUNTEREXAMPLE"
            if key.startswith("false")
            else "CERTIFIED_NONNEGATIVE"
        )
        tests[key] = obj
        print(key, verdict)
    record = dict(premises=src, result=result, method=how, trace=rel.trace, tests=tests)
    if "--check" in sys.argv:
        prior = json.loads((OUT / "nhc.json").read_text())
        assert prior["result"] == result and prior["premises"] == src
        assert prior["tests"] == json.loads(json.dumps(tests))
    else:
        save(OUT / "nhc.json", record)


if __name__ == "__main__":
    run()
