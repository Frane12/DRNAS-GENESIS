"""Verify CORE operator discovery including the public controller entrypoint."""
import json, sys, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration.symbolic_research import run
import sympy as S
def main():
    proposal=json.loads((ROOT/"runtime/developer_kit/examples/mathphy_discovery03.json").read_text())
    task=proposal["task"]["problem"]["task"]
    with tempfile.TemporaryDirectory() as out:
        r=run(task,out,30)
        assert r["search_complete_within_basis"] and r["cdcl_calls"]==0
        assert len(r["operator_candidates"])==2,r
        assert {tuple(c["coefficients"]) for c in r["operator_candidates"]}=={("x","y"),("-y","x")},r
        # Distinct linear rates destroy rotational symmetry.
        task["field"]=[["mul",["var","w"],["var","x"]],["mul",["const",2],["mul",["var","w"],["var","y"]]]]
        r2=run(task,out,30)
        assert {tuple(c["coefficients"]) for c in r2["operator_candidates"]}=={("x","0"),("0","y")},r2
        assert all(c["commutator"]==["0","0"] for c in r["operator_candidates"]+r2["operator_candidates"])
        print(json.dumps({"rotation":r["operator_candidates"],"anisotropic":r2["operator_candidates"],"passed":2,"cdcl_calls":0}))
if __name__=="__main__":main()
