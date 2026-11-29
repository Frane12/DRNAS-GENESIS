"""CORE Lie algebra: nonabelian, abelian and truncated nonclosure controls."""
import copy,json,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration.symbolic_research import run

def main():
    t=json.loads((ROOT/"runtime/developer_kit/examples/mathphy_discovery04.json").read_text())["task"]["problem"]["task"]
    rotation=copy.deepcopy(t)
    rotation["field"]=[["mul",["const",-1],["mul",["var","w"],["var","y"]]],["mul",["var","w"],["var","x"]]]
    stationary=copy.deepcopy(t)
    stationary["field"]=[["mul",["const",0],["var","w"]]]*2
    quadratic=copy.deepcopy(stationary);quadratic["operator_degree"]=2
    with tempfile.TemporaryDirectory() as out:
        for name,task,dim,state,abelian in [
            ("gl2",t,4,"CLOSED_EXACT_LOCAL",False),
            ("rotation",rotation,2,"CLOSED_EXACT_LOCAL",True),
            ("affine2",stationary,6,"CLOSED_EXACT_LOCAL",False),
            ("quadratic_truncation",quadratic,12,"NOT_CLOSED",None)]:
            r=run(task,out,30);a=r["operator_algebra"]
            assert a["dimension"]==dim and a["state"]==state,(name,a)
            if abelian is not None:
                assert a["abelian"]==abelian and a["jacobi"]=="PASS",(name,a)
            else:assert a["outside_span"],a
            assert r["cdcl_calls"]==0 and not r["claims"] and r["memory"]["write"]=="NOT_STORED"
            print(json.dumps({"case":name,"algebra":a,"operators":[c["coefficients"] for c in r["operator_candidates"]],"seconds":r["elapsed_s"]}),flush=True)
    print(json.dumps({"algebra_cases":4,"passed":4}))
if __name__=="__main__":main()
