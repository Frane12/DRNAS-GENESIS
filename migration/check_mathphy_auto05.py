"""Exercise automatic selection through the central CORE, not direct worker calls."""
import json,sys,tempfile,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
w=["var","w"];x=["var","x"];y=["var","y"]
def main():
    cases=[
        ("classical",{"variables":{"x":[0,0,0],"y":[0,0,0],"w":[0,0,-1]},"coordinates":["x","y"],"field":[["mul",w,y],["mul",["const",-1],["mul",w,x]]]},["adaptive_invariants","operator_algebra"]),
        ("spin_half",{"hamiltonian":[[0,[0,-1]],[[0,1],0]]},["quantum_commutant"]),
        ("degenerate_quantum",{"hamiltonian":[[1,0,0],[0,1,0],[0,0,2]]},["quantum_commutant"]),
        ("invalid_hamiltonian",{"hamiltonian":[[0,1],[0,0]]},["quantum_commutant"]),
    ]
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        for name,task,routes in cases:
            proposal={"schema_version":"1.0","action":"execute","user_message":"Autonomous structural research","summary":"Automatic typed-object discovery","assumptions":[],"task":{"kind":"autonomous","problem":{"kind":"symbolic_research","task":dict(task,discovery_auto=True)}}}
            path=root/"task.json";path.write_text(json.dumps(proposal))
            p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(path),"--seconds","40","--out",str(root/"runs")],capture_output=True,text=True,timeout=50)
            assert p.returncode==0,p.stdout+p.stderr
            r=json.loads(p.stdout);s=r["symbolic_research"]
            assert not r["claims"] and not r["physical_validation"] and s["cdcl_calls"]==0 and s["memory"]["write"]=="NOT_STORED",r
            assert [a["route"] for a in s["automatic_routes"]]==routes,s
            results=s["research_results"]
            if name=="classical":
                assert len(results)==2 and results[0]["result"]["working_memory_generators"] and results[1]["result"]["operator_algebra"]["state"]=="CLOSED_EXACT_LOCAL",s
            elif name=="invalid_hamiltonian":
                assert not results and s["verdict"]=="UNKNOWN",s
            else:
                assert results[0]["result"]["observable_basis_dimension"]==(2 if name=="spin_half" else 5),s
                assert results[0]["result"]["commutator_residual"]=="0",s
            print(json.dumps({"case":name,"automatic_routes":s["automatic_routes"],"results":results,"seconds":s["elapsed_s"]}),flush=True)
    print(json.dumps({"automatic_cases":4,"passed":4}))
if __name__=="__main__":main()
