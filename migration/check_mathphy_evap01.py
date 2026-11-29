"""EVAP-01: structural recovery and numerical design study of a direct evaporative cooler.
Normalized trajectory is supplied to CORE without a target invariant.
Thermodynamic constitutive coefficients and saturation curve are external inputs, not ab initio quantum predictions.
"""
import math,json,sys,subprocess,tempfile
from pathlib import Path
import sympy as S
ROOT=Path(__file__).resolve().parents[1]
P=101.325
def ps(t):return .61121*math.exp((18.678-t/234.5)*t/(257.14+t))
def W(p):return .621945*p/(P-p)
def h(t,w):return 1.006*t+w*(2501+1.86*t)
def model(t,rh,flow=500,eff=.8):
    wi=W(rh*ps(t));hi=h(t,wi)
    def balance(b):return h(b,W(ps(b)))-hi-(W(ps(b))-wi)*4.186*b
    lo=-20.;up=t
    if rh==1:wb=t
    else:
        assert balance(lo)<0<balance(up)
        for _ in range(65):
            mid=(lo+up)/2
            if balance(mid)>0:up=mid
            else:lo=mid
        wb=(lo+up)/2
    to=t-eff*(t-wb)
    wo=(hi-1.006*to-wi*4.186*wb)/(2501+1.86*to-4.186*wb)
    md=(P-rh*ps(t))*1000/(287.055*(t+273.15))*flow/3600
    evap=md*(wo-wi)*3600
    qs=md*(1.006+1.86*wi)*(t-to)
    residual=h(to,wo)-hi-(wo-wi)*4.186*wb
    assert abs(residual)<1e-9 and to>=wb-1e-9 and wo>=wi-1e-9 and wo<=W(ps(to))+1e-9
    return {"inlet_c":t,"rh":rh,"wet_bulb_c":wb,"outlet_c":to,"evaporated_kg_h":evap,"sensible_kw":qs,"outlet_rh":(P*wo/(.621945+wo))/ps(to),"energy_residual_kJ_kg_da":residual}
def main():
    x=["var","x"];y=["var","y"];w=["var","w"]
    # x=T/100, y=100*W. Fixed liquid water at 20 C in this structural exercise.
    # Positive time reparametrization of the adiabatic heat/mass balance.
    # Coefficients are known thermophysical inputs; no target invariant supplied.
    f=[["mul",w,["mul",["const",-1],["add",["const","15108/625"],["mul",["const","93/50"],x]]]],
       ["mul",w,["add",["const","503/5"],["mul",["const","93/50"],y]]]]
    task={"discovery_auto":True,"variables":{"x":[0,0,0],"y":[0,0,0],"w":[0,0,-1]},"coordinates":["x","y"],"field":f}
    prop={"schema_version":"1.0","action":"execute","user_message":"Discover unknown invariants and operators from typed field.","summary":"EVAP-01 structural recovery","assumptions":["Normalized coordinates and constant w."],"task":{"kind":"autonomous","problem":{"kind":"symbolic_research","task":task}}}
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder);p=root/"task.json";p.write_text(json.dumps(prop))
        proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(p),"--seconds","40","--out",str(root/"runs")],capture_output=True,text=True,timeout=50)
        assert proc.returncode==0,proc.stderr+proc.stdout
        receipt=json.loads(proc.stdout);r=receipt["symbolic_research"]
        assert not receipt["claims"] and not receipt["physical_validation"] and r["cdcl_calls"]==0
        results={a["route"]:a["result"] for a in r["research_results"]}
        inv=results["adaptive_invariants"];assert inv["search_complete_within_basis"]
        X,Y=S.symbols("x y")
        target=S.Rational("100.6")*X+S.Rational("24.1728")*Y+S.Rational("1.86")*X*Y
        recovered=[]
        for c in inv["working_memory_generators"]:
            q=sum(S.Rational(t["coefficient"])*X**t["powers"][0]*Y**t["powers"][1] for t in c["terms"])
            recovered.append(q)
        assert len(recovered)==1,recovered
        q=recovered[0];ratio=S.Poly(q,X,Y).coeff_monomial(X*Y)/S.Rational("1.86")
        assert ratio!=0 and S.expand(q-ratio*target)==0,(q,target)
        print(json.dumps({"core":"EVAP-01","recovered_invariant":str(q),"reference_relation_equivalence":"PASS","automatic_routes":r["automatic_routes"],"operator_result":results.get("operator_algebra"),"cdcl_calls":0,"status":"RESEARCH_ONLY"},default=str),flush=True)
    rows=[model(35,rh) for rh in [.2,.3,.4,.5,.6,.7,.8,.9,1.]]
    assert all(a["outlet_c"]<=b["outlet_c"] for a,b in zip(rows,rows[1:]))
    assert abs(rows[-1]["evaporated_kg_h"])<1e-9 and rows[-1]["sensible_kw"]==0
    assert abs(model(35,.4,eff=0)["sensible_kw"])<1e-9
    print(json.dumps({"engineering_model":"adiabatic saturation with water makeup at wet bulb; separate from fixed-water structural exercise","rows":rows,"negative_controls":"PASS","physical_validation":False}),flush=True)
if __name__=="__main__":main()
