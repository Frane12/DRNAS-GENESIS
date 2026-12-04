"""Blind coordinate-masked physics through public autonomous DRNAS CORE.

The worker receives only typed ODE coefficients, never model labels, transforms,
target invariants or expected dimensions. The external audit checks pullback
identities in the original coordinates and exact recovery of withheld relations.
"""
import json,random,subprocess,sys,tempfile,time
from pathlib import Path
from itertools import product
import sympy as S
ROOT=Path(__file__).resolve().parents[1]
def ast(p,coords):
    def mul(a,b):return ["mul",a,b]
    def add(a,b):return ["add",a,b]
    terms=[]
    for powers,c in S.Poly(p,*coords,domain=S.QQ).terms():
        if not c:continue
        term=["const",str(c)]
        for x,k in zip(coords,powers):
            if k:term=mul(term,["var",str(x)] if k==1 else ["pow",["var",str(x)],k])
        terms.append(term)
    if not terms:return ["const",0]
    # Balanced addition tree respects the CORE AST depth bound.
    while len(terms)>1:
        terms=[add(terms[i],terms[i+1]) if i+1<len(terms) else terms[i] for i in range(0,len(terms),2)]
    return terms[0]
def rank(polys,coords):
    if not polys:return 0
    ps=[S.Poly(p,*coords,domain=S.QQ) for p in polys]
    keys=sorted(set().union(*(set(p.monoms()) for p in ps)))
    return S.Matrix([[p.coeff_monomial(k) for p in ps] for k in keys]).rank()
def matrix(n,rng):
    A=S.eye(n)
    for _ in range(4):
        i,j=rng.sample(range(n),2)
        A[i,:]=A[i,:]+rng.choice([-2,-1,1,2])*A[j,:]
    assert abs(A.det())==1
    return A
def main():
    x,y,u,v=S.symbols("x y u v"); z=S.Symbol("z")
    energy=(u*u+v*v+x*x+y*y)/2+x*x*y*y
    # Normalized ODEs, physical labels and references retained by auditor only.
    cases=[
        ("magnetic_lorentz",(x,y,u,v),(u,v,v,-u),2,6,[u*u+v*v,x+v,y-u]),
        ("spin_precession",(x,y,z),(-2*y,2*x,0),2,3,[x*x+y*y+z*z,z]),
        ("rigid_body",(x,y,z),(y*z,-2*x*z,x*y),2,2,[y*y+2*z*z,x*x-z*z]),
        ("coupled_hamiltonian",(x,y,u,v),(u,v,-x-2*x*y*y,-y-2*x*x*y),4,1,[energy]),
        ("dissipative_control",(x,y,u,v),(u,v,-x-2*x*y*y-u,-y-2*x*x*y-v),4,0,[]),
    ]
    rng=random.Random(291126)
    count=0; total=0.0
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        for name,coords,field,degree,expected,targets in cases:
            for trial in range(3):
                n=len(coords); A=matrix(n,rng); q=S.symbols(" ".join("q"+str(i) for i in range(n)))
                original=S.Matrix(coords); hidden=A*original
                change=dict(zip(coords,A.inv()*S.Matrix(q)))
                transformed=[S.expand(f.subs(change,simultaneous=True)) for f in A*S.Matrix(field)]
                # Every q is dimensionless, w is a fixed positive physical time-scale parameter.
                task={"variables":dict({str(t):[0,0,0] for t in q},w=[0,0,-1]),"coordinates":[str(t) for t in q],
                      "field":[["mul",["var","w"],ast(f,q)] for f in transformed],"discovery_degree":degree}
                proposal={"schema_version":"1.0","action":"execute","user_message":"Rekonstruiraj invarijante iz formalnog polja.","summary":"Blind polynomial physics reconstruction","assumptions":["Normalized coordinates; constant w."],"task":{"kind":"autonomous","problem":{"kind":"symbolic_research","task":task}}}
                p=root/"task.json";p.write_text(json.dumps(proposal))
                proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(p),"--seconds","25","--out",str(root/"runs")],capture_output=True,text=True,timeout=35)
                assert proc.returncode==0,proc.stderr+proc.stdout
                rec=json.loads(proc.stdout);r=rec["symbolic_research"]
                assert rec["job_state"]=="COMPLETED" and not rec["claims"] and not rec["physical_validation"],rec
                assert r["search_complete_within_basis"] and r["cdcl_calls"]==0 and r["memory"]["write"]=="NOT_STORED",r
                candidates=[]
                for c in r["invariant_candidates"]:
                    I=sum(S.Rational(t["coefficient"])*S.prod(a**e for a,e in zip(q,t["powers"])) for t in c["terms"])
                    P=S.expand(I.subs(dict(zip(q,hidden)),simultaneous=True))
                    assert S.expand(sum(S.diff(P,a)*f for a,f in zip(coords,field)))==0,(name,P)
                    candidates.append(P)
                assert len(candidates)==expected and rank(candidates,coords)==expected,(name,candidates)
                # Constants are allowed when comparing physical invariants; this does not elevate empirical validity.
                assert rank([S.Integer(1)]+candidates+targets,coords)==rank([S.Integer(1)]+candidates,coords),(name,candidates,targets)
                count+=1;total+=r["elapsed_s"]
                print(json.dumps({"physics_case":name,"trial":trial,"basis_dimension":len(candidates),"withheld_targets_recovered":len(targets),"seconds":r["elapsed_s"],"audit":"PASS"}),flush=True)
    print(json.dumps({"physics_cases":count,"passed":count,"worker_seconds":total,"cdcl_calls":0,"scope":"synthetic normalized physical models; exact pullback audit, not empirical measurement"}))
if __name__=="__main__":main()
