#!/usr/bin/env python3
"""NS-SAT DYNAMICS02: factorized CNF plus independent exact Fourier audit."""
from fractions import Fraction as F
import argparse,itertools,json,subprocess,sys,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
ZERO=(F(0),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,c):return (a[0]*c,a[1]*c)
def plus(*ps):
    r={}
    for p in ps:
        for k,v in p.items():r[k]=add(r.get(k,ZERO),v)
    return {k:v for k,v in r.items() if v!=ZERO}
def times(p,c):return {k:scale(v,c) for k,v in p.items() if c and v!=ZERO}
def product(p,q):
    r={}
    for k,v in p.items():
        for l,w in q.items():
            n=tuple(a+b for a,b in zip(k,l));r[n]=add(r.get(n,ZERO),mul(v,w))
    return {k:v for k,v in r.items() if v!=ZERO}
def deriv(p,j):return {k:mul(v,(0,k[j])) for k,v in p.items() if k[j]}
def lap(p):return {k:scale(v,-sum(x*x for x in k)) for k,v in p.items()}
def trig(j,sine):
    k=tuple(int(i==j) for i in range(3));l=tuple(-x for x in k)
    return {k:(0,-1),l:(0,1)} if sine else {k:(1,0),l:(1,0)}
def vadd(*vs):return tuple(plus(*(v[i] for v in vs)) for i in range(3))
def vmul(v,c):return tuple(times(p,c) for p in v)
def divergence(v):return plus(*(deriv(v[j],j) for j in range(3)))
def inner(u,v):
    return sum((product(u[j],v[j]).get((0,0,0),ZERO)[0] for j in range(3)),F(0))
def family(name):
    x,y,z=[trig(j,True) for j in range(3)]
    X,Y,Z=[trig(j,False) for j in range(3)]
    if name=="ABC":U=(plus(z,Y),plus(x,Z),plus(y,X));S=2;kappa=1
    elif name=="TG":U=(product(x,Y),times(product(X,y),-1),{});S=4;kappa=2
    elif name=="CYCLIC":U=(z,x,y);S=2;kappa=1
    else:raise ValueError(name)
    assert not divergence(U) and tuple(lap(p) for p in U)==vmul(U,-kappa)
    C=tuple(plus(*(product(U[j],deriv(U[i],j)) for j in range(3))) for i in range(3))
    ks=set().union(*(p.keys() for p in C));G=[{} for _ in range(3)]
    for k in ks:
        norm=sum(x*x for x in k)
        if not norm:continue
        dot=ZERO
        for j in range(3):dot=add(dot,scale(C[j].get(k,ZERO),k[j]))
        for j in range(3):
            val=scale(dot,F(-k[j],norm))
            if val!=ZERO:G[j][k]=val
    G=tuple(G);N=vadd(C,G)
    assert not divergence(N) and inner(U,C)==0 and inner(U,G)==0
    assert (not any(N))==(name!="CYCLIC")
    assert (not any(G))==(name=="CYCLIC")
    return U,S,kappa,C,G,N
DOM={"amp":(1,2),"nu":(1,2),"decay":(-1,0,1,2,4),"pressure":(-1,0,1),"nonlinear":(0,1,2)}
def exact(name,v):
    a,nu,lam,beta,eta=[v[k] for k in DOM]
    U,S,k,C,G,N=FAMILIES[name]
    # At t=0: u=a U/S; ut=-lambda*u-eta*a^2*N/S^2.
    # Pressure gradient=beta*a^2*G/S^2. For ABC,TG N=0 and
    # exponential time dependence gives the full solution if lambda=nu*k.
    u=vmul(U,F(a,S));ut=vadd(vmul(u,-lam),vmul(N,F(-eta*a*a,S*S)))
    adv=tuple(plus(*(product(u[j],deriv(u[i],j)) for j in range(3))) for i in range(3))
    gp=vmul(G,F(beta*a*a,S*S))
    residual=vadd(ut,adv,gp,tuple(times(lap(p),-nu) for p in u))
    energy=inner(u,u)/2;edot=inner(u,ut)
    diss=nu*sum(inner(tuple(deriv(p,j) for p in u),tuple(deriv(p,j) for p in u)) for j in range(3))
    return dict(momentum=not any(residual),poisson=not divergence(vadd(adv,gp)),
      energy=edot==-diss,divergence=not divergence(u) and not divergence(ut),
      E=str(energy),Edot=str(edot),D=str(diss),residual_modes=sum(len(p) for p in residual),
      scope="all-time exponential ansatz" if name!="CYCLIC" else "exact initial velocity jet only")
FAMILIES={n:family(n) for n in ("ABC","TG","CYCLIC")}
class CNF:
    def __init__(self):
        self.ids={};self.cs=[];i=0
        for key,vals in DOM.items():
            ids=[]
            for val in vals:i+=1;self.ids[key,val]=i;ids.append(i)
            self.cs.append(ids)
            self.cs.extend([-a,-b] for a,b in itertools.combinations(ids,2))
    def relation(self,keys,pred):
        for v in itertools.product(*(DOM[k] for k in keys)):
            if not pred(*v):self.cs.append([-self.ids[k,x] for k,x in zip(keys,v)])
    def fixed(self,key,val):self.cs.append([self.ids[key,val]])
    def output(self,p):p.write_text("p cnf %d %d\n"%(len(self.ids),len(self.cs))+"".join(" ".join(map(str,c))+" 0\n" for c in self.cs))
    def decode(self,p):
        t=p.read_text().split();assert t[0]=="v"
        pos={int(x) for x in t[1:] if int(x)>0}
        v={}
        for k,vals in DOM.items():
            found=[x for x in vals if self.ids[k,x] in pos];assert len(found)==1;v[k]=found[0]
        return v
    def matches(self,v):
        pos={self.ids[k,x] for k,x in v.items()}
        return all(any((i>0)==(abs(i) in pos) for i in c) for c in self.cs)
def build(name,rules,fix):
    f=CNF();k=FAMILIES[name][2]
    # Independent factor relations, not a blocking clause for every global state.
    if "energy" in rules or "momentum" in rules:f.relation(("nu","decay"),lambda nu,lam:lam==nu*k)
    if name!="CYCLIC" and ("poisson" in rules or "momentum" in rules):f.relation(("pressure",),lambda b:b==1)
    if name=="CYCLIC" and "momentum" in rules:f.relation(("nonlinear",),lambda e:e==1)
    for key,val in fix.items():f.fixed(key,val)
    return f
ALL=("energy","poisson","momentum","divergence")
TESTS=[
 ("abc_exact","ABC",ALL,{"nu":1,"amp":2}),
 ("abc_second_viscosity","ABC",ALL,{"nu":2}),
 ("abc_wrong_pressure","ABC",ALL,{"pressure":-1}),
 ("abc_wrong_decay","ABC",ALL,{"nu":2,"decay":1}),
 ("abc_energy_only_wrong_pressure","ABC",("energy",),{"pressure":0}),
 ("abc_energy_poisson_wrong_pressure","ABC",("energy","poisson"),{"pressure":0}),
 ("tg_exact","TG",ALL,{"nu":2}),
 ("tg_wrong_decay","TG",ALL,{"nu":1,"decay":1}),
 ("tg_wrong_pressure","TG",ALL,{"pressure":0}),
 ("cyclic_nonlinear_jet","CYCLIC",ALL,{"nu":1}),
 ("cyclic_missing_advection","CYCLIC",ALL,{"nonlinear":0}),
 ("cyclic_energy_poisson_missing_advection","CYCLIC",("energy","poisson","divergence"),{"nonlinear":0}),
 ("cyclic_double_advection","CYCLIC",ALL,{"nonlinear":2}),
 ("energy_growth","ABC",("energy",),{"decay":-1}),
]
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--compile-only",action="store_true")
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    vals=[dict(zip(DOM,v)) for v in itertools.product(*DOM.values())]
    cache={n:[exact(n,v) for v in vals] for n in FAMILIES}
    rows=[]
    for label,name,rules,fix in TESTS:
        cnf=build(name,rules,fix);valid=[]
        for v,q in zip(vals,cache[name]):
            yes=all(q[k] for k in rules) and all(v[k]==x for k,x in fix.items())
            assert cnf.matches(v)==yes,(label,v,q)
            if yes:valid.append(v)
        source=out/(label+".cnf");cert=out/(label+".cert");cnf.output(source)
        row=dict(test=label,family=name,rules=rules,fixed=fix,reference_count=len(valid),clauses=len(cnf.cs),
          source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),status="UNKNOWN")
        if not a.compile_only:
            r=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(source),str(cert),
                "--seconds",str(a.seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=a.seconds+25)
            row["core_output"]=r.stdout
            try:ans=json.loads(r.stdout)
            except ValueError:ans={}
            st=ans.get("status","UNKNOWN")
            if r.returncode==0 and st=="SAT":
                v=cnf.decode(cert);q=exact(name,v)
                assert valid and cnf.matches(v) and all(q[k] for k in rules)
                row.update(status="SAT",witness=v,physics=q)
            elif r.returncode==0 and st=="UNSAT":
                assert not valid;row.update(status="UNSAT")
            elif st not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT"):raise RuntimeError((label,st,r.stderr))
            if cert.exists():row["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
        rows.append(row);print("NS_DYNAMICS_ROW",json.dumps(row),flush=True)
    s=dict(rows=rows,universal_regularity="UNKNOWN",registered_nhc_certificate=False,
       note="SAT for ABC/TG full ansatz; cyclic SAT is only a local jet. UNSAT limited to encoded hypotheses.")
    (out/"summary.json").write_text(json.dumps(s,indent=2))
    print("NS_DYNAMICS_SUMMARY",json.dumps({k:sum(r["status"]==k for r in rows) for k in ("SAT","UNSAT","UNKNOWN")}),flush=True)
if __name__=="__main__":main()
