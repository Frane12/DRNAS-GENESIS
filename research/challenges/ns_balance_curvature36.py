#!/usr/bin/env python3
"""Exact periodic boundary jets and conditional R3 absorption controls."""
import argparse,copy,json
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_dynamics02 as f
import ns_sat_dynamics03 as d
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
POLS=(
 ((0,1,0),(1,0,0),(1,1,-2)),
 ((0,1,1),(1,1,-1),(1,1,-2)),
 ((0,2,1),(1,2,-2),(2,-1,-1)),
 ((0,1,-1),(1,0,0),(1,1,-2)),
)
AMPS=((1,1,1),(1,2,1),(2,1,1),(1,1,2))
NUS=(Q(1),Q(1,100))
KS=((1,0,0),(0,1,1),(1,1,1))
SCOPE="T3_EXACT_INITIAL_BALANCE_JETS"
R3="R3_COMPACT_H1_INITIAL_MOMENTS_CONDITIONAL_GATE"
def require(ok,msg):
    if not ok:raise ValueError(msg)
def dump(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True)+"\n")
def mode(k,v,sine):
    neg=tuple(-x for x in k)
    return tuple({k:(Q(0),-Q(a,2)),neg:(Q(0),Q(a,2))} if sine and a else
                 {k:(Q(a,2),Q(0)),neg:(Q(a,2),Q(0))} if a else {} for a in v)
def initial(i,j):
    return f.vadd(*(f.vmul(mode(k,v,l==2),a) for l,(k,v,a) in enumerate(zip(KS,POLS[i],AMPS[j]))))
def dot(u,v):
    # independent zero-mode pairing; no full convolution or conjugation ambiguity
    re=im=Q(0)
    for p,q in zip(u,v):
        for k,z in p.items():
            w=q.get(tuple(-x for x in k),f.ZERO)
            x,y=f.mul(z,w);re+=x;im+=y
    require(im==0,"nonreal pairing")
    return re
def grads(u):return tuple(tuple(f.deriv(p,j) for p in u) for j in range(3))
def D(w):return sum(dot(v,v) for v in grads(w))
def S(u):
    return tuple(tuple(f.times(f.plus(f.deriv(u[i],j),f.deriv(u[j],i)),Q(1,2))
                       for j in range(3)) for i in range(3))
def mv(A,v):
    return tuple(f.plus(*(f.product(A[i][j],v[j]) for j in range(3))) for i in range(3))
def rhs(u,nu):
    adv=d.adv(u,u);p,g=d.pressure(adv)
    v=f.vadd(f.vmul(d.vlap(u),nu),f.vmul(adv,-1),f.vmul(g,-1))
    require(not f.divergence(v),"projection failure")
    source=f.plus(*(f.product(f.deriv(u[i],j),f.deriv(u[j],i)) for i in range(3) for j in range(3)))
    require(f.lap(p)==f.times(source,-1),"pressure Poisson drift")
    return v,p
def jet(i,j,nu):
    v=initial(i,j);require(not f.divergence(v),"initial divergence")
    w=d.curl(v);p0=dot(w,mv(S(v),w));d0=D(w)
    require(p0!=0 and d0>0,"zero-production triad")
    a=nu*d0/p0;u=f.vmul(v,a);w=d.curl(u);s=S(u);sw=mv(s,w)
    E=dot(u,u)/2;Z=dot(w,w)/2;P=dot(w,sw);loss=nu*D(w)
    require(P==loss and P>0,"critical amplitude drift")
    u1,p=rhs(u,nu);w1=d.curl(u1)
    require(dot(w,w1)==0 and dot(u,u1)==-2*nu*Z,"initial balance")
    # Full time derivative of projected advection, including all generated modes.
    c1=f.vadd(d.adv(u1,u),d.adv(u,u1));_,gp1=d.pressure(c1)
    u2=f.vadd(f.vmul(d.vlap(u1),nu),f.vmul(c1,-1),f.vmul(gp1,-1))
    require(not f.divergence(u2),"second projection failure")
    w2=d.curl(u2);zdd=dot(w1,w1)+dot(w,w2)
    s1=S(u1);Pdot=2*dot(w1,sw)+dot(w,mv(s1,w))
    Ddot=2*sum(dot(x,y) for x,y in zip(grads(w),grads(w1)))
    hess=tuple(tuple(f.deriv(f.deriv(p,i),j) for j in range(3)) for i in range(3))
    stretch=dot(sw,sw);pressure=-dot(w,mv(hess,w))
    visc1=2*nu*dot(d.vlap(w),sw)
    laps=tuple(tuple(f.lap(x) for x in row) for row in s)
    visc2=nu*dot(w,mv(laps,w))
    require(Pdot==stretch+pressure+visc1+visc2 and zdd==Pdot-nu*Ddot,"curvature identity")
    # Independently compare direct vorticity equation.
    require(w1==f.vadd(d.adv(w,u),f.vmul(d.adv(u,w),-1),f.vmul(d.vlap(w),nu)),"vorticity equation")
    return dict(scope=SCOPE,i=i,j=j,nu=str(nu),amplitude=str(a),E=str(E),Z=str(Z),
       P=str(P),D=str(D(w)),Zdot="0",Zddot=str(zdd),Pdot=str(Pdot),Ddot=str(Ddot),
       stretch=str(stretch),pressure=str(pressure),visc1=str(visc1),visc2=str(visc2))
def compact(b,a,q,nu):
    E,Z,P,D0,_=b
    E*=a*a;Z*=a*a*q**4;P*=a**3*q**9;D0*=a*a*q**8
    gate=E*Z<=nu**4/128
    require(P<=0 or P**4<=16*(Z*D0)**3,"Sobolev fixture violation")
    require(E*D0>=2*Z*Z,"spectral moment violation")
    if gate:require(P<=nu*D0/2,"conditional gate violation")
    return dict(scope=R3,a=str(a),q=q,nu=str(nu),E=str(E),Z=str(Z),P=str(P),D=str(D0),admitted=gate)
def replay(r,b):
    if r["scope"]==SCOPE:
        require(r["Zdot"]=="0" and Q(r["P"])==Q(r["nu"])*Q(r["D"]),"balance drift")
        require(Q(r["Pdot"])==sum(Q(r[k]) for k in ("stretch","pressure","visc1","visc2")),"pressure drift")
        require(Q(r["Zddot"])==Q(r["Pdot"])-Q(r["nu"])*Q(r["Ddot"]),"second derivative drift")
        require(r==jet(r["i"],r["j"],Q(r["nu"])),"source jet mismatch")
    elif r["scope"]==R3:
        require(r==compact(b,Q(r["a"]),r["q"],Q(r["nu"])),"compact replay")
    else:raise ValueError("foreign scope")
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arithmetic-only",action="store_true");a=p.parse_args()
    out=a.out;out.mkdir(parents=True,exist_ok=False)
    base=geo.stats(geo.SPEC)
    rows=[]
    for i in range(len(POLS)):
        for j in range(len(AMPS)):
            for nu in NUS:rows.append(jet(i,j,nu))
        print("NS_BALANCE36_PROGRESS",json.dumps(dict(polarization=i,rows=len(rows))),flush=True)
    # Zero-production controls cannot be tuned to positive viscous balance.
    controls=[mode((0,1,0),(1,0,0),True),f.vmul(f.FAMILIES["ABC"][0],Q(1,2))]
    for u in controls:
        w=d.curl(u);require(dot(w,mv(S(u),w))==0 and D(w)>0,"zero-production control")
    for amp in (Q(1,10**6),Q(1,10**3),Q(1),Q(10000)):
        for q in (1,4,16):
            for nu in NUS:rows.append(compact(base,amp,q,nu))
    path=out/"candidates.json";dump(path,dict(rows=rows));rows=json.loads(path.read_text())["rows"]
    for r in rows:replay(r,base)
    # Independent viscosity scaling on matched exact jets.
    for i in range(0,32,2):
        u,v=rows[i:i+2];ratio=Q(v["nu"])/Q(u["nu"])
        require(Q(v["amplitude"])==ratio*Q(u["amplitude"]) and Q(v["Zddot"])==ratio**4*Q(u["Zddot"]),"viscosity scaling")
    bads=[]
    for key,val in (("scope","PDE"),("P","999"),("pressure","999"),("Zddot","999"),("amplitude","999")):
        r=copy.deepcopy(rows[0]);r[key]=val;bads.append(r)
    for key,val in (("E","999"),("admitted",not rows[-1]["admitted"]),("D","999")):
        r=copy.deepcopy(rows[-1]);r[key]=val;bads.append(r)
    for r in bads:
        try:replay(r,base)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests=(
        ("balanced_growth",lambda r:r["scope"]==SCOPE and Q(r["Zddot"])>0,"SAT"),
        ("balanced_decay",lambda r:r["scope"]==SCOPE and Q(r["Zddot"])<0,None),
        ("balanced_zero_curvature",lambda r:r["scope"]==SCOPE and Q(r["Zddot"])==0,None),
        ("boundary_identity_violation",lambda r:r["scope"]==SCOPE and Q(r["Zddot"])!=Q(r["Pdot"])-Q(r["nu"])*Q(r["Ddot"]),"UNSAT"),
        ("R3_gate_admission",lambda r:r["scope"]==R3 and r["admitted"],"SAT"),
        ("R3_gate_rejected",lambda r:r["scope"]==R3 and not r["admitted"],"SAT"),
        ("R3_gate_violation",lambda r:r["scope"]==R3 and r["admitted"] and Q(r["P"])>Q(r["nu"])*Q(r["D"])/2,"UNSAT"),
    )
    decisions={}
    for name,pred,expected in tests:
        pool={i+1 for i,r in enumerate(rows) if pred(r)}
        status="SAT" if pool else "UNSAT"
        require(expected is None or status==expected,"catalog expectation "+name)
        decisions[name]=dict(count=len(pool),status=status)
        if not a.arithmetic_only:decisions[name].update(core.native(out,name,rows,pool,status))
    result=dict(scope="EXACT_INITIAL_JETS_AND_CONDITIONAL_R3_GATE",periodic_cases=32,compact_cases=24,
       zero_production_controls=2,tamper_rejected=len(bads),decisions=decisions,
       actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_BALANCE36_SUMMARY",json.dumps(result),flush=True)
if __name__=="__main__":main()
