#!/usr/bin/env python3
"""ENERGY37: conditional R3 product gate, exact local moments and scalar obstruction."""
import argparse,copy,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
A=Q(27,16)
NUS=(Q(1),Q(1,100))
QS=(1,2,4,8,16,32)
OFFSETS=(-2,-1,0,1,2)
ZS=(Q(1,128),Q(1,16),Q(1,2),Q(1),Q(2),Q(4))
MULT=(1,2)
RATIOS=(Q(0),Q(1,2),Q(1),Q(5,4),Q(2))
CS=(Q(1,2),Q(1),Q(2))
JS=(0,1,2,4,8,16)
COMPACT="R3_COMPACT_H1_INITIAL_MOMENTS"
LOCAL="SYNTHETIC_LOCAL_MOMENTS"
SCALAR="SCALAR_RELAXATION_NOT_PDE"
def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,x):
    p.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+"\n")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def moment(E,Z,D,P,nu):
    require(E>0 and Z>0 and D>0 and nu>0,"invalid moments")
    F=E*Z;L=2-A*F/nu**4
    Ed=-2*nu*Z;Zd=P-nu*D;Fd=Ed*Z+E*Zd;Ld=-A*Fd/nu**4
    production_ok=P<=0 or P**4<=16*(Z*D)**3
    moment_ok=E*D>=2*Z*Z
    valid=production_ok and moment_ok
    upper=A*Z**3/nu**3
    # Independent fourth-power form of the optimized Young estimate.
    require(16*(Z*D)**3<=(nu*D+upper)**4,"Young polynomial violation")
    quotient_numerator=Zd*L-Z*Ld
    if valid:
        require(Zd<=upper and Fd<=-nu*Z*Z*L,"differential inequality violation")
        if L>0:require(quotient_numerator<=0,"invariant quotient violation")
    return dict(E=str(E),Z=str(Z),D=str(D),P=str(P),nu=str(nu),F=str(F),L=str(L),
                Edot=str(Ed),Zdot=str(Zd),Fdot=str(Fd),Ldot=str(Ld),
                quotient_numerator=str(quotient_numerator),upper_Zdot=str(upper),
                production_ok=production_ok,moment_ok=moment_ok,admissible=valid,
                large_gate=L>0,small_gate=F<=nu**4/128,
                immediate_half_damping=P<=nu*D/2)
def dyadic(b,q,nu):
    p=b[0]*b[1]*q**4
    n=0
    while p*Q(2)**(4*n)>nu**4:
        n-=1;require(n>=-4096,"amplitude search budget")
    while p*Q(2)**(4*(n+1))<=nu**4:
        n+=1;require(n<=4096,"amplitude search budget")
    require(p*Q(2)**(4*n)<=nu**4<p*Q(2)**(4*(n+1)),"dyadic bracket")
    return n
def compact(b,q,nu,mode,off):
    require(q in QS and nu in NUS and mode in ("adaptive","fixed_energy"),"foreign compact metadata")
    require((mode=="adaptive" and off in OFFSETS) or (mode=="fixed_energy" and off==0),"offset")
    n=dyadic(b,q if mode=="adaptive" else 1,nu)+off
    a=Q(2)**n
    E,Z,P,D,_=b
    d=moment(E*a*a,Z*a*a*q**4,D*a*a*q**8,P*a**3*q**9,nu)
    require(d["admissible"],"compact moment inequality")
    if mode=="adaptive" and off==0:
        require(d["large_gate"] and not d["small_gate"],"new strict gate witness")
    if d["small_gate"]:require(d["immediate_half_damping"],"old gate mismatch")
    return dict(scope=COMPACT,q=q,mode=mode,offset=off,amp_power=n,**d)
def local(z,m,p):
    require(z in ZS and m in MULT and p in RATIOS,"foreign local fixture")
    E=Q(1);nu=Q(1);D=2*z*z*m;P=p*D
    return dict(scope=LOCAL,z=str(z),mult=m,ratio=str(p),**moment(E,z,D,P,nu))
def scalar(c,j):
    require(c in CS and j in JS,"foreign scalar fixture")
    r=Q(2)**(-j);t=1-r*r
    E=4*c*r;Z=c/r;D=Q(81,16)*Z**3
    exact_zdot=c/(2*r**3)
    P=exact_zdot+D
    d=moment(E,Z,D,P,Q(1))
    require(Q(d["Edot"])==-2*c/r and Q(d["Zdot"])==exact_zdot and Q(d["Fdot"])==0,"scalar derivative drift")
    require(d["admissible"]==(c>=1),"scalar obstruction gate drift")
    return dict(scope=SCALAR,c=str(c),j=j,r=str(r),t=str(t),**d)
def replay(x,b):
    s=x["scope"]
    if s==COMPACT:
        require(x==compact(b,x["q"],Q(x["nu"]),x["mode"],x["offset"]),"compact source replay")
        a=Q(2)**x["amp_power"];q=x["q"]
        require(Q(x["E"])/a**2==b[0] and Q(x["Z"])/(a*a*q**4)==b[1] and Q(x["P"])/(a**3*q**9)==b[2] and Q(x["D"])/(a*a*q**8)==b[3],"inverse scaling")
    elif s==LOCAL: require(x==local(Q(x["z"]),x["mult"],Q(x["ratio"])),"local source replay")
    elif s==SCALAR:
        require(x==scalar(Q(x["c"]),x["j"]),"scalar source replay")
        require(Q(x["F"])==4*Q(x["c"])**2 and Q(x["E"])**2==16*Q(x["c"])**2*(1-Q(x["t"])),"scalar closed-form identity")
    else:raise ValueError("foreign scope")
    E,Z,D,P,nu,F,L=map(lambda k:Q(x[k]),("E","Z","D","P","nu","F","L"))
    Zd=P-nu*D
    require(F==E*Z and L==2-A*F/nu**4 and Q(x["Fdot"])==E*Zd-2*nu*Z**2,"independent product replay")
    if x["admissible"] and L>0:
        # Derivative in quotient-rule form; not a new continuum certificate.
        qd=(Zd*L+A*Z*Q(x["Fdot"])/nu**4)/L**2
        require(qd<=0 and Q(x["Fdot"])<=-nu*Z*Z*L,"independent gate check")
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arithmetic-only",action="store_true");a=p.parse_args()
    out=a.out;out.mkdir(parents=True,exist_ok=False)
    b=geo.stats(geo.SPEC)
    rows=[compact(b,q,nu,"adaptive",off) for nu in NUS for q in QS for off in OFFSETS]
    rows.extend(compact(b,q,nu,"fixed_energy",0) for nu in NUS for q in QS)
    rows.extend(local(z,m,p) for z in ZS for m in MULT for p in RATIOS)
    rows.extend(scalar(c,j) for c in CS for j in JS)
    path=out/"candidates.json"
    dump(path,dict(scope="FINITE_INITIAL_OR_SCALAR_FIXTURES",base=list(map(str,b)),rows=rows))
    payload=json.loads(path.read_text());require(payload["base"]==list(map(str,b)),"base drift");rows=payload["rows"]
    for x in rows:replay(x,b)
    for nu in NUS:
        fixed=[x for x in rows if x["scope"]==COMPACT and x["mode"]=="fixed_energy" and Q(x["nu"])==nu]
        require(len(fixed)==len(QS) and len({x["E"] for x in fixed})==1 and any(x["large_gate"] for x in fixed) and any(not x["large_gate"] for x in fixed),"fixed energy obstruction")
    bads=[]
    for field,val in (("scope","PDE"),("F","999"),("L","999"),("Fdot","999"),("amp_power",999),("q",3),("production_ok",False),("quotient_numerator","999")):
        x=copy.deepcopy(rows[2]);x[field]=val;bads.append(x)
    for field,val in (("r","999"),("admissible",False),("Zdot","999"),("t","0")):
        x=copy.deepcopy(rows[-1]);x[field]=val;bads.append(x)
    for x in bads:
        try:replay(x,b)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests=(
        ("large_gate_not_small",lambda x:x["scope"]==COMPACT and x["large_gate"] and not x["small_gate"],"SAT"),
        ("large_gate_product_violation",lambda x:x["admissible"] and x["large_gate"] and Q(x["Fdot"])> -Q(x["nu"])*Q(x["Z"])**2*Q(x["L"]),"UNSAT"),
        ("large_gate_quotient_violation",lambda x:x["admissible"] and x["large_gate"] and Q(x["quotient_numerator"])>0,"UNSAT"),
        ("enstrophy_growth_product_decay",lambda x:x["scope"]==LOCAL and x["admissible"] and x["large_gate"] and Q(x["Zdot"])>0 and Q(x["Fdot"])<0,"SAT"),
        ("fixed_energy_concentration_rejected",lambda x:x["scope"]==COMPACT and x["mode"]=="fixed_energy" and not x["large_gate"],"SAT"),
        ("scalar_large_data_obstruction",lambda x:x["scope"]==SCALAR and x["admissible"] and Q(x["Fdot"])==0 and Q(x["Zdot"])>0 and not x["large_gate"],"SAT"),
        ("scalar_negative_control",lambda x:x["scope"]==SCALAR and x["large_gate"] and not x["admissible"],"SAT"),
        ("small_gate_half_damping_violation",lambda x:x["admissible"] and x["small_gate"] and not x["immediate_half_damping"],"UNSAT"),
    )
    decisions={}
    for name,pred,want in tests:
        pool={i+1 for i,x in enumerate(rows) if pred(x)}
        status="SAT" if pool else "UNSAT";require(status==want,"unexpected finite result "+name)
        decisions[name]=dict(count=len(pool),status=status)
        if not a.arithmetic_only:decisions[name].update(core.native(out,name,rows,pool,status))
    result=dict(scope="CONDITIONAL_R3_GATE_AND_SCALAR_RELAXATION",catalog=len(rows),compact=72,
        synthetic_local=60,scalar=18,large_threshold="32/27",old_threshold="1/128",
        compact_large_gate=sum(x["scope"]==COMPACT and x["large_gate"] for x in rows),
        compact_small_gate=sum(x["scope"]==COMPACT and x["small_gate"] for x in rows),
        tamper_rejected=len(bads),catalog_sha256=sha(path),decisions=decisions,
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_ENERGY37_SUMMARY",json.dumps(result),flush=True)
if __name__=="__main__":main()
