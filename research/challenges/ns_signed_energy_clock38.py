#!/usr/bin/env python3
"""CLOCK38: exact signed scalar clock ledger and compact initial moments."""
import argparse,copy,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
SCOPE="SCALAR_CLOCK_FIXTURES_NOT_PDE"
R3="R3_COMPACT_H1_INITIAL_MOMENTS"
GATE=Q(27,32)
NUS=(Q(1),Q(1,100))
AMPS=(Q(1,10000),Q(1),Q(10000))
SCALES=(1,4,16)
LENS=(1,2,4,8,16,32)
def require(ok,msg):
    if not ok:raise ValueError(msg)
def dump(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+"\n")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def specs():
    # tuple is (rho,b,g); G=exp(A), all exact rational.
    signed=((3,3,2),(3,-1,2),(3,3,2),(3,3,2),(3,-1,2))
    ans=[("signed",Q(1,2),signed),
         ("zero_production",Q(1,2),((1,0,2),)),
         ("negative_production",Q(1,4),((1,-1,2),(3,-2,2))),
         ("variable_rho",Q(1,2),((1,1,2),(7,-2,3))),
         ("tight",Q(1,2),((3,3,Q(5,2)),(3,-2,3)))]
    for n in LENS:ans.append(("stationary_%02d"%n,Q(1,2),((3,2,2),)*n))
    for n in (1,2,4,8):ans.append(("decay_%02d"%n,Q(1,2),((3,1,2),)*n))
    return ans
def path(i):
    name,y0,seq=specs()[i];y=y0;G=Q(1);J=Q(0);peak=Q(0);pos=Q(0);rows=[];entry=0 if y**4>GATE else None
    for k,(rho,b,g) in enumerate(seq,1):
        rho,b,g=map(Q,(rho,b,g));require(rho>=1 and g>1 and (b<=0 or b**4<=8*rho**3),"invalid scalar coefficients")
        inc=(1-1/g)*b/((rho+1)*G)
        y1=g*y-(g-1)*b/(rho+1)
        require(y>0 and y1>0,"nonpositive clock")
        J+=inc;G*=g;peak=max(peak,J);pos+=max(Q(0),inc)
        require(y1==G*(y0-J),"integrating factor drift")
        if entry is None and y1**4>GATE:entry=k
        rows.append(dict(rho=str(rho),b=str(b),g=str(g),y0=str(y),y1=str(y1),G=str(G),
                         J=str(J),increment=str(inc),peak_J=str(peak),positive_only=str(pos)))
        y=y1
    return dict(scope=SCOPE,i=i,name=name,y_initial=str(y0),rows=rows,y_final=str(y),
        max_J=str(peak),positive_only=str(pos),margin=str(y0-peak),
        positive_only_margin=str(y0-pos),gate_entry=entry)
def replay_path(r):
    i=r["i"];require(type(i) is int and 0<=i<len(specs()),"foreign path")
    name,y0,seq=specs()[i];require(r["name"]==name and Q(r["y_initial"])==y0 and len(r["rows"])==len(seq),"source drift")
    G=Q(1);J=Q(0);pos=Q(0);peak=Q(0);old=y0;entry=0 if y0**4>GATE else None
    for k,(row,coeff) in enumerate(zip(r["rows"],seq),1):
        rho,b,g=map(Q,coeff)
        require((Q(row["rho"]),Q(row["b"]),Q(row["g"]))==(rho,b,g) and rho>=1 and g>1,"coefficient drift")
        require(b<=0 or b**4<=8*rho**3,"upper production inequality")
        Gnew=G*g
        # Independently integrate exp(-A) over a constant-coefficient piece.
        inc=b*(1/G-1/Gnew)/(rho+1)
        J+=inc;pos+=max(inc,Q(0));peak=max(peak,J)
        new=Gnew*(y0-J)
        require(old>0 and new>0 and new-old*g==-(g-1)*b/(rho+1),"endpoint positivity or affine replay")
        want=dict(rho=str(rho),b=str(b),g=str(g),y0=str(old),y1=str(new),G=str(Gnew),J=str(J),
                  increment=str(inc),peak_J=str(peak),positive_only=str(pos))
        require(row==want,"ledger tamper")
        if entry is None and new**4>GATE:entry=k
        old=new;G=Gnew
    require(r==dict(scope=SCOPE,i=i,name=name,y_initial=str(y0),rows=r["rows"],y_final=str(old),
        max_J=str(peak),positive_only=str(pos),margin=str(y0-peak),
        positive_only_margin=str(y0-pos),gate_entry=entry),"summary drift")
    require(y0-peak>0,"finite prefix positivity lost")
def compact(b,s,a,q,nu):
    require(s in (-1,1) and a in AMPS and q in SCALES and nu in NUS,"foreign compact source")
    E,Z,P,D,_=b
    E*=a*a;Z*=a*a*q**4;P*=s*a**3*q**9;D*=a*a*q**8
    F=E*Z;f=F/nu**4;rho=E*D/(2*Z*Z)
    # b_clock=y*E*P/(2nu Z^2); y^4=1/f.
    sign=(P>0)-(P<0);b4=(E*P/(2*nu*Z*Z))**4/f
    Fdot=E*(P-nu*D)-2*nu*Z*Z
    require(rho>=1 and (sign<=0 or b4<=8*rho**3),"initial inequality")
    # Positive normalized production comparison in fourth powers.
    drift=(P>0 and (E*P/(2*nu*Z*Z))>rho+1)-(P<=0 or (E*P/(2*nu*Z*Z))<rho+1)
    require(drift==(Fdot>0)-(Fdot<0),"local drift replay")
    return dict(scope=R3,sign=s,amplitude=str(a),q=q,nu=str(nu),E=str(E),Z=str(Z),P=str(P),D=str(D),
                f=str(f),rho=str(rho),b_sign=sign,b_fourth=str(b4),Fdot=str(Fdot),
                inside_gate=f<Q(32,27),local_product_decay=Fdot<0)
def replay_compact(r,b):
    s,a,q,nu=r["sign"],Q(r["amplitude"]),r["q"],Q(r["nu"])
    require(r==compact(b,s,a,q,nu),"compact source drift")
    E,Z,P,D=map(lambda k:Q(r[k]),("E","Z","P","D"))
    require(E/a**2==b[0] and Z/(a*a*q**4)==b[1] and P/(s*a**3*q**9)==b[2] and D/(a*a*q**8)==b[3],"inverse scaling")
    # Independent formula: b^4=E^3 P^4/(16 Z^9).
    require(Q(r["b_fourth"])==E**3*P**4/(16*Z**9),"clock coefficient drift")
    rho=Q(r["rho"])
    require((rho+1)**4-Q(256,27)*rho**3==(rho-3)**2*(27*rho*rho+14*rho+3)/27,"ratio polynomial drift")
    if r["inside_gate"]:require(r["local_product_decay"],"strict gate local derivative")
def replay(r,b):
    if r["scope"]==SCOPE:replay_path(r)
    elif r["scope"]==R3:replay_compact(r,b)
    else:raise ValueError("foreign scope")
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arithmetic-only",action="store_true");a=p.parse_args()
    out=a.out;out.mkdir(parents=True,exist_ok=False)
    b=geo.stats(geo.SPEC)
    rows=[path(i) for i in range(len(specs()))]
    rows.extend(compact(b,s,amp,q,nu) for s in (-1,1) for amp in AMPS for q in SCALES for nu in NUS)
    src=out/"candidates.json";dump(src,dict(base=list(map(str,b)),rows=rows))
    payload=json.loads(src.read_text());require(payload["base"]==list(map(str,b)),"base drift");rows=payload["rows"]
    for r in rows:replay(r,b)
    for r in rows:
        if r["scope"]==SCOPE and r["name"].startswith("stationary"):
            n=len(r["rows"]);require(Q(r["y_final"])==Q(1,2) and Q(r["margin"])==Q(1,2)**(n+1)
                    and r["gate_entry"] is None,"stationary obstruction drift")
    bads=[]
    for field,val in (("scope","PDE"),("margin","999"),("max_J","999"),("positive_only","999"),("gate_entry",None)):
        r=copy.deepcopy(rows[0]);r[field]=val;bads.append(r)
    for field,val in (("b","999"),("rho","0"),("increment","999"),("y1","999")):
        r=copy.deepcopy(rows[0]);r["rows"][0][field]=val;bads.append(r)
    r=copy.deepcopy(rows[0]);r["rows"].pop();bads.append(r)
    for field,val in (("b_fourth","999"),("rho","0"),("sign",0),("Fdot","999")):
        r=copy.deepcopy(rows[-1]);r[field]=val;bads.append(r)
    for r in bads:
        try:replay(r,b)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests=(
        ("signed_budget_beats_positive_only",lambda r:r["scope"]==SCOPE and r["gate_entry"] is not None and Q(r["margin"])>0 and Q(r["positive_only_margin"])<=0,"SAT"),
        ("stationary_no_uniform_margin",lambda r:r["scope"]==SCOPE and r["name"].startswith("stationary") and len(r["rows"])>=16 and Q(r["margin"])<Q(1,1000) and r["gate_entry"] is None,"SAT"),
        ("negative_production_outside_gate",lambda r:r["scope"]==R3 and r["b_sign"]<0 and not r["inside_gate"] and r["local_product_decay"],"SAT"),
        ("positive_production_outside_gate",lambda r:r["scope"]==R3 and r["b_sign"]>0 and not r["inside_gate"],"SAT"),
        ("strict_gate_local_violation",lambda r:r["scope"]==R3 and r["inside_gate"] and not r["local_product_decay"],"UNSAT"),
        ("clock_coefficient_violation",lambda r:r["scope"]==R3 and r["b_sign"]>0 and Q(r["b_fourth"])>8*Q(r["rho"])**3,"UNSAT"),
        ("finite_ledger_nonpositive_margin",lambda r:r["scope"]==SCOPE and Q(r["margin"])<=0,"UNSAT"),
    )
    decisions={}
    for name,pred,want in tests:
        pool={i+1 for i,r in enumerate(rows) if pred(r)};status="SAT" if pool else "UNSAT"
        require(status==want,"unexpected finite result "+name)
        decisions[name]=dict(count=len(pool),status=status)
        if not a.arithmetic_only:decisions[name].update(core.native(out,name,rows,pool,status))
    result=dict(scope="SIGNED_CLOCK_FINITE_FIXTURES_ONLY",catalog=len(rows),scalar_paths=len(specs()),compact=36,
        scalar_intervals=sum(len(r["rows"]) for r in rows if r["scope"]==SCOPE),
        signed_example={k:rows[0][k] for k in ("y_initial","margin","positive_only_margin","y_final","gate_entry")},
        tamper_rejected=len(bads),catalog_sha256=sha(src),decisions=decisions,
        actual_R3_signed_prefix_bound="UNKNOWN",actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",
        registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_CLOCK38_SUMMARY",json.dumps(result),flush=True)
if __name__=="__main__":main()
