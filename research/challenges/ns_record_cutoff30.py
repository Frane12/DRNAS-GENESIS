#!/usr/bin/env python3
"""Monotone record cutoff: exact scalar bookkeeping, not PDE evidence."""
import argparse,copy,hashlib,json
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_cover07 as core
SCOPE="SCALAR_RECORD_CUTOFF_LEDGER_ONLY"
PATHS=((1,7,3,7,15,63,2),(4,16,2,64,3,128),(1,1,1,0,1),(31,2,31,255,1),(0,3,0,15,0,127),(63,7,3,7,63,64))
def req(x,m):
    if not x: raise ValueError(m)
def dump(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True)+"\n")
def radius(z,k):
    r=1
    while (2*r)**3<=k*k*(1+z):r*=2
    return r
def generate(i,k,nu):
    zpath=PATHS[i];peak=Q(zpath[0]);rows=[]
    for j,(aa,bb) in enumerate(zip(zpath,zpath[1:])):
        a,b=Q(aa),Q(bb);cuts={Q(0),Q(1)}
        if b>a:
            if a<peak<b:cuts.add((peak-a)/(b-a))
            r=radius(peak,k)*2
            while Q(r**3,k*k)-1<b:
                v=Q(r**3,k*k)-1
                if max(a,peak)<v<b:cuts.add((v-a)/(b-a))
                r*=2
        cuts=sorted(cuts)
        for l,h in zip(cuts,cuts[1:]):
            x=a+(b-a)*l;y=a+(b-a)*h;mid=(x+y)/2
            rec=y>x and x>=peak
            r=radius(max(peak,mid),k)
            # H=Z/(1+R) is a synthetic scalar band mass, never a PDE assumption.
            u=x/(1+r);v=y/(1+r);dt=h-l
            f0=u*u/(2*r*r);f1=v*v/(2*r*r)
            I=dt*(u*u+u*v+v*v)/3
            J=f0-Q(rows[-1]["F1"]) if rows else Q(0)
            W=f1-f0+2*nu*I
            rows.append(dict(t0=str(j+l),t1=str(j+h),Z0=str(x),Z1=str(y),peak0=str(peak),record=rec,R=r,H0=str(u),H1=str(v),F0=str(f0),F1=str(f1),I=str(I),J=str(J),W=str(W)))
            peak=max(peak,y)
    return dict(scope=SCOPE,i=i,k=k,nu=str(nu),rows=rows)
def audit(d):
    req(d["scope"]==SCOPE,"scope")
    i,k,nu=d["i"],d["k"],Q(d["nu"])
    req(type(i) is int and 0<=i<len(PATHS) and k in (1,2) and nu in (Q(1),Q(1,4)),"params")
    source=PATHS[i];t=Q(0);peak=Q(source[0]);oldR=0;oldF=None
    I=W=J=low=totalz=recordI=Q(0);offgate=0;switches=0
    for s in d["rows"]:
        l,h,x,y,p,u,v,f0,f1,iv,jv,wv=map(Q,(s["t0"],s["t1"],s["Z0"],s["Z1"],s["peak0"],s["H0"],s["H1"],s["F0"],s["F1"],s["I"],s["J"],s["W"]))
        n=int(l);r=s["R"];dt=h-l
        req(l==t and 0<dt and n<len(source)-1 and h<=n+1,"missing time or crossing source knot")
        a,b=map(Q,source[n:n+2])
        req(x==a+(b-a)*(l-n) and y==a+(b-a)*(h-n) and p==peak,"source interpolation")
        rec=y>x and x>=peak
        req(s["record"] is rec and not(x<peak<y),"unsplit record crossing")
        # Validate full open interval cutoff against running peak, not just midpoint.
        p0=max(peak,x);p1=max(peak,y)
        req(type(r) is int and r>=1 and r&(r-1)==0 and r>=oldR,"nonmonotone/dyadic cutoff")
        req(r**3<=k*k*(1+p0) and k*k*(1+p1)<=(2*r)**3,"cutoff interior crossing")
        req(k*k*(1+(p0+p1)/2)<(2*r)**3,"incorrect cutoff at constant threshold")
        if rec: req(r**3<=k*k*(1+min(x,y)),"record gate violation")
        elif r**3>k*k*(1+min(x,y)):offgate+=1
        req(u*(1+r)==x and v*(1+r)==y,"synthetic band drift")
        slope=(v-u)/dt
        exactI=u*u*dt+u*slope*dt**2+slope*slope*dt**3/3
        exactW=slope*(u*dt+slope*dt**2/2)/(r*r)+2*nu*exactI
        req(f0==u*u/(2*r*r) and f1==v*v/(2*r*r) and iv==exactI and wv==exactW,"integral drift")
        req(jv==(f0-oldF if oldF is not None else 0) and jv<=0,"positive/tampered jump")
        if oldR and r!=oldR:switches+=1
        intz=dt*(x+y)/2;totalz+=intz
        if rec:low+=dt+intz;recordI+=iv
        I+=iv;J+=jv;W+=wv
        req(2*nu*I==Q(d["rows"][0]["F0"])-f1+J+W,"prefix identity")
        req(2*nu*I<=Q(d["rows"][0]["F0"])+W,"jump-free prefix inequality")
        t=h;peak=max(peak,y);oldR=r;oldF=f1
    req(t==len(source)-1 and low<=t+totalz and recordI<=I,"incomplete record budget")
    return dict(switches=switches,off_record_gate_failures=offgate,record_low=str(low),total_low=str(t+totalz),record_H2=str(recordI),H2=str(I),J=str(J),W=str(W))
def main():
    a=argparse.ArgumentParser();a.add_argument("--out",type=Path,required=True);a.add_argument("--arithmetic-only",action="store_true");a=a.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    rows=[generate(i,k,n) for i in range(len(PATHS)) for k in (1,2) for n in (Q(1),Q(1,4))]
    path=a.out/"candidates.json";dump(path,rows);rows=json.loads(path.read_text())
    summaries=[audit(x) for x in rows]
    bads=[]
    for key,val in (("scope","PDE"),("nu","0")):
        x=copy.deepcopy(rows[0]);x[key]=val;bads.append(x)
    for key,val in (("record",False),("R",3),("I","999"),("J","1"),("W","999"),("peak0","999"),("t0","1/2")):
        x=copy.deepcopy(rows[0]);x["rows"][0][key]=val;bads.append(x)
    x=copy.deepcopy(rows[0]);x["rows"].pop();bads.append(x)
    for x in bads:
        try:audit(x)
        except (ValueError,TypeError,KeyError):pass
        else:raise ValueError("tamper accepted")
    tests={}
    predicates=(("positive_jump",lambda s:Q(s["J"])>0,"UNSAT"),
                ("record_budget_violation",lambda s:Q(s["record_low"])>Q(s["total_low"]) or Q(s["record_H2"])>Q(s["H2"]),"UNSAT"),
                ("off_record_gate_failure",lambda s:s["off_record_gate_failures"]>0,"SAT"),
                ("nontrivial_switches",lambda s:s["switches"]>0,"SAT"))
    for name,pred,want in predicates:
        pool={i+1 for i,s in enumerate(summaries) if pred(s)}
        req(("SAT" if pool else "UNSAT")==want,"catalog "+name)
        if not a.arithmetic_only:tests[name]=core.native(a.out,name,rows,pool,want)
    result=dict(scope=SCOPE,catalog=len(rows),tamper_rejected=len(bads),catalog_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),decisions=tests,summaries=summaries,actual_PDE_flux_bound="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(a.out/"summary.json",result);print("NS_RECORD30_SUMMARY",json.dumps(result),flush=True)
if __name__=="__main__":main()
