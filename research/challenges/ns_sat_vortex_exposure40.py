#!/usr/bin/env python3
"""Native-selected finite T3 vortex-exposure diagnostic; never R3 certification."""
import argparse, copy, hashlib, json, math, subprocess
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_cover07 as core

ROOT=Path(__file__).resolve().parents[2]
PARENT=Path(__file__).with_name("ns_ramp_flux33.py")
BLOB="693b5d4440ccbff56c81f6344dd3d8672a8e714a"
EXACT="FINITE_RATIONAL_LOCAL_EXPOSURE_IDENTITIES_ONLY"
SCOPE="T3_SAMPLED_EFFECTIVE_STRETCHING_DIAGNOSTIC_ONLY"
WS=((0,0,0),(1,0,0),(0,1,0),(1,1,1),(2,-1,1))
SS=(((2,0,0),(0,-1,0),(0,0,-1)),
    ((-2,0,0),(0,1,0),(0,0,1)),
    ((0,1,0),(1,0,0),(0,0,0)),
    ((0,1,1),(1,0,1),(1,1,0)))
GS=(((0,0,0),(0,0,0),(0,0,0)),
    ((1,0,0),(0,-1,0),(0,0,0)),
    ((0,1,0),(0,0,0),(0,0,0)),
    ((0,0,1),(1,0,0),(0,1,0)),
    ((0,0,0),(1,0,0),(0,0,0)))
NUS=(Q(1,100),Q(1,2),Q(1),Q(2))
CONFIGS=((32,1),(48,1),(48,2),(64,1))
HSTEPS=(2,4,8,16,32)

def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):
    p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def dot(a,b):return sum((Q(x)*y for x,y in zip(a,b)),Q(0))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def fields(i,j,k,l):
    return WS[i],SS[j],GS[k],NUS[l]
def row(i,j,k,l):
    w,S,G,nu=fields(i,j,k,l)
    a=dot(w,w); P=dot(w,[dot(s,w) for s in S])
    D=sum((dot(g,g) for g in G),Q(0))
    cols=list(zip(*G))
    dm=sum((dot(w,g)**2 for g in cols),Q(0))/a if a else Q(0)
    dd=D-dm if a else Q(0)
    raw=2*max(Q(0),P/a) if a else Q(0)
    angular=2*max(Q(0),(P-nu*dd)/a) if a else Q(0)
    full=2*max(Q(0),(P-nu*D)/a) if a else Q(0)
    return dict(scope=EXACT,i=i,j=j,k=k,l=l,w2=str(a),P=str(P),D=str(D),
                Dmag=str(dm),Ddir=str(dd),Vraw=str(raw),Vdir=str(angular),Vfull=str(full))
def audit(x):
    req(x["scope"]==EXACT,"scope")
    i,j,k,l=(x[z] for z in ("i","j","k","l"))
    req(all(type(v) is int and 0<=v<m for v,m in zip((i,j,k,l),(len(WS),len(SS),len(GS),len(NUS)))),"catalog")
    w,S,G,nu=fields(i,j,k,l)
    req(sum(S[d][d] for d in range(3))==0 and sum(G[d][d] for d in range(3))==0,"trace")
    a=sum(Q(v*v) for v in w);P=sum(Q(w[b]*S[b][c]*w[c]) for b in range(3) for c in range(3))
    D=sum(Q(v*v) for g in G for v in g)
    dd=sum((dot(cross(w,g),cross(w,g)) for g in zip(*G)),Q(0))/a if a else Q(0)
    dm=D-dd if a else Q(0)
    raw=max(Q(0),2*P/a) if a else Q(0)
    angular=max(Q(0),2*(P-nu*dd)/a) if a else Q(0)
    full=max(Q(0),2*(P-nu*D)/a) if a else Q(0)
    expected=(a,P,D,dm,dd,raw,angular,full)
    req(tuple(Q(x[z]) for z in ("w2","P","D","Dmag","Ddir","Vraw","Vdir","Vfull"))==expected,"independent cross-product replay")
    req(0<=full<=angular<=raw and 2*(P-nu*D)<=full*a,"positive potential order")
    if a:req(dm>=0 and dd>=0 and dm+dd==D,"direction decomposition")
    return True

def exact(out):
    out.mkdir()
    rows=[row(i,j,k,l) for i in range(len(WS)) for j in range(len(SS)) for k in range(len(GS)) for l in range(len(NUS))]
    dump(out/"candidates.json",dict(scope=EXACT,rows=rows))
    rows=json.loads((out/"candidates.json").read_text())["rows"]
    for x in rows:audit(x)
    for name,value in (("scope","R3_PDE"),("i",-1),("Vfull","999"),("Ddir","-1"),("Dmag","999"),("D","-1")):
        bad=copy.deepcopy(rows[-1]);bad[name]=value
        try:audit(bad)
        except (ValueError,TypeError,KeyError,IndexError):pass
        else:raise ValueError("tamper accepted: "+name)
    preds=(
        ("positive_effective",lambda x:Q(x["Vfull"])>0,"SAT"),
        ("direction_depletion",lambda x:Q(x["Vdir"])<Q(x["Vraw"]),"SAT"),
        ("magnitude_depletion",lambda x:Q(x["Vfull"])<Q(x["Vdir"]),"SAT"),
        ("complete_local_absorption",lambda x:Q(x["Vraw"])>0 and Q(x["Vfull"])==0,"SAT"),
        ("order_violation",lambda x:not 0<=Q(x["Vfull"])<=Q(x["Vdir"])<=Q(x["Vraw"]),"UNSAT"),
    )
    decisions={}
    for name,pred,want in preds:
        pool={i+1 for i,x in enumerate(rows) if pred(x)}
        req(("SAT" if pool else "UNSAT")==want,"unexpected finite control")
        decisions[name]=core.native(out,name,rows,pool,want)
    # Independent finite layer-cake identity versus top-cell mass filling.
    count=0
    for vals in ((0,0,0),(0,1,2),(1,1,3),(0,2,2,5),(1,2,3,7)):
        v=sorted(map(Q,vals),reverse=True)
        for cellcap in (Q(1,16),Q(1,4),Q(1,2),Q(1),Q(2)):
            levels=v+[Q(0)]
            layer=sum((levels[i]-levels[i+1])*min(Q(1),cellcap*(i+1)) for i in range(len(v)))
            mass=sum(value*min(cellcap,max(Q(0),1-i*cellcap)) for i,value in enumerate(v))
            req(layer==mass and 0<=layer<=v[0],"layer cake replay");count+=1
    # Analytic periodic controls: shear has alpha=0; ABC at origin, t=0:
    # u=omega=(1,1,1), trace-free velocity gradient cyclic permutation.
    # alpha=1, |grad omega|^2/w2=1; local V=2(1-nu)_+ despite global heat decay.
    abc=[dict(nu=str(nu),Vfull=str(2*max(Q(0),1-nu))) for nu in NUS]
    ans=dict(scope=EXACT,catalog=len(rows),tamper_rejected=6,layer_checks=count,
             decisions=decisions,analytic_shear_V="0",analytic_ABC_origin=abc,
             universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",ans)
    return ans

def capture(np,rows,t,w,grad,G,nu):
    a=np.sum(w*w,axis=0)
    P=np.einsum("ixyz,ijxyz,jxyz->xyz",w,grad,w)
    D=np.sum(G*G,axis=(0,1))
    parallel=np.zeros_like(a);cross2=np.zeros_like(a)
    for j in range(3):
        q=G[:,j]
        parallel+=np.sum(w*q,axis=0)**2
        cross2+=(w[1]*q[2]-w[2]*q[1])**2+(w[2]*q[0]-w[0]*q[2])**2+(w[0]*q[1]-w[1]*q[0])**2
    pos=a>0
    dm=np.divide(parallel,a,out=np.zeros_like(a),where=pos)
    dd=np.divide(cross2,a,out=np.zeros_like(a),where=pos)
    def potential(numerator):
        return np.divide(2*np.maximum(numerator,0),a,out=np.zeros_like(a),where=pos)
    raw=potential(P);angular=potential(P-nu*dd);full=potential(P-nu*D)
    identity=float(np.max(np.abs((dm+dd-D)[pos]))/max(1.,float(np.max(D)))) if np.any(pos) else 0.
    req(identity<1e-10,"directional gradient identity")
    tol=1e-9*max(1.,float(np.max(raw)))
    req(bool(np.all(np.isfinite(full))) and float(np.max(full-angular))<=tol and float(np.max(angular-raw))<=tol,"potential order")
    n=w.shape[1];vol=(2*math.pi)**3;dv=vol/n**3
    # Piecewise-constant CELL model only, NOT a continuum spatial/time bound.
    # Loose drift-independent torus density bound and free-heat comparison.
    # The latter is not an upper bound with a nonzero drift.
    def density(lag,kind):
        if lag==0:return math.inf
        s=lag/32.
        if kind=="nash":return 16*max(1.,(nu*s)**(-1.5))
        return (1/(2*math.pi)+1/math.sqrt(4*math.pi*nu*s))**3
    def describe(v):
        x=np.sort(v.ravel())[::-1];p=np.concatenate(([0.],np.cumsum(x)))
        def layer(lag,kind):
            cap=density(lag,kind)*dv
            if cap>=1:return float(x[0])
            m=min(len(x),int(1/cap))
            return float(cap*p[m]+(max(0.,1-m*cap)*x[m] if m<len(x) else 0.))
        return dict(max=float(x[0]),mean=float(np.mean(x)),active_fraction=float(np.mean(x>0)),
                    volumes={str(z):float(np.count_nonzero(x>z)*dv) for z in (.5,1,2,4,8,16,32)},
                    layer_nash=[layer(j,"nash") for j in range(33)],
                    layer_heat_proxy=[layer(j,"heat") for j in range(33)])
    rows.append(dict(t=float(t),Z=float(.5*np.mean(a)),P=float(np.mean(P)),D=float(nu*np.mean(D)),
                     Dmag=float(nu*np.mean(dm)),Ddir=float(nu*np.mean(dd)),
                     zero_gradient_loss=float(nu*np.mean(np.where(pos,0,D))),
                     identity_error=identity,raw=describe(raw),angular=describe(angular),full=describe(full)))

def numeric(out,n,refine):
    import numpy as np
    out.mkdir()
    req(subprocess.check_output(["git","hash-object",str(PARENT)],cwd=ROOT,text=True).strip()==BLOB,"parent blob changed")
    source=PARENT.read_text()
    # Only instrumentation, smaller comparison grids and shorter report horizon.
    def once(old,new):
        nonlocal source
        req(source.count(old)==1,"source marker drift")
        source=source.replace(old,new)
    once("require(n in (64,96,128)", "require(n in (32,48,64)")
    once("        sample.append(v);prev=v",
         "        exposure_observe(t,w,grad,np.stack([ifft(1j*k[j]*(1j*cross(k,u))) for j in range(3)],axis=1),nu)\n        sample.append(v);prev=v")
    lines=[x for x in source.splitlines() if x.startswith("    result.update(source=SOURCE, nu=nu, prefix_4=")]
    req(len(lines)==1,"parent report marker")
    once(lines[0],"    result.update(source=SOURCE, nu=nu)")
    rows=[]
    def observer(t,w,grad,G,nu):capture(np,rows,t,w,grad,G,nu)
    env=dict(__name__="drnas_exposure_parent",exposure_observe=observer)
    exec(compile(source,str(PARENT)+"#instrumented", "exec"),env)
    raw=out/"parent";raw.mkdir()
    env["numeric"](raw,n,refine,3.)
    par=json.loads((raw/"summary.json").read_text())
    samples=json.loads((raw/"samples.json").read_text())
    req(len(rows)==len(samples)==97,"sample grid")
    for a,b in zip(rows,samples):
        for k in ("t","Z","P","D"):req(abs(a[k]-b[k])<=1e-7*max(1,abs(b[k])),"independent balance replay")
        req(abs(a["D"]-a["Dmag"]-a["Ddir"]-a["zero_gradient_loss"])<1e-9*max(1,a["D"]),"full gradient budget")
    def sampled_integral(i,m,tag,key):
        m=min(i,m)
        if not m:return 0.
        v=[rows[i-j][tag][key][j] for j in range(m+1)]
        return (sum(v)-.5*(v[0]+v[-1]))/32.
    envelopes={}
    for m in HSTEPS:
        h=str(m/32)
        envelopes[h]={}
        for tag in ("raw","angular","full"):
            envelopes[h][tag]={key:max(sampled_integral(i,m,tag,key) for i in range(len(rows))) for key in ("layer_nash","layer_heat_proxy")}
        for key in ("layer_nash","layer_heat_proxy"):
            a,b,c=(envelopes[h][tag][key] for tag in ("raw","angular","full"))
            req(c<=b+1e-9 and b<=a+1e-9,"sampled integral order")
    peaks={tag:{key:max(r[tag][key] for r in rows) for key in ("max","mean","active_fraction")} for tag in ("raw","angular","full")}
    ans=dict(scope=SCOPE,n=n,refine=refine,T=3.,sample_count=len(rows),parent_blob=BLOB,
             source_sha256=hashlib.sha256(PARENT.read_bytes()).hexdigest(),
             parent_peak_Z=par["peak_Z"],parent_Z_final=par["Z_final"],
             parent_crossing=par["first_sampled_crossing"],parent_tail=par["max_near_dealias_tail"],
             parent_energy_error=par["max_energy_error"],parent_enstrophy_error=par["max_enstrophy_error"],
             peaks=peaks,sampled_envelopes=envelopes,max_gradient_identity=max(x["identity_error"] for x in rows),
             actual_R3_exposure_bound="UNKNOWN",continuous_T3_bound="UNKNOWN",
             universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"exposure_samples.json",rows);dump(out/"summary.json",ans)
    print("NS_EXPOSURE40_GRID",json.dumps(ans),flush=True)
    return ans

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    ex=exact(a.out/"exact")
    # Execute numerical diagnostics only after independent native decisions pass.
    rows=[numeric(a.out/("%d-%d"%x),*x) for x in CONFIGS]
    def rel(x,y):return abs(x-y)/max(1e-8,abs(y))
    def diff(a,b):
        values=[rel(a["parent_peak_Z"],b["parent_peak_Z"]),rel(a["parent_Z_final"],b["parent_Z_final"])]
        for t in ("raw","angular","full"):
            for z in ("max","mean","active_fraction"):values.append(rel(a["peaks"][t][z],b["peaks"][t][z]))
            for h in a["sampled_envelopes"]:
                for k in ("layer_nash","layer_heat_proxy"):
                    values.append(rel(a["sampled_envelopes"][h][t][k],b["sampled_envelopes"][h][t][k]))
        return max(values)
    space=diff(rows[1],rows[3]);time=diff(rows[1],rows[2])
    gates=dict(space=space<=.05,time=time<=.02,tail=max(x["parent_tail"] for x in rows[1:])<=.05,
               balance=max(x["parent_energy_error"] for x in rows)<1e-5 and max(x["parent_enstrophy_error"] for x in rows)<1e-4)
    result=dict(scope=SCOPE,exact_cases=ex["catalog"],native_decisions=len(ex["decisions"]),layer_checks=ex["layer_checks"],
                configs=[list(x) for x in CONFIGS],max_space_difference=space,max_time_difference=time,gates=gates,
                diagnostic_status="SAMPLED_QUALIFIED" if all(gates.values()) else "UNKNOWN_REFINEMENT_REQUIRED",
                rows=rows,actual_R3_exposure_bound="UNKNOWN",continuous_T3_bound="UNKNOWN",
                universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(a.out/"summary.json",result);print("NS_EXPOSURE40_SUMMARY",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
if __name__=="__main__":main()
