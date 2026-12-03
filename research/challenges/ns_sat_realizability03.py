#!/usr/bin/env python3
"""ORCH03: split real SAT relaxations into exact NS initial witnesses and conditional exclusions.
Pure Fourier arithmetic copied from DYNAMICS02/03 source f86afcecf8e78d2ca6a94a0c43c78d0ea67b6798.
No spatial truncation, no numerical PDE trajectory, no CDCL fallback.
"""
import argparse,json,subprocess,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
import ns_sat_cross_theory02 as ct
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
def curl(u):
    return tuple(plus(deriv(u[(i+2)%3],(i+1)%3),times(deriv(u[(i+1)%3],(i+2)%3),-1)) for i in range(3))
def adv(u,v):
    return tuple(plus(*(product(u[j],deriv(v[i],j)) for j in range(3))) for i in range(3))
def vlap(u):return tuple(lap(p) for p in u)
def at0(p):
    re=sum((v[0] for v in p.values()),F(0));im=sum((v[1] for v in p.values()),F(0))
    assert im==0
    return re
def pressure(c):
    # grad p = - grad Delta^{-1} div c.
    div=divergence(c);p={}
    for k,v in div.items():
        n=sum(x*x for x in k);assert n
        p[k]=scale(v,F(1,n))
    return p,tuple(deriv(p,j) for j in range(3))
def filtered(u,k2min):
    return tuple({k:v for k,v in q.items() if sum(x*x for x in k)>=k2min} for q in u)
def initial(v):
    a,b,c,d,e,f=v
    x,y,z=[times(trig(i,True),F(1,2)) for i in range(3)]
    return (plus(times(z,a),times(y,d)),plus(times(x,b),times(z,e)),plus(times(y,c),times(x,f)))


def sin(j,m=1):
    return {tuple(m*x for x in k):scale(v,F(1,2)) for k,v in trig(j,True).items()}
def cos(j,m=1):
    return {tuple(m*x for x in k):scale(v,F(1,2)) for k,v in trig(j,False).items()}
def gradnorm(u):
    return sum(inner(tuple(deriv(q,j) for q in u),tuple(deriv(q,j) for q in u)) for j in range(3))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def k2(k): return sum(x*x for x in k)
def serial(u):
    return [[[list(k),str(v[0]),str(v[1])] for k,v in sorted(q.items())] for q in u]
def audit(u,nu=F(1),maximum=False,other_larger=False):
    assert not divergence(u) and nu>0
    assert all(v[0]==q.get(tuple(-x for x in k),ZERO)[0] and
               v[1]==-q.get(tuple(-x for x in k),ZERO)[1]
               for q in u for k,v in q.items())
    C=adv(u,u);p,gp=pressure(C)
    N=vmul(vadd(C,gp),-1)
    ut=vadd(vmul(vlap(u),nu),N)
    assert not divergence(ut)
    assert not any(vadd(ut,C,gp,vmul(vlap(u),-nu)))
    source=plus(*(product(deriv(u[i],j),deriv(u[j],i)) for i in range(3) for j in range(3)))
    assert lap(p)==times(source,-1)
    w=curl(u);wt=curl(ut)
    assert wt==vadd(vmul(vlap(w),nu),adv(w,u),vmul(adv(u,w),-1))
    e=inner(u,ut);z=inner(w,wt)
    d=nu*gradnorm(u);dz=nu*gradnorm(w)
    prod=inner(w,adv(w,u))
    assert e==-d and z==prod-dz and inner(u,N)==0 and inner(u,gp)==0
    uh=filtered(u,2);uth=filtered(ut,2);nh=filtered(N,2)
    eh=inner(uh,uth);dh=nu*gradnorm(uh);fh=inner(uh,nh)
    assert eh==fh-dh
    Wv=tuple(at0(q) for q in w);W=dot(Wv,Wv)
    stretching=dot(Wv,tuple(at0(q) for q in adv(w,u)))
    diff=nu*dot(Wv,tuple(at0(q) for q in vlap(w)))
    material=dot(Wv,tuple(at0(q) for q in vadd(wt,adv(u,w))))
    assert material==stretching+diff
    # Pressure Hessian contraction uses DYNAMICS03 sign convention.
    pc=-sum(Wv[i]*at0(deriv(deriv(p,i),j))*Wv[j] for i in range(3) for j in range(3))
    if maximum:
        # Componentwise triangle inequality, saturated at origin: global maximum on T^3.
        assert W>0 and all(v[1]==0 for q in w for v in q.values())
        assert all(abs(at0(q))==sum(abs(v[0]) for v in q.values()) for q in w)
        assert diff<=0
    if other_larger:
        # Evaluate at y=pi exactly (cos ky*pi=(-1)^ky), x=z=0.
        v=[sum(v[0]*((-1)**(abs(k[1])%2)) for k,v in q.items()) for q in w]
        assert dot(v,v)>W
    facts={
      "energy_decay_local_growth":e<0 and W>0 and material>0,
      "energy_decay_enstrophy_growth":e<0 and z>0,
      "energy_decay_high_band_growth":e<0 and eh>0,
      "negative_pressure_local_growth":pc<0 and material>0 and W>0,
      "nonmaximum_growth_without_positive_stretch":other_larger and W>0 and stretching<=0 and material>0,
      "energy_decay_maximum_growth":maximum and e<0 and material>0,
      # Strict pointwise growth at a global maximizer at t=0 implies
      # M(t)>M(0) for sufficiently small t>0 by smooth local existence.
      "energy_decay_peak_growth":maximum and e<0 and material>0,
    }
    # For exact two-shell instantaneous states, the enstrophy derivative
    # weights low and high band energy derivatives by 1 and 2.
    support=set(k2(k) for q in u for k in q)
    if support <= {1,2}:
        assert z==e+eh
    if support=={1}:
        assert eh==0 and z==e
    return {"field":serial(u),"nu":str(nu),"support":sorted(support),"E_dot":str(e),
        "Z_dot":str(z),"EH_dot":str(eh),"high_transfer":str(fh),"high_dissipation":str(dh),
        "stretch_integral":str(prod),"enstrophy_dissipation":str(dz),"omega_squared":str(W),
        "local_stretch":str(stretching),"local_diffusion":str(diff),"local_material_half_rate":str(material),
        "pressure_contraction":str(pc),"proved_global_max_at_origin":maximum,"proved_not_max":other_larger,
        "facts":facts}

def witness_fields():
    # Reuse an independently checked DYNAMICS05 pressure witness.
    yield "pressure",initial((0,1,-1,-2,2,-2)),False,False
    # Sign-aligned curl coefficients: triangle inequality certifies maximum.
    yield "max_stretch",initial((-10,-5,5,5,-5,5)),True,False
    # High-band growth and enstrophy growth, with nonzero dependence on all
    # three coordinates and exact two-shell support.
    yield "two_shell",(
      plus(times(sin(1),16),sin(2)),{},
      plus(times(sin(0),16),times(product(sin(1),cos(0)),-16))),False,False
    # Exact shear; local growth by diffusion away from the global maximum.
    yield "shear",(plus(sin(1),times(sin(1,2),F(-1,3))),{},{}),False,True

def core(out,name,n,clauses,seconds):
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf %d %d\n"%(n,len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses))
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
        "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
    r=json.loads(p.stdout)
    if p.returncode or r.get("status") not in ("SAT","UNSAT") or not cert.is_file():
        raise RuntimeError((name,r,p.stderr))
    return r,cert,{"cnf_sha256":ct.digest(src),"certificate_sha256":ct.digest(cert)}
def select(out,name,rows,seconds):
    ids=[i for i,r in enumerate(rows,1) if r["facts"][name]]
    n=len(rows)
    cs=[list(range(1,n+1))]+[[-i,-j] for i in range(1,n+1) for j in range(i+1,n+1)]
    cs.extend([-i] for i in range(1,n+1) if i not in ids)
    r,cert,hashes=core(out,name,n,cs,seconds)
    if r["status"]=="SAT":
        selected=[int(x) for x in cert.read_text().split()[1:] if x!="v" and 0<int(x)<=n]
        assert len(selected)==1 and selected[0] in ids
        j=selected[0]-1;field, u, m, o=list(witness_fields())[j]
        assert rows[j]==dict(name=field,**audit(u,maximum=m,other_larger=o))
        return dict(query=name,verdict="SAT_LOCAL_INTERVAL" if name=="energy_decay_peak_growth" else "SAT_EXACT_INITIAL_WITNESS",
           witness=rows[j]["name"],native=r["status"],**hashes)
    assert not ids
    return dict(query=name,verdict="UNKNOWN_OUTSIDE_FINITE_WITNESSES",native=r["status"],**hashes)

def angular_initial_jet():
    # R3 analytic construction, not a periodic-to-R3 inference.
    # Near a point p, use A_z=y^2/2+y^4/4, so curl A=(y+y^3,0,0).
    # Smooth cutoff identically 1 near origin, then disjoint copies
    # at Qp for all 48 signed permutation matrices (p=(4,8,12)).
    # Equivariant under full cubic reflection/permutation group.
    # At p: omega=(0,0,-1), stretching=0, Lap omega=(0,0,-6).
    # Therefore D_t |omega|^2/2=6nu >0.
    # Angular moment of compact initial data vanishes by reflection symmetry.
    # The instantaneous torque integral is zero: u_t shares symmetry;
    # outside support u_t=-grad p, isotropic integral stress cancels
    # leading quadrupole, inversion cancels first moment, so grad p=O(r^-6).
    # Thus integral x cross u_t is absolutely convergent at t=0.
    # Not a machine-certified global angular-momentum conservation theorem;
    # equality to the time derivative of an absolutely convergent moment
    # over a time interval requires a separate weighted regularity audit.
    return {"query":"zero_angular_rate_local_growth","verdict":"ANALYTIC_INITIAL_TORQUE_WITNESS_PENDING_REVIEW",
       "domain":"R3","viscosity":"1","local_vorticity_squared":"1","local_stretch":"0",
       "local_material_half_rate":"6","initial_angular_momentum":[0,0,0],"initial_torque_integral":[0,0,0],
       "scope":"analytic compact smooth initial construction; weighted time differentiability not certified"}

def conditional_queries():
    r=ct.row;eq=ct.eq
    one=ct.base("general")+eq(eh=1)+eq(z=1,e=-1)
    two=ct.base("general")+eq(z=1,e=-1,eh=-1)
    empty=ct.base("general")+eq(eh=1)
    return [
     ("unit_shell_Z_growth",one,[r(True,z=1)],"UNSAT"),
     ("unit_shell_high_growth",one,[r(True,eh=1)],"UNSAT"),
     ("initially_empty_high_band_growth",empty,[r(True,eh=1)],"UNSAT"),
     ("two_shell_Z_growth_high_nonpositive",two,[r(True,z=1),r(eh=-1)],"UNSAT"),
     ("two_shell_Z_growth_high_not_above_total_loss",two,[r(True,z=1),r(e=-1,eh=-1)],"UNSAT"),
     ("two_shell_Z_growth_low_nonnegative",two,[r(True,z=1),r(el=1)],"UNSAT"),
     ("two_shell_Z_growth_transfer_below_required",two,[r(True,z=1),r(dl=1,dh=2,fh=-1)],"UNSAT"),
     ("two_shell_energy_loss_Z_and_high_growth",two,[r(True,e=-1),r(True,z=1),r(True,eh=1)],"SAT"),
     ("unit_shell_energy_loss_local_growth",one,[r(True,e=-1),r(True,q=1)],"SAT"),
     ("maximum_growth_nonpositive_stretch",ct.base("maximum"),[r(True,q=1),r(a=-1)],"UNSAT"),
    ]
def conditional(out,name,b,query,expect,seconds):
    inputs=b+query;x,proof=ct.fm(inputs)
    clauses=[[i+1] for i in range(len(query))]
    if proof is not None:
        ct.audit_proof(inputs,proof);a,s,w=proof
        support=[i for i in range(len(query)) if w[len(b)+i]>0]
        assert support;clauses.append([-(i+1) for i in support])
        kept=list(range(len(b)))+[len(b)+i for i in support]
        ct.audit_proof([inputs[i] for i in kept],(a,s,tuple(w[i] for i in kept)))
        evidence={"weights":[str(v) for v in w],"result":[str(v) for v in a],"strict":s,"support":support,
            "rows":[{"coefficients":[str(v) for v in row],"strict":strict} for row,strict in inputs]}
        expected="UNSAT"
    else:
        assert all(ct.satisfies(inp,x) for inp in inputs)
        evidence={"model":{k:str(v) for k,v in zip(ct.NAMES,x)}};expected="SAT"
    path=out/(name+".theory.json");ct.dump(path,evidence)
    result,cert,hashes=core(out,name,len(query),clauses,seconds)
    assert result["status"]==expected==expect
    return dict(query=name,verdict="UNSAT_CONDITIONAL" if expected=="UNSAT" else "SAT_RELAXATION",
        native=expected,theory_sha256=ct.digest(path),**hashes)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    rows=[dict(name=name,**audit(u,maximum=m,other_larger=o)) for name,u,m,o in witness_fields()]
    ct.dump(out/"exact_initial_fields.json",rows)
    for row in rows:
        print("NS_ORCH03_FIELD",json.dumps({k:v for k,v in row.items() if k!="field"}),flush=True)
    results=[select(out,name,rows,a.seconds) for name in rows[0]["facts"]]
    results.append(angular_initial_jet())
    for r in results: print("NS_ORCH03_WITNESS",json.dumps(r),flush=True)
    extra=[conditional(out,*q,a.seconds) for q in conditional_queries()]
    for r in extra: print("NS_ORCH03_CONDITIONAL",json.dumps(r),flush=True)
    # This assertion prevents finite UNSAT from being interpreted as a global exclusion.
    summary={"prior_relaxations":len(results),"exact_periodic_initial_witnesses":sum(r["verdict"]=="SAT_EXACT_INITIAL_WITNESS" for r in results),
      "local_interval_existence":sum(r["verdict"]=="SAT_LOCAL_INTERVAL" for r in results),
      "analytic_R3_torque_pending_review":1,
      "unresolved_periodic_witnesses":sum(r["verdict"]=="UNKNOWN_OUTSIDE_FINITE_WITNESSES" for r in results),
      "conditional_unsat":sum(r["verdict"]=="UNSAT_CONDITIONAL" for r in extra),
      "conditional_sat_relaxation":sum(r["verdict"]=="SAT_RELAXATION" for r in extra),
      "universal_regularity":"UNKNOWN","registered_nhc_certificate":False,
      "results":results,"conditional":extra}
    ct.dump(out/"summary.json",summary)
    print("NS_ORCH03_SUMMARY",json.dumps({k:v for k,v in summary.items() if k not in ("results","conditional")}),flush=True)
if __name__=="__main__":main()
