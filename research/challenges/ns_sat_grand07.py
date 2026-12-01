#!/usr/bin/env python3
"""GRAND07: certified whole-space pressure contraction projection, initial jets only."""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
import ns_sat_grand06 as p

geo,core,lg,require,dump,nl=p.geo,p.core,p.lg,p.require,p.dump,p.nl
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_PRESSURE_HESSIAN_PROJECTION_INITIAL_NU1"
SOURCE="03aa3a834ab0547ce9197be8206193ab6fbb1d9f"
IJ=p.IJ

def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))

def solve(G,v):
    # Positive definite Gram matrix, exact elimination. No numerical inverse.
    n=len(v);a=[list(row)+[rhs] for row,rhs in zip(G,v)]
    for k in range(n):
        pivot=a[k][k];require(pivot>0,"nonpositive Gram pivot")
        for i in range(k+1,n):
            if a[i][k]:
                t=a[i][k]/pivot
                for j in range(k+1,n+1):a[i][j]-=t*a[k][j]
                a[i][k]=Q(0)
    x=[Q(0)]*n
    for i in reversed(range(n)):
        x[i]=(a[i][-1]-dot(a[i][i+1:n],x[i+1:]))/a[i][i]
    require(all(dot(row,x)==rhs for row,rhs in zip(G,v)),"Gram solve replay")
    return x

@lru_cache(None)
def factor_cap(m,d,parts=8):
    # Exact power-to-Bernstein conversion after affine mapping each subinterval.
    a=tuple(map(Q,geo.poly(m,d)));n=len(a)-1;ans=Q(0)
    for k in range(parts):
        l=Q(-1)+Q(2*k,parts);h=Q(2,parts)
        t=[sum((a[i]*comb(i,j)*l**(i-j)*h**j for i in range(j,n+1)),Q(0))
           for j in range(n+1)]
        b=[sum((t[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)),Q(0))
           for i in range(n+1)]
        # Endpoint and midpoint reconstruction checks; Bernstein convex hull.
        require(b[0]==sum((a[i]*l**i for i in range(n+1)),Q(0)) and
                b[-1]==sum((a[i]*(l+h)**i for i in range(n+1)),Q(0)),
                "Bernstein endpoints")
        require(sum((b[i]*Q(comb(n,i),2**n) for i in range(n+1)),Q(0))==
                sum((a[i]*(l+h/2)**i for i in range(n+1)),Q(0)),"Bernstein midpoint")
        ans=max(ans,max(map(abs,b)))
    return ans

def sup_component(poly):
    ans=Q(0)
    for key,v in poly.items():
        term=abs(v)
        for m,d in key:term*=factor_cap(m,d)
        ans+=term
    return ans

@lru_cache(None)
def basis():
    # 27 C4 compact trial potentials, no artificial boundary conditions on p.
    phi=[{tuple((m,0) for m in ijk):Q(1)} for ijk in itertools.product(range(3),repeat=3)]
    H=[[[geo.deriv(geo.deriv(a,i),j) for j in range(3)] for i in range(3)] for a in phi]
    L=[geo.add(*[(h[i][i],1) for i in range(3)]) for h in H]
    G=[[geo.integ(a,b) for b in L] for a in L]
    require(all(G[i][i]>0 and G[i][j]==G[j][i] for i in range(len(G))
                for j in range(len(G))),"Gram symmetry")
    # Full Hessian and Laplacian Gram matrices agree by compact-support IBP.
    for i in range(len(G)):
        for j in range(i+1):
            require(sum((geo.integ(H[i][a][b],H[j][a][b]) for a,b in IJ),Q(0))==G[i][j],
                    "Hessian Gram replay")
    return phi,H,L,G

def projection(spec,base):
    _,H,L,G=basis()
    u=geo.field(spec);raw=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
    Sraw=[[geo.add((raw[i][j],Q(1,2)),(raw[j][i],Q(1,2))) for j in range(3)] for i in range(3)]
    A=[[p.lift(a) for a in row] for row in raw]
    S=[[p.lift(a) for a in row] for row in Sraw]
    require(not p.add(*[(S[i][i],1) for i in range(3)]),"trace-free strain")
    R=p.traceprod(A,A);B=p.frob(A,A)
    X,Y,C=map(Q,(base[k] for k in ("Q","B","C")))
    require((p.inner(R,R),p.inner(B,B),p.inner(R,B))==(X,Y,C),"source moment replay")
    T=p.add((R,Y),(B,-X))
    F=[[p.mul(T,S[i][j]) for j in range(3)] for i in range(3)]
    rhs=[-p.inner(R,p.lift(a)) for a in L]
    coeff=solve(G,rhs)
    # Orthogonal projection of -R onto span(Delta phi_j).
    residual2=X-dot(coeff,rhs)
    lap0=geo.add(*[(a,c) for a,c in zip(L,coeff)])
    res=p.add((R,1),(p.lift(lap0),1))
    require(p.inner(res,res)==residual2 and 0<=residual2<=X,"Poisson residual norm")
    require(all(p.inner(res,p.lift(a))==0 for a in L),"Poisson residual orthogonality")
    h=[sum((p.inner(F[i][j],p.lift(Hk[i][j])) for i,j in IJ),Q(0)) for Hk in H]
    pair=dot(h,coeff)
    H0=[[geo.add(*[(hk[i][j],c) for hk,c in zip(H,coeff)]) for j in range(3)] for i in range(3)]
    require(pair==sum((p.inner(F[i][j],p.lift(H0[i][j])) for i,j in IJ),Q(0)),
            "pressure contraction replay")
    # H_res^dev is orthogonal to the trial deviatoric Hessians.
    # Their Gram is (2/3)G, since tr H = Delta p.
    dual=solve(G,h);dual2=Q(3,2)*dot(h,dual)
    combo=p.inner(T,T)
    require(combo==Y*Y*X+X*X*Y-2*X*Y*C and combo>=0,"weighted source norm")
    M2=min(Q(base["M"])**2,sum((sup_component(Sraw[i][j])**2 for i,j in IJ),Q(0)))
    F2=M2*combo
    require(0<=dual2<=F2,"dual projection bound")
    rad=Q(2,3)*residual2*(F2-dual2)
    root,e=nl.root_cap(rad);nl.check_root(rad,root,e)
    den=(X+Y)**2
    return dict(coeff=list(map(str,coeff)),rhs=list(map(str,rhs)),h=list(map(str,h)),
        dual=list(map(str,dual)),residual2=str(residual2),source_norm2=str(X),pair=str(pair),
        strain_sup2=str(M2),weighted_source_norm2=str(combo),F2_cap=str(F2),
        dual_projection2=str(dual2),rad=str(rad),root=str(root),root_exponent=e,
        shift=str(-4*pair/den),width=str(4*root/den))

def audit_projection(a,base,G):
    X,Y,C=map(Q,(base[k] for k in ("Q","B","C")))
    coeff,rhs,h,dual=[list(map(Q,a[k])) for k in ("coeff","rhs","h","dual")]
    require(all(len(v)==len(G) for v in (coeff,rhs,h,dual)),"projection vector size")
    require(all(dot(row,coeff)==r and dot(row,dual)==z for row,r,z in zip(G,rhs,h)),"projection replay")
    res=X-dot(coeff,rhs);pair=dot(coeff,h);dual2=Q(3,2)*dot(dual,h)
    combo=X*Y*(X+Y-2*C);F2=Q(a["strain_sup2"])*combo
    rad=Q(2,3)*res*(F2-dual2);root=Q(a["root"])
    require(0<=res<=X and 0<=dual2<=F2 and 0<=Q(a["strain_sup2"])<=Q(base["M"])**2,
            "projection range")
    require(tuple(map(Q,(a["residual2"],a["source_norm2"],a["pair"],a["weighted_source_norm2"],
                        a["F2_cap"],a["dual_projection2"],a["rad"])))==
            (res,X,pair,combo,F2,dual2,rad),"projection arithmetic")
    nl.check_root(rad,root,a["root_exponent"])
    require(Q(a["shift"])==-4*pair/(X+Y)**2 and Q(a["width"])==4*root/(X+Y)**2,
            "projection interval")
    return Q(a["shift"]),Q(a["width"])

def intersect(c,old,proj):
    r,ct,w=old[2:5];shift,width=proj
    scale=Q(p.g.AMP)*c["q"]**5
    newct=ct+c["sign"]*scale*shift;neww=scale*width
    lo=max(ct-w,newct-neww);hi=min(ct+w,newct+neww)
    require(lo<=hi,"inconsistent certified pressure intervals")
    return (*old[:3],(lo+hi)/2,(hi-lo)/2,*old[5:])

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    _,_,_,cases,_=p.prev.panel()
    profiles=p.parent.SPECS+p.FRESH
    for i,spec in enumerate(p.FRESH,len(p.parent.SPECS)):
        stats=p.parent.moments(spec)
        for q,sign in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(p.fresh_jet(i,stats,q,sign,"FRESH_STRESS" if q>=128 else "FRESH"))
    require([sum(c["group"]==k for c in cases) for k in p.GROUPS]==[32,36,24,12,8],"GRAND06 panel drift")
    bases=[];projected=[];G=basis()[3]
    for i,s in enumerate(profiles):
        b=p.pressure_moments(s);z=projection(s,b)
        audit_projection(z,b,G);bases.append(b);projected.append(z)
        print("NS_GRAND07_PROFILE",i,"residual_ratio",float(Q(z["residual2"])/Q(z["source_norm2"])),flush=True)
    for c in cases:c["pressure_interval"]=p.pressure_jet(bases[c["profile"]],c["q"],c["sign"])
    old=[p.feature(c,bases[c["profile"]]) for c in cases]
    new=[intersect(c,f,audit_projection(projected[c["profile"]],bases[c["profile"]],G))
         for c,f in zip(cases,old)]
    specs=p.catalog();before=[p.make_row(s,old) for s in specs];rows=[p.make_row(s,new) for s in specs]
    cap=Q(before[0]["peaks"]["TRAIN"])
    def pools(rs):
        return ({i+1 for i,r in enumerate(rs) if max(map(Q,r["upper"]))<=cap},
                {i+1 for i,r in enumerate(rs) if max(map(Q,r["lower"]))<=cap})
    c0,m0=pools(before);c1,m1=pools(rows)
    require(len(c0)==0 and len(m0)==300,"GRAND06 result regression")
    require(c0<=c1<=m1<=m0,"candidate monotonicity")
    for a0,a1 in zip(before,rows):
        require(all(Q(l0)<=Q(l1)<=Q(u1)<=Q(u0) for l0,l1,u1,u0 in
                    zip(a0["lower"],a1["lower"],a1["upper"],a0["upper"])),"score interval monotonicity")
    dump(out/"candidates.json",dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand06_sha256=lg.sha(Path(p.__file__)),
        profiles=profiles,cases=cases,pressure_moments=bases,projections=projected,
        baseline_training_cap=str(cap),old_rows=before,rows=rows,
        old_pressure_intervals=[list(map(str,f[2:5])) for f in old],
        new_pressure_intervals=[list(map(str,f[2:5])) for f in new]))
    data=json.loads((out/"candidates.json").read_text())
    require(data["projections"]==projected and data["pressure_moments"]==bases and data["cases"]==cases,
            "projection evidence archive drift")
    audit_old=[p.feature(c,data["pressure_moments"][c["profile"]]) for c in data["cases"]]
    audit_new=[intersect(c,f,audit_projection(data["projections"][c["profile"]],
                 data["pressure_moments"][c["profile"]],G)) for c,f in zip(data["cases"],audit_old)]
    for r,s in zip(data["old_rows"],specs):p.replay(r,s,audit_old)
    for r,s in zip(data["rows"],specs):p.replay(r,s,audit_new)
    require(pools(data["old_rows"])==(c0,m0) and pools(data["rows"])==(c1,m1),"pool replay")
    groups={"certified_all_panel":c1,"not_refuted_all_panel":m1,
            "newly_refuted":m0-m1,"unresolved":m1-c1,"negative_control":set()}
    receipts={name:core.native(out,name,rows,pool,"SAT" if pool else "UNSAT") for name,pool in groups.items()}
    tamper=0;z=projected[0];b=bases[0]
    for key in ("shift","width","rad","residual2","dual_projection2"):
        bad=dict(z);bad[key]=str(Q(z[key])+1)
        try:audit_projection(bad,b,G)
        except ValueError:tamper+=1
        else:raise ValueError("tampered projection accepted")
    ratios=[n[4]/o[4] for o,n in zip(old,new) if o[4]>0]
    summary=dict(scope=SCOPE,cases=len(cases),profiles=len(profiles),trial_basis=len(G),candidates=len(rows),
        old_certified=len(c0),old_not_refuted=len(m0),certified_all_panel=len(c1),
        not_refuted_all_panel=len(m1),newly_refuted=len(m0-m1),unresolved=len(m1-c1),
        narrowed_intervals=sum(n[4]<o[4] for o,n in zip(old,new)),
        width_ratio_min=str(min(ratios)),width_ratio_max=str(max(ratios)),
        width_ratio_mean=str(sum(ratios)/len(ratios)),tamper_controls=tamper,
        native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),decisions=receipts,
        scope_limit="Exact compact initial jets and conditional whole-space pressure contraction intervals; no time enclosure",
        open_obligation="Uniform signed continuum energy clock along actual smooth prefixes for arbitrary R3 data; independent analytical review",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary);print("NS_GRAND07_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
