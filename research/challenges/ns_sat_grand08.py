#!/usr/bin/env python3
"""GRAND08: unify exact enstrophy production, pressure and viscous curvature on R3.
Initial jets only. Finite tests are not trajectory or global regularity proofs.
"""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_grand07 as v7

p,geo,core,lg,require,dump,nl=v7.p,v7.geo,v7.core,v7.lg,v7.require,v7.dump,v7.nl
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_PHYSICAL_ENSTROPHY_CURVATURE_INITIAL_NU1"
SOURCE="c5fe77ee658f684ce2a3205c3b7f04134df4d040"
IJ=p.IJ

def physical(spec):
    _,H,L,G=v7.basis()
    u=geo.field(spec);w=geo.curl(u)
    Araw=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
    Sraw=[[geo.add((Araw[i][j],Q(1,2)),(Araw[j][i],Q(1,2))) for j in range(3)] for i in range(3)]
    A=[[p.lift(a) for a in row] for row in Araw]
    S=[[p.lift(a) for a in row] for row in Sraw]
    W=list(map(p.lift,w));R=p.traceprod(A,A)
    require(not p.add(*[(A[i][i],1) for i in range(3)]),"divergence")
    B=p.add(*[(p.mul(x,x),1) for x in W])
    Aw=[p.add(*[(p.mul(A[i][j],W[j]),1) for j in range(3)]) for i in range(3)]
    Sw=[p.add(*[(p.mul(S[i][j],W[j]),1) for j in range(3)]) for i in range(3)]
    require(Aw==Sw,"vorticity annihilated by antisymmetric gradient")
    stretch=sum((p.inner(a,a) for a in Aw),Q(0))
    iso=p.inner(R,B)/3
    F=[[p.add((p.mul(W[i],W[j]),1),(B,-Q(1,3) if i==j else Q(0))) for j in range(3)] for i in range(3)]
    require(not p.add(*[(F[i][i],1) for i in range(3)]),"trace-free pressure test")
    F2=sum((p.inner(F[i][j],F[i][j]) for i,j in IJ),Q(0))
    require(F2==Q(2,3)*p.inner(B,B),"exact pressure test norm")
    X=p.inner(R,R)
    rhs=[-p.inner(R,p.lift(l)) for l in L]
    coeff=v7.solve(G,rhs)
    lap0=geo.add(*[(l,c) for l,c in zip(L,coeff)])
    res=p.add((R,1),(p.lift(lap0),1))
    res2=p.inner(res,res)
    require(0<=res2<=X and res2==X-v7.dot(coeff,rhs),"Poisson residual")
    require(all(p.inner(res,p.lift(l))==0 for l in L),"residual orthogonality")
    h=[sum((p.inner(F[i][j],p.lift(Hk[i][j])) for i,j in IJ),Q(0)) for Hk in H]
    dual=v7.solve(G,h)
    dual2=Q(3,2)*v7.dot(h,dual)
    require(0<=dual2<=F2,"dual projection")
    pair=v7.dot(coeff,h)
    H0=[[geo.add(*[(hk[i][j],c) for hk,c in zip(H,coeff)]) for j in range(3)] for i in range(3)]
    require(pair==sum((p.inner(F[i][j],p.lift(H0[i][j])) for i,j in IJ),Q(0)),
            "signed pressure replay")
    rad=Q(2,3)*res2*(F2-dual2)
    root,e=nl.root_cap(rad);nl.check_root(rad,root,e)
    # P = int w.S.w. Material derivative gives |A w|^2 - w.H.w
    # plus diffusion; transport integrates to zero.
    Lw=[p.parent.lap(a) for a in w]
    LS=[[p.parent.lap(a) for a in row] for row in Sraw]
    visc=sum((2*geo.integ(Lw[i],Sraw[i][j],w[j])+geo.integ(w[i],LS[i][j],w[j])
              for i,j in IJ),Q(0))
    visc_replay=-2*sum((geo.integ(geo.deriv(w[i],k),Sraw[i][j],geo.deriv(w[j],k))
               +2*geo.integ(geo.deriv(w[i],k),geo.deriv(Sraw[i][j],k),w[j])
               for i,j in IJ for k in range(3)),Q(0))
    require(visc==visc_replay,"P diffusion integration by parts")
    E,Z,P,D,N,V=p.parent.moments(spec)
    production=sum((geo.integ(w[i],Araw[i][j],w[j]) for i,j in IJ),Q(0))
    require(production==P and E>0 and Z>0 and D>0,"production replay")
    return dict(E=str(E),Z=str(Z),P=str(P),D=str(D),N=str(N),V=str(V),stretch=str(stretch),
        pressure_iso=str(iso),pressure_dev_pair=str(pair),pressure_radius=str(root),
        root_exponent=e,rad=str(rad),visc_P=str(visc),source_norm2=str(X),residual2=str(res2),
        F2=str(F2),dual2=str(dual2),coeff=list(map(str,coeff)),rhs=list(map(str,rhs)),
        h=list(map(str,h)),dual=list(map(str,dual)))

def verify_base(b,G):
    coeff,rhs,h,dual=[list(map(Q,b[k])) for k in ("coeff","rhs","h","dual")]
    require(all(len(x)==len(G) for x in (coeff,rhs,h,dual)),"projection vector size")
    require(all(v7.dot(g,c)==y for c,ys in ((coeff,rhs),(dual,h)) for g,y in zip(G,ys)),
        "Gram replay")
    X,res,F2,dual2,pair,rad,root=map(Q,(b[k] for k in
        ("source_norm2","residual2","F2","dual2","pressure_dev_pair","rad","pressure_radius")))
    require(res==X-v7.dot(coeff,rhs) and dual2==Q(3,2)*v7.dot(h,dual)
        and pair==v7.dot(h,coeff) and 0<=res<=X and 0<=dual2<=F2
        and rad==Q(2,3)*res*(F2-dual2),"pressure arithmetic")
    nl.check_root(rad,root,b["root_exponent"])

def classify(lo,hi):
    require(lo<=hi,"interval reversed")
    return "POSITIVE" if lo>0 else "NEGATIVE" if hi<0 else "ZERO" if lo==hi==0 else "UNKNOWN"

def row(c,b):
    E,Z,P,D,N,V,stretch,iso,pair,rad,visc=map(Q,(b[k] for k in
        ("E","Z","P","D","N","V","stretch","pressure_iso","pressure_dev_pair","pressure_radius","visc_P")))
    A=Q(p.g.AMP);q=c["q"];s=c["sign"]
    E*=A*A;Z*=A*A*q**4;P*=s*A**3*q**9;D*=A*A*q**8
    N*=s*A**3*q**13;V*=A*A*q**12
    require((E,Z,P,D,N,V)==tuple(map(Q,(c[k] for k in ("E","Z","P","D","N","W")))),"parent jet drift")
    require(Q(c["Z_dot"])==P-D,"parent enstrophy derivative")
    k=A**4*q**14;stretch*=k;pc=(iso-pair)*k;pw=rad*k
    visc*=s*A**3*q**13;Ddot=N-2*V
    Zdot=P-D
    Pdot0=stretch+pc+visc
    lo,hi=Pdot0-pw-Ddot,Pdot0+pw-Ddot
    return dict(profile=c["profile"],q=q,sign=s,group=c["group"],E=str(E),Z=str(Z),
        production=str(P),viscous_loss=str(D),Z_dot=str(Zdot),P_over_D=str(P/D),
        stretching_feedback=str(stretch),pressure_lower=str(pc-pw),pressure_upper=str(pc+pw),
        production_viscous_derivative=str(visc),D_dot=str(Ddot),
        Z_ddot_lower=str(lo),Z_ddot_upper=str(hi),pressure_sign=classify(pc-pw,pc+pw),
        curvature_sign=classify(lo,hi),growth_sign=classify(Zdot,Zdot))

def replay(c,b,r):
    require(r==row(c,b),"physical jet replay")
    z=Q(r["Z_dot"]);P,D=Q(r["production"]),Q(r["viscous_loss"])
    lo,hi=Q(r["Z_ddot_lower"]),Q(r["Z_ddot_upper"])
    k=Q(r["stretching_feedback"])+Q(r["production_viscous_derivative"])-Q(r["D_dot"])
    require(z==P-D and Q(r["P_over_D"])*D==P and
            lo-k==Q(r["pressure_lower"]) and hi-k==Q(r["pressure_upper"]),
            "independent balance replay")

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    _,_,_,cases,_=p.prev.panel()
    profiles=p.parent.SPECS+p.FRESH
    for i,spec in enumerate(p.FRESH,len(p.parent.SPECS)):
        stats=p.parent.moments(spec)
        for q,s in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(p.fresh_jet(i,stats,q,s,"FRESH_STRESS" if q>=128 else "FRESH"))
    require(len(cases)==112,"frozen GRAND06/07 panel")
    G=v7.basis()[3];bases=[]
    for i,spec in enumerate(profiles):
        b=physical(spec);verify_base(b,G);bases.append(b)
        print("NS_GRAND08_PROFILE",i,flush=True)
    rows=[row(c,bases[c["profile"]]) for c in cases]
    dump(out/"candidates.json",dict(scope=SCOPE,source_parent=SOURCE,source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)),grand07_sha256=lg.sha(Path(v7.__file__)),
        profiles=profiles,bases=bases,cases=cases,rows=rows))
    data=json.loads((out/"candidates.json").read_text())
    require(data["bases"]==bases and data["cases"]==cases,"evidence archive drift")
    for b in data["bases"]:verify_base(b,G)
    for c,r in zip(data["cases"],data["rows"]):replay(c,data["bases"][c["profile"]],r)
    tests={
        "growth":lambda r:r["growth_sign"]=="POSITIVE",
        "growth_acceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="POSITIVE",
        "growth_deceleration":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="NEGATIVE",
        "growth_curvature_unknown":lambda r:r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="UNKNOWN",
        "pressure_reinforces_P":lambda r:r["pressure_sign"]=="POSITIVE",
        "pressure_attenuates_P":lambda r:r["pressure_sign"]=="NEGATIVE",
        "pressure_unknown":lambda r:r["pressure_sign"]=="UNKNOWN",
        "pressure_attenuates_but_growth_accelerates":lambda r:r["pressure_sign"]=="NEGATIVE" and
            r["growth_sign"]=="POSITIVE" and r["curvature_sign"]=="POSITIVE",
        "negative_control":lambda r:False}
    pools={k:{i+1 for i,r in enumerate(rows) if f(r)} for k,f in tests.items()}
    receipts={k:core.native(out,k,rows,v,"SAT" if v else "UNSAT") for k,v in pools.items()}
    # Exact fixed-energy scaling obstruction for every base profile with P != 0:
    # P_q/D_q = sign*AMP*q*P_base/D_base. Check all finite data.
    require(all(Q(r["P_over_D"])==r["sign"]*p.g.AMP*r["q"]*
        Q(bases[r["profile"]]["P"])/Q(bases[r["profile"]]["D"]) for r in rows),"scaling law")
    tamper=0
    for key in ("Z_dot","Z_ddot_lower","pressure_upper","P_over_D"):
        bad=dict(rows[0]);bad[key]=str(Q(bad[key])+1)
        try:replay(cases[0],bases[cases[0]["profile"]],bad)
        except ValueError:tamper+=1
        else:raise ValueError("tampered physical budget accepted")
    summary=dict(scope=SCOPE,cases=len(rows),profiles=len(profiles),basis_size=len(G),
        counts={k:len(v) for k,v in pools.items()},
        groups={g:{k:sum(rows[i-1]["group"]==g for i in v) for k,v in pools.items()}
                for g in p.GROUPS},tamper_controls=tamper,native_sat=sum(v["status"]=="SAT" for v in receipts.values()),
        native_unsat=sum(v["status"]=="UNSAT" for v in receipts.values()),decisions=receipts,
        scope_limit="Initial jets only; no prediction of maximum, singularity or global trajectory",
        open_obligation="Bound signed integrated enstrophy growth on actual arbitrary-data smooth R3 prefixes",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary);print("NS_GRAND08_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
