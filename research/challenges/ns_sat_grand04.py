#!/usr/bin/env python3
"""GRAND04: same-domain R3 exact joint geometry/spectral bounded-storage jets.
Reconstruct GRAND03 finite survivors; adapt ORCH26 bounded-storage idea.
No periodic evidence imported as R3 proof. No trajectory certification.
"""
import argparse,itertools,json,copy
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_grand03 as g
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg

ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_JOINT_BOUNDED_STORAGE_INITIAL_NU1"
COEFF=tuple(map(Q,("-2","-1/2","0","1/2","2")))
SPECS=g.SPECS+(geo.SPEC+((1,(1,1,0),-1),),)
def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,x):
    p.write_text(json.dumps(x,sort_keys=True,indent=2)+"\n")
def d(p,j): return geo.deriv(p,j)
def dd(p,j,k): return d(d(p,j),k)
def lap(p): return geo.add(*[(dd(p,j,j),1) for j in range(3)])
def dot(a,b): return g.dot(a,b)
def cross(a,b): return g.cross(a,b)
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def times(a,k): return tuple(k*x for x in a)

def moments(spec):
    u=geo.field(spec); w=geo.curl(u); L=tuple(lap(p) for p in w)
    E,Z,P,D,det=geo.stats(spec)
    W=sum((geo.integ(p,p) for p in L),Q(0))
    N=-2*sum((geo.integ(L[i],w[k],d(u[i],k))-geo.integ(L[i],u[k],d(w[i],k))
               for i,k in itertools.product(range(3),repeat=2)),Q(0))
    N2=2*sum((geo.integ(d(w[i],j),d(w[k],j),d(u[i],k))
               +geo.integ(d(w[i],j),w[k],dd(u[i],k,j))
               -geo.integ(d(w[i],j),d(u[k],j),d(w[i],k))
               for i,j,k in itertools.product(range(3),repeat=3)),Q(0))
    W2=sum((geo.integ(dd(p,j,k),dd(p,j,k)) for p in w
            for j,k in itertools.product(range(3),repeat=2)),Q(0))
    require(N==N2 and W==W2 and E*D>=2*Z*Z and E>0 and Z>0 and D>0,
            "GRAND02 differentiated-vorticity replay")
    return E,Z,P,D,N,W

def local_parts(spec,x):
    u=geo.field(spec);w=geo.curl(u)
    U=g.vector(u,x);V=g.vector(w,x)
    A=tuple(sum((V[j]*g.evaluate(d(u[i],j),x)-U[j]*g.evaluate(d(w[i],j),x)
                    for j in range(3)),Q(0)) for i in range(3))
    L=g.vector(tuple(lap(p) for p in w),x)
    # independently use curl(u cross omega), div u=div omega=0.
    # product rule evaluated at the point, without building polynomials.
    gu=tuple(g.vector(tuple(d(p,j) for p in u),x) for j in range(3))
    gw=tuple(g.vector(tuple(d(p,j) for p in w),x) for j in range(3))
    cder=[plus(cross(gu[j],V),cross(U,gw[j])) for j in range(3)]
    A2=tuple(cder[(i+1)%3][(i+2)%3]-cder[(i+2)%3][(i+1)%3] for i in range(3))
    require(A==A2,"pointwise rotational curl replay")
    return V,A,L

def scaled_point(parts,q,sign):
    v,n,l=parts;A=Q(g.AMP)
    return times(v,sign*A*q**5),plus(times(n,A**2*q**10),times(l,sign*A*q**9))

def theta_and_derivative(a,b,at,bt):
    aa,bb=dot(a,a),dot(b,b);a1,b1=2*dot(a,at),2*dot(b,bt)
    c=cross(a,b);ct=plus(cross(at,b),cross(a,bt))
    C,Ct=dot(c,c),2*dot(c,ct)
    ab=dot(a,b);abt=dot(at,b)+dot(a,bt)
    require(C==aa*bb-ab**2 and Ct==a1*bb+aa*b1-2*ab*abt,"angle chain-rule replay")
    den=(1+aa)*(1+bb);dent=a1*(1+bb)+(1+aa)*b1
    t=C/den;tt=(Ct-t*dent)/den
    require(0<=t<=1 and tt==(Ct*den-C*dent)/den**2,"bounded angle")
    return t,tt

def jet(i,level,q,sign,group,base,stats,parts):
    k2,x,y,count,_=base
    E,Z,P,D,N,W=stats
    A=Q(g.AMP)
    E*=A**2;Z*=A**2*q**4;P*=sign*A**3*q**9
    D*=A**2*q**8;N*=sign*A**3*q**13;W*=A**2*q**12
    Ed=-2*Z;Zd=P-D;Dd=N-2*W
    f=2*Z**2/(E*D)
    ft=f*(2*Zd/Z-Ed/E-Dd/D)
    require(0<f<=1 and ft==(4*Z*Zd*E*D-2*Z**2*(Ed*D+E*Dd))/(E*D)**2,
            "bounded spectral moment derivative")
    av,at=scaled_point(parts[0],q,sign);bv,bt=scaled_point(parts[1],q,sign)
    dist=sum(abs(a-b) for a,b in zip(x,y))/q**2
    require(g.pair_value(av,bv,dist)==q**2*k2,"GRAND03 pair scaling")
    th,tht=theta_and_derivative(av,bv,at,bt)
    C=th**2/dist**2;Ct=2*th*tht/dist**2
    U=D/(2*Z);Ut=(Dd*Z-D*Zd)/(2*Z**2)
    require(C<=(q**2*k2)**2 and Ut==U*(Dd/D-Zd/Z),"geometry normalization")
    return dict(scope=SCOPE,profile=i,level=str(level),q=q,sign=sign,group=group,
        E=str(E),Z=str(Z),P=str(P),D=str(D),N=str(N),W=str(W),
        E_dot=str(Ed),Z_dot=str(Zd),D_dot=str(Dd),
        f=str(f),f_dot=str(ft),theta=str(th),theta_dot=str(tht),
        C=str(C),C_dot=str(Ct),U=str(U),U_dot=str(Ut),distance=str(dist),
        points=[[str(v/q**2) for v in x],[str(v/q**2) for v in y]],
        omega=[[str(v) for v in av],[str(v) for v in bv]],
        omega_dot=[[str(v) for v in at],[str(v) for v in bt]])

def geom(c,p,B):
    C,Ct,U,Ut=(Q(c[k]) for k in ("C","C_dot","U","U_dot"))
    V=B*U**p;Vt=B*p*U**(p-1)*Ut
    den=C+V;h=C/den;ht=(Ct*V-C*Vt)/den**2
    require(B>0 and U>0 and 0<=h<=1 and ht==Ct/den-h*(Ct+Vt)/den,"geometry storage derivative")
    return h,ht

def source_panel(bases,stats):
    # Recreate the original 40 cases and all 12 GRAND03 bounds from source;
    # no result counts or proof receipts are imported.
    cs=[]
    for i,level in ((i,l) for i in range(3) for l in g.LEVELS):
        qs=(1,2,4,8,16,32,64,256) if i<2 else (1,8,32,256)
        E,Z,P,D,N,W=stats[i]
        for q in qs:
            group="TRAIN" if i<2 and q<=8 else ("STRESS" if q>=64 else "HOLDOUT")
            cs.append(g.make_case(i,level,q,1 if q%4==0 else -1,group,bases[i,level],(E,Z,P,D,Q(0))))
    caps={p:max(g.score(c,p) for c in cs if c["group"]=="TRAIN") for p in (0,1,2)}
    survivors=[];source_rows=[]
    for p,m in itertools.product((0,1,2),(1,2,4,8)):
        B=caps[p]*m;bad=[i+1 for i,c in enumerate(cs) if g.score(c,p)>B]
        source_rows.append(dict(power=p,multiplier=m,B=str(B),violations=bad))
        if not bad:survivors.append((p,m,B))
    require(len(cs)==40 and len(survivors)==8,"GRAND03 exact-head regression mismatch")
    return cs,source_rows,survivors

def row(cases,geo_choice,a,b):
    p,m,B=geo_choice
    vals=[]
    for c in cases:
        _,ht=geom(c,p,B)
        Z=Q(c["Z"]);Zd=Q(c["Z_dot"]);ft=Q(c["f_dot"])
        v=(Zd/(1+Z)-a*ft-b*ht)/Z
        vals.append(max(Q(0),v))
    peaks={group:max(v for v,c in zip(vals,cases) if c["group"]==group)
           for group in ("TRAIN","HOLDOUT","STRESS")}
    return dict(power=p,multiplier=m,B=str(B),alpha=str(a),beta=str(b),
                peaks={k:str(v) for k,v in peaks.items()},scores=list(map(str,vals)),
                storage_oscillation_cap=str(abs(a)+abs(b)))

def replay_row(r,cases):
    p=r["power"];B=Q(r["B"]);a=Q(r["alpha"]);b=Q(r["beta"])
    vals=[]
    for c in cases:
        Z=Q(c["Z"]);Zd=Q(c["P"])-Q(c["D"]);E,D=Q(c["E"]),Q(c["D"])
        Ed=-2*Z;Dd=Q(c["N"])-2*Q(c["W"])
        f=2*Z**2/(E*D)
        ft=(4*Z*Zd-f*(Ed*D+E*Dd))/(E*D)
        av,bv=[[Q(v) for v in x] for x in c["omega"]]
        at,bt=[[Q(v) for v in x] for x in c["omega_dot"]]
        aa,bb,ab=dot(av,av),dot(bv,bv),dot(av,bv)
        a1,b1,ab1=2*dot(av,at),2*dot(bv,bt),dot(at,bv)+dot(av,bt)
        den=(1+aa)*(1+bb);th=(aa*bb-ab**2)/den
        tht=(a1*bb+aa*b1-2*ab*ab1-th*(a1*(1+bb)+(1+aa)*b1))/den
        dist=Q(c["distance"]);C=th**2/dist**2;Ct=2*th*tht/dist**2
        U=D/(2*Z);Ut=(Dd*Z-D*Zd)/(2*Z**2)
        V=B*U**p;Vt=B*p*U**(p-1)*Ut
        h=C/(C+V);ht=(Ct-h*(Ct+Vt))/(C+V)
        require(ft==Q(c["f_dot"]) and tht==Q(c["theta_dot"]) and
                0<=h<=1 and f==Q(c["f"]),"archived jet drift")
        vals.append(max(Q(0),((Zd/(1+Z))-a*ft-b*ht)/Z))
    require(list(map(str,vals))==r["scores"],"score replay")
    require(r["peaks"]=={k:str(max(v for v,c in zip(vals,cases) if c["group"]==k))
                           for k in ("TRAIN","HOLDOUT","STRESS")},"peak replay")
    require(Q(r["storage_oscillation_cap"])==abs(a)+abs(b),"storage range drift")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    arg=parser.parse_args();out=arg.out.resolve();out.mkdir(parents=True,exist_ok=False)
    bases={(i,l):g.scan(s,l) for i,s in enumerate(SPECS) for l in g.LEVELS}
    stats=[moments(s) for s in SPECS]
    source,source_rows,survivors=source_panel(bases,stats)
    parts={(i,l):tuple(local_parts(SPECS[i],x) for x in bases[i,l][1:3])
           for i,l in bases}
    cases=[]
    for c in source:
        i=c["profile"];l=Q(c["level"]);q=c["q"]
        for sign in (-1,1):
            cases.append(jet(i,l,q,sign,c["group"],bases[i,l],stats[i],parts[i,l]))
    # Entire fourth geometry is outside training, including a held-out
    # concentration beyond the ordinary shape holdout.
    i=3
    for l,q,sign in itertools.product(g.LEVELS,(2,16,128),(-1,1)):
        cases.append(jet(i,l,q,sign,"STRESS" if q==128 else "HOLDOUT",bases[i,l],stats[i],parts[i,l]))
    rows=[row(cases,choice,a,b) for choice in survivors for a,b in itertools.product(COEFF,repeat=2)]
    payload=dict(scope=SCOPE,source_revision=lg.git_head(ROOT),source_sha256=lg.sha(Path(__file__)),
                 grand03_sha256=lg.sha(Path(g.__file__)),grand03_cases=source,grand03_bounds=source_rows,
                 cases=cases,rows=rows)
    path=out/"candidates.json";dump(path,payload)
    data=json.loads(path.read_text());require(data==payload,"archive identity")
    cases=data["cases"];rows=data["rows"]
    for r in rows:replay_row(r,cases)
    # Same frozen training set and finite objective for four ablations.
    groups={
        "BASELINE":lambda a,b:a==0 and b==0,
        "SPECTRAL":lambda a,b:b==0,
        "GEOMETRIC":lambda a,b:a==0,
        "COMBINED":lambda a,b:True}
    result={};receipts={}
    base_cap=None
    for name,pred in groups.items():
        ids={i+1 for i,r in enumerate(rows) if pred(Q(r["alpha"]),Q(r["beta"]))}
        key=lambda j:(Q(rows[j-1]["peaks"]["TRAIN"]),Q(rows[j-1]["storage_oscillation_cap"]),j)
        best=min(ids,key=key);r=rows[best-1];cap=Q(r["peaks"]["TRAIN"])
        if name=="BASELINE":base_cap=cap
        better={j for j in ids if Q(rows[j-1]["peaks"]["TRAIN"])<cap}
        receipts[name+"_best"]=core.native(out,name+"_best",rows,{best},"SAT")
        receipts[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
        bad={j+1 for j,c in enumerate(cases) if c["group"]!="TRAIN" and Q(r["scores"][j])>cap}
        receipts[name+"_out_of_train_violation"]=core.native(out,name+"_out_of_train_violation",cases,bad,"SAT" if bad else "UNSAT")
        result[name]=dict(selected=best,power=r["power"],multiplier=r["multiplier"],
            alpha=r["alpha"],beta=r["beta"],training_kappa=r["peaks"]["TRAIN"],
            holdout_kappa=r["peaks"]["HOLDOUT"],stress_kappa=r["peaks"]["STRESS"],
            holdout_violations=sum(cases[j-1]["group"]=="HOLDOUT" for j in bad),
            stress_violations=sum(cases[j-1]["group"]=="STRESS" for j in bad),
            storage_oscillation_cap=r["storage_oscillation_cap"])
    # Report all-catalog survival separately from training selection.
    all_good={i+1 for i,r in enumerate(rows) if max(map(Q,r["peaks"].values()))<=base_cap}
    true_joint={i for i in all_good if Q(rows[i-1]["alpha"])!=0 and Q(rows[i-1]["beta"])!=0}
    receipts["joint_survivor"]=core.native(out,"joint_survivor",rows,true_joint,"SAT" if true_joint else "UNSAT")
    receipts["negative_control"]=core.native(out,"negative_control",rows,set(),"UNSAT")
    # Negative replay control: falsifying a rational score must fail.
    bad=copy.deepcopy(rows[0]);bad["scores"][0]=str(Q(bad["scores"][0])+1)
    try:replay_row(bad,cases)
    except ValueError:pass
    else:raise ValueError("altered score accepted")
    summary=dict(scope=SCOPE,grand03_survivors=len(survivors),cases=len(cases),candidates=len(rows),
        train_cases=sum(c["group"]=="TRAIN" for c in cases),holdout_cases=sum(c["group"]=="HOLDOUT" for c in cases),
        stress_cases=sum(c["group"]=="STRESS" for c in cases),ablation=result,
        baseline_training_cap=str(base_cap),all_finite_survivors=len(all_good),true_joint_survivors=len(true_joint),
        decisions=receipts,arithmetic_replay=True,
        spectral_storage="2Z^2/(E D), not periodic high-band fraction",
        geometric_storage="regularized fixed-pair angle squared over GRAND03 scale-normalized denominator",
        conditional_goal="Bound integral of corrected signed logarithmic enstrophy growth by energy clock for each R3 datum",
        open_obligation="Control full smooth trajectory, not initial jets; no continuum K upper bound inferred",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_GRAND04_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
