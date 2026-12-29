#!/usr/bin/env python3
"""Read-back only; full combined threshold and original T_e masks.
Use local immutable public ZIP, original nemesis_common_pressure_first_record.json,
lane Primary/half/spatial. No evolution. --controls selects the three control times.
Core measure function was executed on all 21 fields; this CLI wraps it reproducibly.
"""
import argparse, csv, hashlib, io, json, math, zipfile
import numpy as np
from scipy import fft
from scipy.integrate import simpson
from diagnostic import Mesh, dot, norm
PINS={"Primary":"0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06",
      "half":"880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d",
      "spatial":"74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05"}
nu=1e-8; U0=100.010016; Z0=1348.250064; b=206.47816435042228
Fstar=Ftilde=b/4; K0=8.; s=.4
def measure(mesh,a,M,r):
    u=mesh.inv(a); A=[mesh.inv(1j*k*a) for k in mesh.k]
    G=sum(Aj*uj for Aj,uj in zip(A,u)); g=norm(G);g2=float(np.mean(g*g)); a2=sum(dot(aj,aj) for aj in A)
    U=float(np.mean(dot(u,u)));Z=float(a2.mean())
    assert abs(Z-r['Z'])<1e-7 and abs(U-r['U'])<1e-8
    gh=mesh.fr(G); q=mesh.inv(mesh.q(gh)); Lu=mesh.inv(mesh.l*a); Ap=float(np.mean(dot(Lu,Lu)))
    P=-float(np.mean(dot(Lu,G-q)));D=nu*Ap;Zprime=2*(P-D)
    Zprime_unproj=2*(-float(np.mean(dot(Lu,G)))-D)
    assert abs(Zprime-r['zprime'])<5e-6 and abs(Zprime-Zprime_unproj)<1e-8
    del Lu
    Mprime=max(Zprime,0.) if abs(Z-M)<=1e-12*max(1.,M) else 0
    X=M/Z0; z=1+Z/Z0; K=K0*X**s; wt=1/(1+math.log(X));wp=-wt*wt*Mprime/M
    Fn=Fstar*(K/K0)*z; Fo=Ftilde*z**1.25*(U0/U)**.25; F=Fn+Fo
    Fnp=Fn*(s*Mprime/M+Zprime/(Z0+Z));Fop=Fo*(1.25*Zprime/(Z0+Z)+.5*nu*Z/U);Fp=Fnp+Fop
    e=np.divide(G,g,out=np.zeros_like(G),where=g>0); ex=np.maximum(g-F,0.)
    log=np.log1p(ex/(F+b));E=float(np.mean((g+b)*log-ex));v=Fp*float(ex.mean())/(F+b)
    f=np.divide(log,g,out=np.zeros_like(log),where=g>0);radial=(g>F)/(b+g)
    log0=np.log1p(g/b); f0=np.divide(log0,g,out=np.full_like(g,1/b),where=g>0);r0=1/(b+g)
    b2=np.zeros_like(g); Bu=np.zeros_like(G);Btu=np.zeros_like(G);V_B=np.zeros_like(g)
    Dr=Da=0.;small=a2<=Z0;slow=norm(u)<=math.sqrt(U0)*z**.375
    for j,k in enumerate(mesh.k):
        DG=mesh.inv(1j*k*gh);gr=dot(e,DG);ang=np.maximum(0,dot(DG,DG)-gr*gr)
        Dr+=nu*float(np.mean(radial*gr*gr));Da+=nu*float(np.mean(f*ang))
        b2+=r0*r0*gr*gr+f0*f0*ang
        BF=f*DG+((radial-f)*gr)*e;Bu+=BF*u[j];Btu[j]=dot(BF,u)
        V=2*nu*sum(x*x[j] for x in A);V_B+=dot(V,BF)
    del A,DG,BF,V,gh,e,log0,f0,r0
    full=-dot(q,Bu)+dot(G-q,Btu);del q
    def donor(F0):
        L=G*np.minimum(1,F0/np.maximum(g,F0)); Q=mesh.inv(mesh.q(mesh.fr(L)))
        return -dot(Q,Bu)+dot(L-Q,Btu)
    pt1=donor(b*z**.2);pt2=donor(b*z**.5);bounded=b2<=Z0/U0
    low=pt1+V_B*small;mid=bounded*(V_B*(~small)+np.where(slow,full-pt1,pt2-pt1))
    high=np.where(bounded,np.where(slow,0.,full-pt2),full-pt1+V_B*(~small))
    flux=float(np.mean(full+V_B));lowv=float(low.mean());midv=float(mid.mean());highv=float(high.mean());rF=highv-.75*Da
    return dict(t=r['t'],sha=r['sha'],U=U,Z=Z,Zhalf=Z/2,M=M,Mhalf=M/2,P=P,D=D,A=Ap,
        Zprime=Zprime,Zhalfprime=Zprime/2,Zprime_archive=r['zprime'],Zprime_projection_defect=Zprime-Zprime_unproj,
        Mprime=Mprime,w=wt,wprime=wp,K=K,Fnew=Fn,Fold=Fo,F=F,Fnewprime=Fnp,Foldprime=Fop,Fprime=Fp,
        active=float((g>F).mean()),E=E,v_F=v,r_F=rF,w_r=wt*rF,minus_w_v=-wt*v,w_r_minus_v=wt*(rF-v),
        Dr=Dr,Da=Da,gmax=float(g.max()),g2=g2,flux=flux,low=lowv,mid=midv,high=highv,
        flux_split_defect=flux-lowv-midv-highv,raw_entropy=flux-Dr-Da-v)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("zip");ap.add_argument("ledger")
    ap.add_argument("lane",choices=PINS);ap.add_argument("--controls",action="store_true");args=ap.parse_args()
    raw=open(args.zip,"rb").read();assert hashlib.sha256(raw).hexdigest()==PINS[args.lane]
    zf=zipfile.ZipFile(io.BytesIO(raw));refs=json.load(open(args.ledger))["lanes"][args.lane]
    a0=np.load(io.BytesIO(zf.read("terminal.npz")));cut=int(a0["cut"]);kf=a0["k"]
    ds=(3,4,2);target=4*cut+2;shape=tuple(2*fft.next_fast_len((target+2*d-1)//(2*d)) for d in ds)
    assert all(d*n>4*cut for d,n in zip(ds,shape))
    mesh=Mesh(shape,(3,4,2),3);idx=tuple((kf[:,j]//d)%shape[j] for j,d in enumerate(ds))
    assert np.all(kf%np.array(ds)==0)
    rows=[]
    for r in refs:
        if args.controls and not (abs(r["t"]-.03)<1e-12 or abs(r["t"]-.04)<1e-12 or r is refs[-1]): continue
        aa=np.load(io.BytesIO(zf.read(r["file"])));uu=aa["u"]
        assert hashlib.sha256(np.ascontiguousarray(uu).view(np.uint8)).hexdigest()==r["sha"]==str(aa["sha"])
        assert np.array_equal(aa["k"],kf) and abs(float(aa["t"])-r["t"])<1e-12 and float(aa["nu"])==nu
        a=np.zeros((3,*mesh.l.shape),complex);a[(slice(None),*idx)]=uu
        row=measure(mesh,a,r["M"],r);rows.append(row)
        if r["t"]==0:assert abs(math.sqrt(row["g2"])-b)<1e-10
    hist=list(csv.DictReader(io.StringIO(zf.read("history_native.csv").decode())))
    def fullF(r):
        Z=float(r["Z"]);M=float(r["record"]);U=float(r["U"]);x=M/Z0;z=1+Z/Z0
        return Fstar*x**s*z+Ftilde*z**1.25*(U0/U)**.25
    fs=np.array([fullF(r) for r in hist]);summary={"native_n":len(fs),"native_F_min_increment":float(np.min(np.diff(fs))),
        "native_F_decreases":int(np.sum(np.diff(fs)<0))}
    if not args.controls:
        t=np.array([r["t"] for r in rows]);sfall=np.array([r["Fprime"]<0 for r in rows])
        summary["fall_nodes"]=int(sfall.sum());summary["opposite_sign_brackets"]=[(float(t[i]),float(t[i+1])) for i in range(len(t)-1) if sfall[i]!=sfall[i+1]]
        for name,method in [("simpson",simpson),("trapezoid",np.trapezoid)]:
            # Data-node classification only, not a sector integral certificate when sign changes.
            integ=lambda x:float(method(x,x=t))
            q={sector:[integ([r[k]*float(mask[i]) for i,r in enumerate(rows)]) for k in ("w_r","minus_w_v","w_r_minus_v")]
                for sector,mask in [("fall",sfall),("rise",~sfall),("all",np.ones(len(t),bool))]}
            q["weighted_entropy_closure"]=integ([r["w"]*r["raw_entropy"]+r["wprime"]*r["E"] for r in rows])-(rows[-1]["w"]*rows[-1]["E"]-rows[0]["w"]*rows[0]["E"])
            summary[name]=q
    print(json.dumps({"scope":"numerical periodic readback; no interval sign/H2 certification","rows":rows,"summary":summary},indent=2,allow_nan=False))
if __name__=="__main__":main()
