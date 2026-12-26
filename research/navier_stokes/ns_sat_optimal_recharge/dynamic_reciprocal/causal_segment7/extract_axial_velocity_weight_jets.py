"""Exact axial velocity weight material jets from existing endpoint PDE jets.
One stored trace per numerical history. No finite differences or forced axial projection.
The scalar axial formula is evaluated only on actual numerically axial, positive-speed rows.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from extract_dense_axial_opposing_ratios import metrics
K=13/4
def compute(q):
    keys=["pairU","pairV","pairGP_U","pairGP_V","pairLap_U","pairLap_V","pressure_jerk_U","pressure_jerk_V","visc_jerk_U","visc_jerk_V","x","bsecond_pressure","bsecond_visc"]
    if not all(k in q for k in keys):return dict(t=q["t"],scope="missing material endpoint jets; W derivatives not evaluated")
    U=np.asarray(q["pairU"]);V=np.asarray(q["pairV"]);y=np.asarray(q["x"][0])-np.asarray(q["x"][1]);rho=np.linalg.norm(y);n=y/rho
    axial=max(np.linalg.norm(U[1:]),np.linalg.norm(V[1:]),np.linalg.norm(n[1:]))
    if axial>1e-10 or min(U[0],V[0])<=0:return dict(t=q["t"],scope="scalar axial positive-speed condition not met; no projected surrogate",axis_residual=float(axial))
    U,V=float(U[0]),float(V[0]);c=(U+V)/2;du=U-V;h=lambda s:s**3/(s+1);h1=lambda s:2*s-1+1/(s+1)**2;h2=lambda s:2-2/(s+1)**3;h3=lambda s:6/(s+1)**4
    apU=-q["pairGP_U"][0];apV=-q["pairGP_V"][0];avU=.001*q["pairLap_U"][0];avV=.001*q["pairLap_V"][0]
    jpU=q["pressure_jerk_U"][0];jpV=q["pressure_jerk_V"][0];jvU=q["visc_jerk_U"][0];jvV=q["visc_jerk_V"][0]
    parts=dict(cp=(apU+apV)/2,rp=apU-apV,cv=(avU+avV)/2,rv=avU-avV)
    jerks=dict(cp=(jpU+jpV)/2,rp=jpU-jpV,cv=(jvU+jvV)/2,rv=jvU-jvV)
    results=[]
    for N in [32,64,128]:
        x,w=leggauss(N);x=x/2;w=w/2;s=c+x*du
        ar={k:v*x if k.startswith("r") else np.full(N,v) for k,v in parts.items()}
        jr={k:v*x if k.startswith("r") else np.full(N,v) for k,v in jerks.items()}
        wp={k:float(K*(w@(h2(s)*v))) for k,v in ar.items()}
        pp={};names=list(ar)
        for i,k in enumerate(names):
            for j,l in enumerate(names[i:],i):pp[k+"_"+l]=float(K*(w@(h3(s)*ar[k]*ar[l]))*(1 if i==j else 2))
        jj={k:float(K*(w@(h2(s)*v))) for k,v in jr.items()}
        W=float(K*(w@h1(s)));Wp=sum(wp.values());Wpp=sum(pp.values())+sum(jj.values())
        results.append(dict(N=N,W=W,Wprime=Wp,Wsecond=Wpp,velocity_acceleration=wp,squared_acceleration=pp,jerk=jj))
    g=results[-1];W=g["W"];Wp=g["Wprime"];Wpp=g["Wsecond"];b=q["b"];Db=q["Db"];m=metrics(q)
    out=dict(t=q["t"],axis_residual=float(axial),U=U,V=V,c=c,q=du,parts=parts,jerks=jerks,quadrature=results,scope="actual axial endpoint material jets and analytic chord derivative, GL refinement; no temporal differences")
    if abs(du)>1e-12:
        au=apU+avU;av=apV+avV;ju=jpU+jvU;jv=jpV+jvV;delt=h(U)-h(V);deltp=h1(U)*au-h1(V)*av;deltpp=h2(U)*au*au+h1(U)*ju-h2(V)*av*av-h1(V)*jv;qp=au-av;qpp=ju-jv
        out["independent_direct"]=dict(W=K*delt/du,Wprime=K*(deltp/du-delt*qp/du**2),Wsecond=K*(deltpp/du-2*deltp*qp/du**2-delt*qpp/du**2+2*delt*qp*qp/du**3))
        out["stored_B_ratio_error"]=W-q["B"]/du**2
    if b!=0 and W>0 and m.get("L_ratio_prime") is not None:
        terms=dict(longitudinal_pressure=(2/3)*m["Lp_prime"]/b**2,longitudinal_visc=(2/3)*m["Lv_prime"]/b**2,longitudinal_denominator=-(4/3)*m["L"]*Db/b**3,weight_log_square=Wp*Wp/(3*b*W*W),weight_bdenom=Wp*Db/(3*b*b*W))
        terms.update({"weight_accel_"+k:-v/(3*b*W) for k,v in g["squared_acceleration"].items()})
        terms.update({"weight_jerk_"+k:-v/(3*b*W) for k,v in g["jerk"].items()})
        rc=(2/3)*m["L_ratio"]-Wp/(3*b*W);rcp=sum(terms.values())
        out.update(rC=rc,rCprime=rcp,rCprime_terms=terms,rC_check=rc-m["critical_ratio"] if m.get("critical_ratio") is not None else None,rCprime_check=rcp-m["critical_ratio_prime"] if m.get("critical_ratio_prime") is not None else None)
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--trace",required=True);p.add_argument("--output",required=True);a=p.parse_args()
    rows=[json.loads(s) for s in Path(a.trace).read_text().splitlines() if s.strip()]
    Path(a.output).write_text(json.dumps([compute(q) for q in rows],indent=2))
