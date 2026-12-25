"""Branch-preserving extraction of two different opposing-response ratios.
Input native trace JSONL prefix from ONE dense branch and its own continuation trace.
No numerical derivative substitution; derivative fields emitted only with material endpoint jets.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
W=1.
def h(u):
    r=np.linalg.norm(u);return r*r/(r+W)*u
def Dh(u):
    r=np.linalg.norm(u)
    if r==0:return np.zeros((3,3))
    m=r*r/(r+W);mp=r*(r+2*W)/(r+W)**2
    return m*np.eye(3)+(mp/r)*np.outer(u,u)
def D2h(u,a,v):
    r=np.linalg.norm(u)
    if r==0:raise ValueError("hessian at zero speed not evaluated")
    mp=r*(r+2*W)/(r+W)**2;mpp=2*W*W/(r+W)**3
    beta=mp/r;bp=(mpp*r-mp)/(r*r)
    return mp*(u@a)/r*v+bp*(u@a)/r*u*(u@v)+beta*(a*(u@v)+u*(a@v))
def critical_jets(q):
    keys=["pairU","pairV","pairGP_U","pairGP_V","pairLap_U","pairLap_V","pressure_jerk_U","pressure_jerk_V","visc_jerk_U","visc_jerk_V","x"]
    if not all(k in q for k in keys):return {}
    U,V=[np.asarray(q[k],float) for k in ["pairU","pairV"]]
    if min(np.linalg.norm(U),np.linalg.norm(V))==0:return {"critical_derivative_scope":"zero endpoint speed; not evaluated"}
    ap=[-np.asarray(q[k]) for k in ["pairGP_U","pairGP_V"]]
    av=[.001*np.asarray(q[k]) for k in ["pairLap_U","pairLap_V"]]
    jp=[np.asarray(q[k]) for k in ["pressure_jerk_U","pressure_jerk_V"]]
    jv=[np.asarray(q[k]) for k in ["visc_jerk_U","visc_jerk_V"]]
    a=[ap[i]+av[i] for i in range(2)];du=U-V;da=a[0]-a[1]
    y=np.asarray(q["x"][0])-np.asarray(q["x"][1]);rho=np.linalg.norm(y);n=y/rho;b=-n@du/rho;nd=(du-n*(n@du))/rho
    K=.25*np.eye(3)+3*np.outer(n,n);Kp=3*(np.outer(nd,n)+np.outer(n,nd));delta_h=h(U)-h(V);dhp=Dh(U)@a[0]-Dh(V)@a[1]
    out={}
    for name,p,j in [("pressure",ap,jp),("visc",av,jv)]:
        dp=p[0]-p[1];dj=j[0]-j[1];f=Dh(U)@p[0]-Dh(V)@p[1]
        fp=D2h(U,a[0],p[0])+Dh(U)@j[0]-D2h(V,a[1],p[1])-Dh(V)@j[1]
        raw=f@K@du+delta_h@K@dp
        d_raw=fp@K@du+f@Kp@du+f@K@da+dhp@K@dp+delta_h@Kp@dp+delta_h@K@dj
        val=raw/rho**3;der=3*b*val+d_raw/rho**3
        out[name+"_source_check"]=float(val-q["crit_"+name]);out[name+"_source_prime"]=float(der)
    out["critical_derivative_scope"]="actual material endpoint jerk, full h radial map r²/(r+1), no speed bound imposed"
    return out
def metrics(q):
    B=q["b"]**2;Lp=q["longPressure"]/q["rho"];Lv=q["longViscosity"]/q["rho"];L=Lp+Lv
    P=q["crit_pressure"];V=q["crit_visc"];Nc=-(P+V);R=q["radial"]
    r=dict(t=q["t"],grid=q["n"],dt=q["dt"],b=q["b"],Db=q["Db"],S=q["Scrit"],H=q["H"],Hprime=q["Hprime"],rawPressure=q["rawPressure"],rawRate=q["rawRate"],
       Lp=Lp,Lv=Lv,L=L,b2=B,L_ratio=L/B if B>0 else None,L_positive_ratio=max(0,L)/B if B>0 else None,L_negative_ratio=max(0,-L)/B if B>0 else None,
       critical_P=P,critical_V=V,Nc=Nc,radial=R,angular=q["crit_ang"],Sprime=q["crit_rate"],
       critical_ratio=Nc/R if R>0 else None,critical_positive_ratio=max(0,Nc)/R if R>0 else None,critical_negative_ratio=max(0,-Nc)/R if R>0 else None,
       Lp_opposing=max(Lp,0),Lp_feeding=max(-Lp,0),Lv_opposing=max(Lv,0),Lv_feeding=max(-Lv,0),
       P_opposing=max(-P,0),P_feeding=max(P,0),V_opposing=max(-V,0),V_feeding=max(V,0))
    if "bsecond_pressure" in q and "bsecond_visc" in q:
        lp=-q["bsecond_pressure"];lv=-q["bsecond_visc"];Lprime=lp+lv
        r.update(Lp_prime=lp,Lv_prime=lv,L_prime=Lprime,L_ratio_prime=Lprime/B-2*L*q["Db"]/(q["b"]**3) if B>0 else None,bsecond=q["bsecond"],bsecond_angular=q["bsecond_angular"])
        r.update(critical_jets(q))
        if "pressure_source_prime" in r and R>0:
            ncprime=-(r["pressure_source_prime"]+r["visc_source_prime"])
            Rp=3*q["Db"]*q["Scrit"]+3*q["b"]*q["crit_rate"]
            r.update(Nc_prime=ncprime,radial_prime=Rp,critical_ratio_prime=ncprime/R-Nc*Rp/R**2)
    return r
def interpolate(a,b,t):
    f=(t-a["t"])/(b["t"]-a["t"]);r={}
    for k in a:
        if isinstance(a[k],(int,float)) and isinstance(b.get(k),(int,float)):r[k]=(1-f)*a[k]+f*b[k]
        else:r[k]=a[k]
    r["t"]=t;return r
def extract(prefix,continuation):
    p=prefix[-1];q=continuation[0]
    assert abs(p["t"]-q["t"])<1e-12
    assert p["hash"]==q["hash"] and p["pairSha"]==q["pairSha"],"own parent hash mismatch; no mixing allowed"
    rows=[metrics(r) for r in prefix[:-1]+continuation]
    roots=[]
    for a,b in zip(rows,rows[1:]):
        if a["rawPressure"]>0>b["rawPressure"]:
            t=a["t"]+(b["t"]-a["t"])*a["rawPressure"]/(a["rawPressure"]-b["rawPressure"])
            roots.append((t,interpolate(a,b,t),[a["t"],b["t"]]))
    assert roots,"no observed raw-pressure crossing"
    t0,x,bracket=roots[0];prev=x
    vals={"L":lambda r:r["L"],"Lpositive":lambda r:max(0,r["L"]),"Lnegative":lambda r:max(0,-r["L"]),"b2":lambda r:r["b2"],
      "Lp_opposing":lambda r:r["Lp_opposing"],"Lp_feeding":lambda r:r["Lp_feeding"],"Lv_opposing":lambda r:r["Lv_opposing"],"Lv_feeding":lambda r:r["Lv_feeding"],
      "Nc":lambda r:r["Nc"],"NcPositive":lambda r:max(0,r["Nc"]),"NcNegative":lambda r:max(0,-r["Nc"]),"radialPositive":lambda r:max(0,r["radial"]),"radialNegative":lambda r:max(0,-r["radial"]),
      "P_opposing":lambda r:r["P_opposing"],"P_feeding":lambda r:r["P_feeding"],"V_opposing":lambda r:r["V_opposing"],"V_feeding":lambda r:r["V_feeding"],"angular":lambda r:r["angular"],"Sprime":lambda r:r["Sprime"]}
    acc={k:0. for k in vals}
    for r in rows:
        if r["t"]<=t0:continue
        dt=r["t"]-prev["t"]
        for k,f in vals.items():acc[k]+=.5*dt*(f(prev)+f(r))
        prev=r;r["sampled_cumulative"]=dict(acc)
        r["sampled_ratio_L"]=acc["L"]/acc["b2"] if acc["b2"]>0 else None
        r["sampled_ratio_critical"]=acc["Nc"]/acc["radialPositive"] if acc["radialPositive"]>0 else None
        r["sampled_stock_residual"]=r["S"]-x["S"]-acc["Sprime"]
    return dict(crossing_estimate=t0,crossing_bracket=bracket,rows=rows,scope="native own-parent continuation; crossing linear interpolation and signed trapezoid numerical only; exact derivative fields only material PDE jets")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--prefix",required=True);p.add_argument("--continuation",required=True);p.add_argument("--output",required=True);a=p.parse_args()
    rd=lambda p:[json.loads(s) for s in Path(p).read_text().splitlines() if s.strip()]
    Path(a.output).write_text(json.dumps(extract(rd(a.prefix),rd(a.continuation)),indent=2))
