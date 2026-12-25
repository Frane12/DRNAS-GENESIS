"""Actual fixed-n common X scalar amplitude Hessian on immutable native endpoint gradients.
W0=1 particular diagnostic, not full master R_rem or variable-n stock.
"""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numpy.polynomial.legendre import leggauss
import nemesis_material_event_order3 as R
C=13/4;W0=1.
def directional(s,w,n):
    r=np.linalg.norm(s);t=float(n@s);tp=float(n@w);w2=float(w@w)
    if r<1e-14:return 0.,0.,2*w2+4*tp*tp
    rp=float(s@w/r);rpp=(w2-rp*rp)/r
    m=r*r/(r+1);mp=r*(r+2)/(r+1)**2;mpp=2/(r+1)**3
    beta=(r+2)/(r+1)**2;bp=-(r+3)/(r+1)**3;bpp=2*(r+4)/(r+1)**4
    g=m+beta*t*t
    gp=mp*rp+bp*rp*t*t+2*beta*t*tp
    gpp=mpp*rp*rp+mp*rpp+(bpp*rp*rp+bp*rpp)*t*t+4*bp*rp*t*tp+2*beta*tp*tp
    return g,gp,gpp
def evaluate(U,V,GU,GV,n,nu,order):
    x,w=leggauss(order);x=(x+1)/2;w=w/2
    W=0.;Wi=np.zeros(3);Wii=np.zeros(3);rmin=math.inf
    for theta,z in zip(x,w):
        s=(1-theta)*V+theta*U;rmin=min(rmin,np.linalg.norm(s))
        for i in range(3):
            a=(1-theta)*GV[:,i]+theta*GU[:,i]
            v,v1,v2=directional(s,a,n)
            if i==0:W+=C*z*v
            Wi[i]+=C*z*v1;Wii[i]+=C*z*v2
    q=float(n@(U-V));qi=n@(GU-GV);E=max(W-W0,0.)
    if abs(W-W0)<1e-12:return dict(order=order,W=W,q=q,scope="threshold boundary; classical Hessian not evaluated")
    active=bool(W>W0);terms=[]
    for i in range(3):
        convex=q*q*Wii[i] if active else 0.;positive=2*E*qi[i]**2 if active else 0.;mixed=4*q*qi[i]*Wi[i] if active else 0.
        terms.append(dict(direction=i,q_i=float(qi[i]),W_i=float(Wi[i]),W_ii=float(Wii[i]),q2_D2W=float(convex),twoE_dq2=float(positive),cross=float(mixed),Hess_total=float(convex+positive+mixed),visc_convex=float(-nu*convex),visc_dq=float(-nu*positive),visc_cross=float(-nu*mixed),visc_total=float(-nu*(convex+positive+mixed))))
    return dict(order=order,W=W,W0=W0,E=E,q=q,r_min_quadrature=rmin,active=active,stock=q*q*E,directions=terms,totals={k:sum(r[k] for r in terms) for k in ["q2_D2W","twoE_dq2","cross","Hess_total","visc_convex","visc_dq","visc_cross","visc_total"]})
def fd_check(U,V,GU,GV,n,nu,exact):
    def stock(U,V):
        x,w=leggauss(128);x=(x+1)/2;w=w/2
        W=sum(C*z*directional((1-t)*V+t*U,np.zeros(3),n)[0] for t,z in zip(x,w))
        return float((n@(U-V))**2*max(W-W0,0.))
    center=stock(U,V);out=[]
    for eps in [1e-3,3e-4,1e-4]:
        vals=[]
        for i in range(3):
            p=stock(U+eps*GU[:,i],V+eps*GV[:,i]);m=stock(U-eps*GU[:,i],V-eps*GV[:,i])
            est=(p-2*center+m)/eps**2;vals.append(dict(i=i,estimate=est,error=est-exact["directions"][i]["Hess_total"]))
        out.append(dict(eps=eps,dirs=vals))
    return out
def main(a):
    z=np.load(a.input);raw=z["u"];x=z["x"];t=float(z["t"]);nu=float(z["nu"]);n_grid=int(z["n"]);cut=int(z["cut"]) if "cut" in z else (n_grid-1)//3
    assert hashlib.sha256(raw.tobytes()).hexdigest()==a.field and hashlib.sha256(x.tobytes()).hexdigest()==a.pair
    assert abs(t-a.t)<1e-12
    u=raw[:,:,:,:n_grid//2+1];f=np.rint(np.fft.fftfreq(n_grid)*n_grid).astype(int);g=SimpleNamespace(n=n_grid,f=f,workers=2)
    maxk2=0
    for i,kx in enumerate(f):
        k2=kx*kx+f[:,None]**2+np.arange(n_grid//2+1)[None,:]**2;active=np.any(u[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2);assert K<=cut
    y=x[0]-x[1];rho=np.linalg.norm(y);nn=y/rho
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        F=R.make_initial(g,u,td,K)
        U,V=[R.veval(F,X) for X in x]
        GU,GV=[np.column_stack([R.veval(F,X,(np.eye(3)[i],)) for i in range(3)]) for X in x]
        checks=[evaluate(U,V,GU,GV,nn,nu,order) for order in [32,64,128]]
        out=dict(t=t,n_grid=n_grid,nu=nu,K=K,field_sha=a.field,pair_sha=a.pair,x=x.tolist(),rho=float(rho),n=nn.tolist(),U=U.tolist(),V=V.tolist(),GU=GU.tolist(),GV=GV.tolist(),divU=float(np.trace(GU)),divV=float(np.trace(GV)),quadrature=checks,scope="fixed-n common endpoint Hessian chain-rule along actual gradients, W0=1 illustrative; quadrature numerical, not master R_rem")
        if "directions" in checks[-1]:out["finite_difference_validation_only"]=fd_check(U,V,GU,GV,nn,nu,checks[-1])
        Path(a.output).write_text(json.dumps(out,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else v));print("CONVEX_VISC_RESULT",json.dumps(out,default=lambda v:v.item() if isinstance(v,np.generic) else v),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--pair",required=True);p.add_argument("--t",type=float,required=True);p.add_argument("--output",default="convex_visc.json");a=p.parse_args();main(a)
