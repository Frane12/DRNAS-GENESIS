#!/usr/bin/env python3
"""Independent reference for 7 spatial contractions and 5 signed viscous constituents.
No project diagnostic import or scalar time tangents. Input complex Fourier series
coefficients (unit-periodic average), k integer, domain [0,2pi)^3. No PDE step.
Uses G omega instead of S omega, analytic derivative q_j=dG_j omega+G δω_j,
and -4 ∇log(r)·∇d instead of 4d Lap(log(r)). Floating quadrature only:
an empirical enclosure is NOT a certified interval.
"""
import numpy as np
from itertools import product
import argparse, json, math

SP = ("centered_stretching_variance","physical_directional","mixed_div_FJ",
      "mixed_gradient_q","weighted_strain","Fisher_strain","Fisher_viscous_total")
VS = ("weighted_vorticity_Hessian","Fisher_Hessian","density_gradient_cross",
      "density_log_gradient","density_square")

def arr_modes(modes,N):
    """modes: list {k:[...], re:[...], im:[...]} actual complex coefficients at BOTH signs.
    Reject alias or duplicate mode, nonreal/non-solenoidal input, do not project or repair.
    """
    uhat=np.zeros((3,N,N,N),complex)
    seen=set()
    for el in modes:
        k=tuple(int(x) for x in el["k"]); a=np.asarray(el["re"],float)+1j*np.asarray(el.get("im",[0,0,0]),float)
        assert k not in seen and len(k)==3 and a.shape==(3,) and max(map(abs,k))<N//2
        seen.add(k); assert abs(np.dot(k,a))<=1e-12*max(1.,np.linalg.norm(k)*np.linalg.norm(a))
        uhat[:,k[0]%N,k[1]%N,k[2]%N]=a
    for k in seen:
        nk=tuple(-i for i in k)
        assert np.max(np.abs(uhat[:,k[0]%N,k[1]%N,k[2]%N]-np.conj(uhat[:,nk[0]%N,nk[1]%N,nk[2]%N]))) <=1e-12
    return uhat

def raw(uhat,nu,eps=1/16):
    n=uhat.shape[-1]; assert uhat.shape==(3,n,n,n) and nu>=0 and eps>0
    k=np.fft.fftfreq(n)*n; ks=np.meshgrid(k,k,k,indexing="ij",sparse=True)
    ka=np.stack(np.broadcast_arrays(*ks),axis=0)
    def inverse(x):
        y=np.fft.ifftn(x,axes=(-3,-2,-1),norm="forward")
        if np.max(abs(y.imag))>1e-9*max(1.,np.max(abs(y.real))):raise ValueError("non-real field")
        return y.real
    w_hat=1j*np.cross(ka,uhat,axisa=0,axisb=0,axisc=0)
    u=inverse(uhat); w=inverse(w_hat)
    def der(hat,j): return inverse(1j*ks[j]*hat)
    def der2(hat,j,l): return inverse(-ks[j]*ks[l]*hat)
    def dot(a,b):return np.sum(a*b,axis=0)
    U=float(np.mean(dot(u,u)));Z=float(np.mean(dot(w,w)));assert U>0 and Z>0
    G=np.stack([der(uhat,j) for j in range(3)],axis=1)
    dw=np.stack([der(w_hat,j) for j in range(3)],axis=1)
    A=float(np.mean(np.sum(dw*dw,axis=(0,1))))
    q=np.einsum("ij...,j...->i...",G,w)
    j=dot(w,q)/Z;p=float(np.mean(j));kmean=p-nu*A/Z;c=Z/U
    rho=dot(w,w)/Z;r=rho+eps;b=np.log1p(rho/eps)
    B=float(np.mean(rho*b));C0=float(np.mean(rho-eps*b));Be=B-C0
    assert Be>0
    vs=q-p*w;h=j-kmean*rho
    drho=2*np.einsum("i...,ij...->j...",w,dw)/Z;gv=drho/r
    d=np.sum(dw*dw,axis=(0,1))/Z
    divF=np.zeros_like(w);Hessw=np.zeros_like(rho);Hessv=np.zeros_like(rho);grad_d=np.zeros_like(dw[0]);mixed=np.zeros_like(rho)
    for l in range(3):
        dq_l=np.einsum("ij...,j...->i...",G,dw[:,l])
        for a in range(3):
            d2u=der2(uhat,a,l);d2w=der2(w_hat,a,l)
            dq_l+=d2u*w[a]
            divF+=d2u*dw[a,l]
            Hessw+=dot(d2w,d2w)/Z
            d2rho=2*(dot(dw[:,a],dw[:,l])+dot(w,d2w))/Z
            hesslog=d2rho/r-drho[a]*drho[l]/r**2
            Hessv+=hesslog*hesslog
            grad_d[l]+=2*dot(dw[:,a],d2w)/Z
        mixed+=dot(dw[:,l],dq_l)
    # Index form intentionally distinct from the original FFT-q/d-Lap-v path.
    strain=np.einsum("ij...,ik...,kj...->...",dw,dw,G)
    fstrain=np.einsum("i...,ij...,j...->...",gv,G,gv) # antisymmetric contraction zero
    Vfields=[-2*(b+B)*Hessw,-r*Hessv,-4*dot(gv,grad_d),2*d*dot(gv,gv),-2*d*d/r]
    vraw=np.asarray([float(np.mean(z)) for z in Vfields]);vabs=np.asarray([float(np.mean(abs(z))) for z in Vfields])
    vparts=nu**2*vraw;vtotal=math.fsum(vparts)
    fields_common=[2*h*h/r,-2*nu/Z*(b+B)*strain,-nu*r*fstrain]
    result={"U":U,"Z":Z,"A":A,"c":c,"Be":Be,"B":B,"C0":C0,"nu":nu,"epsilon":eps,"N":n,
            "V_raw_unscaled":dict(zip(VS,vraw)),"V_components":dict(zip(VS,vparts)),
            "V_abs_unscaled":dict(zip(VS,vabs)),"V_total":vtotal}
    for name,W,coeff in [("Qsp",b-C0,2*nu*(B+C0)/Z),("QKsp",b-B,4*nu*B/Z)]:
        fields=[W*dot(vs,vs)/Z,fields_common[0],-2*nu*W*dot(w,divF)/Z,coeff*mixed,fields_common[1],fields_common[2]]
        values=np.asarray([float(np.mean(z)) for z in fields]+[vtotal]);scales=np.asarray([float(np.mean(abs(z))) for z in fields]+[nu**2*float(sum(vabs))])
        total=math.fsum(values);condition=float(sum(abs(values))/abs(total)) if total else None
        result[name]={"raw_terms":dict(zip(SP,values)),"pointwise_abs_scales":dict(zip(SP,scales)),"raw_total":total,
                      "condition":condition,"normalized":total/(2*nu**2*c**2*Be) if nu>0 else None}
    return result

def panel(modes,nu,eps=1/16,grids=(32,48,64)):
    rr=[raw(arr_modes(modes,n),nu,eps) for n in grids]
    # Frozen numerical tolerance: gridded quadrature convergence is empirical, not theorem.
    # Absolute intervals use own pointwise absolute contraction scales, no division by near-zero total.
    def make(v,scale):
        ref=v[-1];rad=8*max(abs(v[2]-v[1]),abs(v[1]-v[0]))+128*np.finfo(float).eps*max(scale,abs(ref),1e-300)
        return {"center":ref,"radius":rad,"lower":ref-rad,"upper":ref+rad,
                "classification":"positive" if ref-rad>0 else "negative" if ref+rad<0 else "zero-containing"}
    out={"status":"NUMERICAL_ONLY","grids":grids,"reference":rr[-1],"intervals":{}}
    for qname in ["Qsp","QKsp"]:
        D=out["intervals"][qname]={}
        for key in SP:
            D[key]=make([x[qname]["raw_terms"][key] for x in rr],max(x[qname]["pointwise_abs_scales"][key] for x in rr))
        # Sum interval radii; no residual-only matching.
        center=rr[-1][qname]["raw_total"];rad=math.fsum(x["radius"] for x in D.values())
        D["raw_total"]={"center":center,"radius":rad,"lower":center-rad,"upper":center+rad,"classification":"positive" if center-rad>0 else "negative" if center+rad<0 else "zero-containing"}
    D=out["intervals"]["V_components"]={}
    for key in VS:
        D[key]=make([x["V_components"][key] for x in rr],nu**2*max(x["V_abs_unscaled"][key] for x in rr))
    out["intervals"]["V_total"]={"center":rr[-1]["V_total"],"radius":math.fsum(x["radius"] for x in D.values())}
    return out

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("fixture");ap.add_argument("output");ap.add_argument("--grids",type=int,nargs=3,default=[32,48,64]);a=ap.parse_args()
    src=json.load(open(a.fixture));cases=src["cases"] if isinstance(src,dict) and "cases" in src else src
    out=[]
    for c in cases:
        out.append({"id":c.get("id"),**panel(c["modes"],float(c["nu"]),float(c.get("epsilon",1/16)),tuple(a.grids))})
    json.dump(out,open(a.output,"w"),indent=2,allow_nan=False)
