#!/usr/bin/env python3
"""Nonlinear skew oscillator and spectral concentration feedback.
Exact identity for smooth incompressible periodic NS, independently
checked on finite dealiased numerical trajectories. No global proof.
"""
import numpy as np
from scipy.fft import fftn,ifftn
from fractions import Fraction as F
import argparse,json
from pathlib import Path
from collections import defaultdict

def exact_initial(scale):
    # Imaginary Fourier coefficient b with uhat=i*b, including full pair sums.
    a=F(scale); b={}
    for k,v in [((0,1,0),(16,0,0)),((0,0,1),(1,0,0)),((1,0,0),(0,0,16)),((1,1,0),(0,0,-16))]:
        for s in (-1,1):b[tuple(s*x for x in k)]=tuple(-s*a*F(x,2) for x in v)
    dot=lambda x,y:sum(i*j for i,j in zip(x,y))
    n=defaultdict(lambda:[F(0)]*3)
    for p,v in b.items():
        for q,w in b.items():
            k=tuple(x+y for x,y in zip(p,q))
            for j in range(3):n[k][j]+=dot(v,q)*w[j]
    for k,v in list(n.items()):
        if not any(k):
            assert not any(v);del n[k];continue
        n[k]=tuple(x-dot(k,v)*y/dot(k,k) for x,y in zip(v,k))
        assert dot(k,n[k])==0
    S=sum(dot(v,v) for v in b.values())
    Z2=sum(dot(k,k)*dot(v,v) for k,v in b.items())
    D=sum(dot(k,k)**2*dot(v,v) for k,v in b.items())
    P=sum(dot(k,k)*dot(v,n.get(k,(0,0,0))) for k,v in b.items())
    assert sum(dot(v,n.get(k,(0,0,0))) for k,v in b.items())==0
    m=Z2/S; V=D/S-m*m; C=2*P/S; B=sum(dot(v,v) for v in n.values())/S
    assert V>=0 and C*C<=4*V*B and C-2*V<=B/2
    assert (S/2,Z2/2,P,D)==(F(769,4)*a*a,F(1025,4)*a*a,1024*a**3,F(1537,2)*a*a)
    return dict(E=str(S/2),Z=str(Z2/2),m=str(m),transfer=str(C),dissipation=str(2*V),m_derivative=str(C-2*V),nonlinear_norm_squared=str(B))

def run(N,H,scale,T=.35):
    x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    k=np.rint(np.fft.fftfreq(N)*N).astype(int); K=np.array(np.meshgrid(k,k,k,indexing='ij')); A=np.sum(K*K,axis=0)
    mask=np.max(abs(K),axis=0)<=((N-1)//3)
    inv=np.divide(1.,A,out=np.zeros_like(A,dtype=float),where=A!=0); axes=(1,2,3)
    def proj(h):return (h-K*np.sum(K*h,axis=0)*inv)*mask
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def nonlinear(h):
        u=ifftn(h,axes=axes,norm='forward').real; omega=ifftn(1j*cross(K,h),axes=axes,norm='forward').real
        return proj(fftn(cross(u,omega),axes=axes,norm='forward'))
    def rhs(h):return nonlinear(h)-A*h
    h=proj(fftn(scale*np.array([16*np.sin(Y)+np.sin(Z),np.zeros_like(X),16*np.sin(X)-16*np.sin(X+Y)]),axes=axes,norm='forward'))
    def inner(a,b):return float(np.sum((a.conj()*b).real))
    def measure(t,h):
        n=nonlinear(h); norm=inner(h,h); m=inner(h,A*h)/norm; v=h/np.sqrt(norm); av=(A-m)*v; b=n/np.sqrt(norm); var=inner(av,av); osc=2*inner(av,b); dissip=2*var; mdot=osc-dissip; b2=inner(b,b); z=inner(h,A*h)/2; zdot=inner(A*h,n-A*h)
        residual=abs(mdot-(2*zdot/norm+2*m*m))
        assert residual<1e-8*max(1,abs(mdot)); assert mdot<=b2/2+1e-8*max(1,b2); assert abs(inner(h,n))<1e-8*max(1,norm)
        return [t,norm/2,z,m,osc,dissip,mdot,b2,zdot,residual]
    steps=round(T*H);dt=T/steps;rows=[measure(0,h)]
    for i in range(steps):
        a=rhs(h);b=rhs(h+dt*a/2);c=rhs(h+dt*b/2);d=rhs(h+dt*c);h=proj(h+dt*(a+2*b+2*c+d)/6)
        rows.append(measure((i+1)*dt,h))
    r=np.array(rows)
    def crossings(j):return r[np.where(r[:-1,j]*r[1:,j]<0)[0]+1,0].tolist()
    integ=lambda a:float(np.trapezoid(a,r[:,0]))
    assert np.all(np.diff(r[:,1])<=1e-8)
    exact=exact_initial(scale)
    assert np.allclose(r[0,1:7],[float(F(exact[k])) for k in ("E","Z","m","transfer","dissipation","m_derivative")],rtol=0,atol=1e-8)
    result=dict(N=N,H=H,scale=scale,initial=r[0].tolist(),final=r[-1].tolist(),peak_m=r[r[:,3].argmax()].tolist(),peak_Z=r[r[:,2].argmax()].tolist(),transfer_crossings=crossings(4),m_crossings=crossings(6),Z_crossings=crossings(8),integrated_transfer=integ(r[:,4]),integrated_dissipation=integ(r[:,5]),balance_error=abs(r[-1,3]-r[0,3]-integ(r[:,6])),max_identity_error=float(r[:,9].max()))
    return r,result

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--scale",type=int,choices=(1,-1,2),required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    results=[]
    for N,H in ((24,256),(32,512),(48,1024)):
        rows,result=run(N,H,a.scale)
        results.append(result)
        np.savetxt(a.out/f"trajectory_{N}.csv",rows,delimiter=",",comments="",header="t,E,Z,m,transfer,dissipation,mdot,nonlinear_norm2,Zdot,identity_error")
        print("NS_OSC02_ROW "+json.dumps(result),flush=True)
    report=dict(exact=exact_initial(a.scale),rows=results,scope="Smooth-solution algebra and finite numerical periodic proxy; no uniform bound or regularity certificate",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_OSC02_SUMMARY "+json.dumps(report),flush=True)
