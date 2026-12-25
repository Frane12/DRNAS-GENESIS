"""One explicitly frozen analytic-family scalar shell. NOT original master R_rem.
Direct masked source exchange, full receiver and original-form radial kernel.
Independent periodic quadratures; no certification of discontinuous mask integration.
"""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import fft
from scipy.special import expit
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import nemesis_material_event_order3 as R
import frozen_scalar_receiver_storage as S
import adaptive_scale_full_moment_jets as J
# Frozen admissible member constants (no fit).
R0=1.; RJ=.5; s=RJ/R0;beta=.1;delta=.5;gamma=.5;Rstar=1.5;cstar=.4;lstar=.01;Lstar=.6;astar=.2
Rc=cstar*Rstar*s**beta;LAMBDA=s**(-.5);KBASE=32.;KSTAR=1.;r0=.1; coeff=-2/3
def eta(x):return S.chi(2*np.asarray(x))
def annulus(r):return eta(r/RJ)-eta(2*r/RJ)
def profile(x):return math.exp(-1/(1-x*x)) if 0<=x<1 else 0.
norm=4*math.pi*quad(lambda x:x*x*profile(x),0,1,epsabs=1e-14)[0]
def mass_derivs(r,R):
    x=r/R
    if x>=1:return 1.,0.,0.
    m=4*math.pi*quad(lambda y:y*y*profile(y),0,x,epsabs=1e-14)[0]/norm
    psi=profile(x)/(norm*R**3)
    dp=psi*(-2*x/(1-x*x)**2)/R
    return m,4*math.pi*r*r*psi,8*math.pi*r*psi+4*math.pi*r*r*dp
def AB(r,R):
    m,m1,m2=mass_derivs(r,R)
    return ((-15*m/r**4+7*m1/r**3-m2/r**2)/(4*math.pi),(3*m/r**4-m1/r**3)/(4*math.pi))
def weights(n,Kad):
    f,z=R.fs(n); k2=f[:,None,None]**2+f[None,:,None]**2+z[None,None,:]**2
    unique=np.unique(k2);x,w=leggauss(96);r=RJ*(.625+.375*x);w=w*RJ*.375
    # Fixed scalar multiplier full mean minus cosine (spherical integral).
    vals=4*math.pi*np.sum((w*annulus(r)/r)[None,:]*(1-np.sinc(np.sqrt(unique)[:,None]*r[None,:]/math.pi)),axis=1)
    M=vals[np.searchsorted(unique,k2)]
    return M*((k2>=LAMBDA**2)&(k2<=Kad**2)),k2
def psi_hat(k2,R0):
    x,w=leggauss(96);r=(x+1)/2;w=w/2
    unique=np.unique(k2)
    a=4*math.pi/norm*np.sum((w*r*r*np.array([profile(t) for t in r]))[None,:]*np.sinc(np.sqrt(unique)[:,None]*r[None,:]*R0/math.pi),axis=1)
    return a[np.searchsorted(unique,k2)]
def inverse(arr,n):
    return fft.irfftn(arr,s=(n,n,n),axes=(-3,-2,-1),norm="forward",workers=2)
def forward(arr):return fft.rfftn(arr,axes=(-3,-2,-1),norm="forward",workers=2)
def receiver(U,n,Kad,Q):
    T,k2=weights(n,Kad);I=k2>=(Q**.5/RJ)**2
    uh=np.array([R.pad(U,j,n) for j in range(3)])
    u=inverse(uh,n);Tu=inverse(uh*T,n)
    speed=np.sqrt(np.sum(u*u,axis=0));h=u*speed
    z=np.sum(u*Tu,axis=0);z=np.divide(z,speed,out=np.zeros_like(z),where=speed>0)
    W=speed*Tu+u*z
    Th=inverse(forward(h)*T,n)
    psihat=forward(W+Th)*I
    psi=inverse(psihat,n)
    return u,psi,psihat,T,k2,h,W,Tu
def shift_integral(U,n,stride,L,Kad,Q):
    u,psi,ph,T,k2,h,W,Tu=receiver(U,n,Kad,Q)
    F=float(np.mean(np.sum(h*Tu,axis=0)));del ph,T,k2,h,W,Tu
    step=2*math.pi*stride/n;kmax=int(Rc/step);strong=0.;weak=0.;unmasked=0.;mask_count=0;count=0;shifts=0
    for i in range(-kmax,kmax+1):
        for j in range(-kmax,kmax+1):
            for k in range(-kmax,kmax+1):
                if (i,j,k)<=(0,0,0):continue
                rad=step*math.sqrt(i*i+j*j+k*k)
                if rad>Rc:continue
                nvec=np.array([i,j,k])*step/rad
                aa,bb=AB(rad,L);ar,br=AB(rad,Rc);A=aa-ar;B=bb-br
                d=np.roll(u,shift=(i*stride,j*stride,k*stride),axis=(1,2,3))-u
                dp=psi-np.roll(psi,shift=(i*stride,j*stride,k*stride),axis=(1,2,3))
                dd=np.sum(d*d,axis=0);dn=sum(nvec[l]*d[l] for l in range(3));pn=sum(nvec[l]*dp[l] for l in range(3));pc=np.sum(d*dp,axis=0)
                integrand=A*dn*dn*pn+B*(2*dn*pc+dd*pn)
                threshold=astar*s**delta*Q**(-.5)*(rad/Rc)**gamma
                mask=dd>threshold**2
                st=float(np.mean(np.where(mask,integrand,0.)));wk=float(np.mean(np.where(mask,0.,integrand)));tot=float(np.mean(integrand))
                strong+=st;weak+=wk;unmasked+=tot
                mask_count+=int(np.sum(mask));count+=mask.size;shifts+=1
                del d,dp,dd,dn,pn,pc,integrand,mask
    # One representative per ±z pair: exact exchange factor 1/2 cancels doubled sampling.
    out=dict(x_grid=n,z_grid=n//stride,z_spacing=step,half_shifts=shifts,mask_fraction=mask_count/count,F=F,strong=coeff*step**3*strong,weak=coeff*step**3*weak,unmasked=coeff*step**3*unmasked)
    out["signed_mask_partition_error"]=out["strong"]+out["weak"]-out["unmasked"]
    return out
def ref_quad(U,N,G,V,U1,n,L,Kad,Q):
    u,psi,ph,T,k2,h,W,Tu=receiver(U,n,Kad,Q)
    # Full gradient multiply by compact kernel Fourier difference.
    q=psi_hat(k2,L)-psi_hat(k2,Rc);g=np.array([R.pad(G,j,n) for j in range(3)])
    gu=inverse(g*q,n)
    source=coeff*float(np.mean(np.sum(psi*gu,axis=0)))
    full_hi=coeff*float(np.mean(np.sum(psi*inverse(g,n),axis=0)))
    F=float(np.mean(np.sum(h*Tu,axis=0)));out=dict(grid=n,unmasked_source=source,full_highinput_pressure=full_hi,F=F)
    del gu,q,psi,ph
    for name,v,sign in [("transport",N,1),("viscosity",V,1),("pressure_full",G,-1),("direct",U1,1)]:
        a=np.array([R.pad(v,j,n) for j in range(3)])
        d1=sign*float(np.mean(np.sum(W*inverse(a,n),axis=0)));d2=sign*float(np.mean(np.sum(h*inverse(a*T,n),axis=0)))
        out[name+"_Dh"]=d1;out[name+"_T"]=d2;out[name]=d1+d2
    out["signed_identity_residual"]=out["direct"]-out["transport"]-out["viscosity"]-out["pressure_full"]
    return out
def main(a):
    z=np.load(a.input);u=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"])
    assert hashlib.sha256(u.tobytes()).hexdigest()==a.field
    f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2)
    K=41;assert abs(t-.5615)<1e-10
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        U,N,G,V,U1,res=S.make_nonlinear(g,u,nu,td,K)
        Z=J.moment(U,U,1);A2=J.moment(U,U,2);M=Z;Q=M/8.5625;d=math.sqrt(1/A2+1/(Z*M*M))
        Lnext=min(Rc,Lstar*s**delta*Q**-1.5);L=min(Rc,max(Lnext,Lstar*s**delta*d))
        Kad=max(2*LAMBDA,min(KBASE,KSTAR*s**(-delta)/d))
        assert L<Rc and L>=lstar*s**delta*Q**-2.5
        out=dict(t=t,n=n,K=K,Q=Q,M_sample=M,d=d,Lnext=Lnext,Lad=L,Rc=Rc,Kad=Kad,Lambda=LAMBDA,input_high=Q**.5/RJ,exterior_selector=1,beta=beta,delta=delta,gamma=gamma,reference=[],masked=[])
        for m in [180,250]:
            ref=ref_quad(U,N,G,V,U1,m,L,Kad,Q);out["reference"].append(ref);print("SHELL_REFERENCE",json.dumps(ref),flush=True)
        for m,stride in [(96,2),(128,2)]:
            v=shift_integral(U,m,stride,L,Kad,Q);out["masked"].append(v);print("MASKED_SHELL",json.dumps(v),flush=True)
        out["scope"]="Frozen one admissible shell geometry; sampled-record conditional; discontinuous strong mask direct quadrature not certified; true original master family no unique numeric profiles, no full R_rem claim"
        Path(a.output).write_text(json.dumps(out,indent=2));print("MASKED_SHELL_RESULT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--output",default="masked_shell.json");main(p.parse_args())
