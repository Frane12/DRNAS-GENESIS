"""Same frozen particular annulus: full scalar radial qJ vs transport Fourier pairing.
Chosen k0=1 for original-form low/high q; no full master claim."""
import argparse,json,math,hashlib,tempfile,os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numpy.polynomial.legendre import leggauss
import nemesis_material_event_order3 as R
import frozen_scalar_receiver_storage as S
import particular_masked_scalar_shell as P
import adaptive_scale_full_moment_jets as J
def full_weight(n):
    f,z=R.fs(n);k2=f[:,None,None]**2+f[None,:,None]**2+z[None,None,:]**2
    uniq=np.unique(k2);x,w=leggauss(96);r=P.RJ*(.625+.375*x);w=w*P.RJ*.375
    vals=4*math.pi*np.sum((w*P.annulus(r)/r)[None,:]*(1-np.sinc(np.sqrt(uniq)[:,None]*r[None,:]/math.pi)),axis=1)
    return vals[np.searchsorted(uniq,k2)],k2
def deriv_eta(x):
    return float(-S.dlogcut(np.array([2*x]))[0]/x) if x>0 else 0.
def weight_deriv(r):
    chi=float(P.annulus(np.array([r]))[0]);chp=(deriv_eta(r/P.RJ)-2*deriv_eta(2*r/P.RJ))/P.RJ
    return chp/r**3-3*chi/r**4
def radial(U,n,stride,k_low):
    uh=np.array([R.pad(U,j,n) for j in range(3)]);u=P.inverse(uh,n)
    _,k2=full_weight(n);ulo=P.inverse(uh*(k2<=k_low*k_low),n);del uh,k2
    h=u*np.sqrt(np.sum(u*u,axis=0))
    step=2*math.pi*stride/n;kmax=int(P.RJ/step);tot=lo=hi=0.;shifts=0
    for i in range(-kmax,kmax+1):
     for j in range(-kmax,kmax+1):
      for k in range(-kmax,kmax+1):
       if (i,j,k)<=(0,0,0):continue
       r=step*math.sqrt(i*i+j*j+k*k)
       if r<P.RJ/4 or r>P.RJ:continue
       v=np.array([i,j,k])*step/r; shift=(i*stride,j*stride,k*stride)
       d=u-np.roll(u,shift=shift,axis=(1,2,3))
       dl=ulo-np.roll(ulo,shift=shift,axis=(1,2,3))
       dh=h-np.roll(h,shift=shift,axis=(1,2,3))
       jj=np.sum(dh*d,axis=0);q=sum(v[l]*d[l] for l in range(3));ql=sum(v[l]*dl[l] for l in range(3));qh=q-ql;w=weight_deriv(r)
       tot+=w*float(np.mean(q*jj));lo+=w*float(np.mean(ql*jj));hi+=w*float(np.mean(qh*jj));shifts+=1
       del d,dl,dh,jj,q,ql,qh
    a=dict(x_grid=n,z_grid=n//stride,half_shifts=shifts,radial=step**3*tot,low_q=step**3*lo,high_q=step**3*hi)
    a["partition_error"]=a["radial"]-a["low_q"]-a["high_q"];return a
def fft_transport(U,N,n,Kad):
    M,k2=full_weight(n); mask=(k2>=P.LAMBDA**2)&(k2<=Kad**2)
    uh=np.array([R.pad(U,j,n) for j in range(3)]);nh=np.array([R.pad(N,j,n) for j in range(3)])
    u=P.inverse(uh,n);nv=P.inverse(nh,n);speed=np.sqrt(np.sum(u*u,axis=0));h=u*speed
    z=np.sum(u*nv,axis=0);z=np.divide(z,speed,out=np.zeros_like(z),where=speed>0);dh=speed*nv+u*z
    out=dict(grid=n)
    for name,w in [("full",M),("projected",M*mask),("complement",M*(~mask))]:
        a=float(np.mean(np.sum(dh*P.inverse(uh*w,n),axis=0)));b=float(np.mean(np.sum(h*P.inverse(nh*w,n),axis=0)))
        out[name+"_Dh"]=a;out[name+"_T"]=b;out[name]=a+b
    out["partition_error"]=out["full"]-out["projected"]-out["complement"];return out
def main(a):
    z=np.load(a.input);u=z["u"];t=float(z["t"]);nu=float(z["nu"]);n=int(z["n"])
    assert hashlib.sha256(u.tobytes()).hexdigest()==a.field
    f=np.rint(np.fft.fftfreq(n)*n).astype(int);g=SimpleNamespace(n=n,f=f,workers=2);assert abs(t-.5615)<1e-10
    with tempfile.TemporaryDirectory(dir=os.environ.get("RUNNER_TEMP")) as td:
        U,N,G,V,U1,res=S.make_nonlinear(g,u,nu,td,41)
        Z=J.moment(U,U,1);A2=J.moment(U,U,2);M=Z;d=math.sqrt(1/A2+1/(Z*M*M));Kad=max(2*P.LAMBDA,min(P.KBASE,P.KSTAR*P.s**(-P.delta)/d))
        k_low=(P.R0/P.RJ)**(1/6)
        out=dict(t=t,n=n,Kad=Kad,k_low=k_low,radial=[],fourier=[])
        for m in [180,250]:
            q=fft_transport(U,N,m,Kad);out["fourier"].append(q);print("SHELL_TRANSPORT",json.dumps(q),flush=True)
        for m,stride in [(96,2),(128,2)]:
            q=radial(U,m,stride,k_low);out["radial"].append(q);print("SHELL_RADIAL_QJ",json.dumps(q),flush=True)
        out["scope"]="full unprojected scalar shell radial production vs signed transport, fixed shell, particular k0; no matched R_rem claim; numerical quadrature non-certified"
        Path(a.output).write_text(json.dumps(out,indent=2));print("RADIAL_QJ_RESULT",json.dumps(out),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True);p.add_argument("--field",required=True);p.add_argument("--output",default="radial_qj.json");main(p.parse_args())
