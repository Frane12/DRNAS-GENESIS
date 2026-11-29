"""NS-GRAV-17: unforced, dealiased periodic Fourier-Galerkin NS.
No artificial vorticity cap. Finite-resolution numerical diagnostics only.
"""
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq

def run(N,case,dt,T,nu=.01):
    x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    k=np.array(np.broadcast_arrays((fftfreq(N)*N)[:,None,None],(fftfreq(N)*N)[None,:,None],(rfftfreq(N)*N)[None,None,:]))
    k2=(k*k).sum(0);safe=np.where(k2==0,1,k2);mask=np.max(abs(k),axis=0)<N/3;mask[0,0,0]=False
    w=np.ones(N//2+1);w[1:-1]=2;w=w[None,None,:]/N**6
    fft=lambda u:rfftn(u,axes=(-3,-2,-1));ifft=lambda a:irfftn(a,s=(N,N,N),axes=(-3,-2,-1))
    def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
    def curl(a):return 1j*cross(k,a)
    def em(a):return .5*np.sum(abs(a)**2,axis=0)*w
    cuts=np.array([2,4,8]); bands=[k2>r*r for r in cuts]
    # For integer wave numbers, Z=sum_m E_{|k|^2>m}. All resolved cutoffs.
    shell=np.rint(k2).astype(int); M=int(shell[mask].max()); alltail=lambda x: np.cumsum(np.bincount(shell[mask],weights=x[mask],minlength=M+1)[::-1])[::-1][1:]
    # alltail index m contains sum of shell energies/fluxes for shell>m.
    def rhs(a):
        n=proj(fft(cross(ifft(a),ifft(curl(a)))))
        tr=np.real(np.sum(a.conj()*n,axis=0))*w;d=2*nu*k2*em(a)
        return n-nu*k2*a,np.r_[d.sum(),*[tr[b].sum() for b in bands],*[d[b].sum() for b in bands],*[max(0.,tr[b].sum()) for b in bands],alltail(tr),alltail(d)]
    if case=='TG':u=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros((N,N,N))])
    elif case in ('four','minusfour'):
        u=np.zeros((3,N,N,N));sgn=1 if case=='four' else -1
        for kk,amp,kind in [((0,1,1),(-1,-2,2),'cos'),((1,0,0),(0,0,2),'sin'),((1,1,0),(-2,2,-1),'sin'),((1,1,1),(2,-2,0),'cos')]:
            f=(np.cos if kind=='cos' else np.sin)(kk[0]*X+kk[1]*Y+kk[2]*Z);u+=sgn*np.array(amp)[:,None,None,None]*f
        u*=np.sqrt(.125/em(proj(fft(u))).sum())
    elif case=='tubes':
        u=np.zeros((3,N,N,N)); sig=.42; grid=(X,Y,Z)
        for axis,sgn,c1,c2 in [(0,1,1.1,1.8),(0,-1,3.6,4.3),(1,1,1.8,2.2),(1,-1,4.,4.7),(2,1,2.,1.3),(2,-1,4.6,3.9)]:
            j,l=[i for i in range(3) if i!=axis];g=np.broadcast_to(np.exp((np.cos(grid[j]-c1)+np.cos(grid[l]-c2)-2)/sig**2),(N,N,N)).copy();g-=g.mean();u[axis]+=sgn*g
        a=proj(curl(fft(u))/safe);a*=np.sqrt(.125/em(a).sum());u=ifft(a)
    else:raise ValueError(case)
    a=proj(fft(u)); initial=em(a); E0=initial.sum(); EH0=np.array([initial[b].sum() for b in bands]);ledger=np.zeros(10+2*M); peak_flux=np.zeros(M); Z0=(k2*initial).sum();tail0=alltail(initial); lam=2*nu*np.arange(1,M+1); memory=np.zeros(M); positive_memory=np.zeros(M); maximum_signed=np.zeros(M); maximum_positive=np.zeros(M); peak_pi=np.zeros(M)
    def metrics(a,L,t):
        u=ifft(a);o=ifft(curl(a));A=np.stack([ifft(1j*k[j]*a) for j in range(3)],axis=1);S=(A+A.swapaxes(0,1))/2
        sn=np.einsum('ijxyz,jxyz->ixyz',S,o);om2=(o*o).sum(0); P=np.mean(np.sum(o*sn,axis=0))
        source=-np.einsum('ijxyz,jixyz->xyz',A,A); ph=-fft(source)*mask/safe;ph[0,0,0]=0
        H=np.stack([np.stack([ifft(-k[i]*k[j]*ph) for j in range(3)]) for i in range(3)])
        pw=-np.einsum('ixyz,ijxyz,jxyz->xyz',o,H,o)/np.maximum(om2,1e-30);top=om2>=np.quantile(om2,.99)
        e=em(a);n=proj(fft(cross(u,o))); tr=np.real(np.sum(a.conj()*n,axis=0))*w; D=2*nu*(k2*k2*e).sum();EH=np.array([e[b].sum() for b in bands]); E=e.sum(); Z=(k2*e).sum()
        initial_term=np.exp(-lam*t)*tail0
        signed=initial_term+memory; positive=initial_term+positive_memory; actual=alltail(e)
        return dict(filtered_signed=float(signed.sum()),filtered_positive=float(positive.sum()),filtered_min_margin=float(np.min(signed-actual)),filtered_bound_error=float(max(0., np.max(actual-signed))),filtered_signed_max_sum=float(Z0+maximum_signed.sum()),filtered_positive_max_sum=float(Z0+maximum_positive.sum()),weighted_peak_flux=float(np.sum(peak_pi/lam)),t=t,E=float(E),Z=float(Z),P=float(P),D=float(D),omega_max=float(np.sqrt(om2.max())),top_pressure=float(pw[top].mean()),B=float(np.mean(np.sum(sn*sn,axis=0))/2),heat=float(L[0]),flux=[float(tr[b].sum()) for b in bands],EH=EH.tolist(),flux_integral=L[1:4].tolist(),high_heat=L[4:7].tolist(),positive_flux=L[7:10].tolist(),Z_bound=float(Z0+peak_flux.sum()),flux_envelope=float(peak_flux.sum()),all_cutoff_error=float(np.max(abs(alltail(e)-tail0-L[10:10+M]+L[10+M:]))),layer_cake_error=float(abs(alltail(e).sum()-Z)),all_cutoffs=M,energy_error=float(abs(E+L[0]-E0)),band_error=float(np.max(abs(EH-EH0-L[1:4]+L[4:7]))),transfer_error=float(abs(tr.sum())),stretch_error=float(abs(P-(k2*tr).sum())),edge_fraction=float(e[np.max(abs(k),axis=0)>=N/3-2].sum()/E))
    nsteps=round(T/dt);dt=T/nsteps;stride=max(1,round(.2/dt));rows=[metrics(a,ledger,0.)]
    # Exact convolution of linearly interpolated endpoint flux on each step.
    z=lam*dt; decay=np.exp(-z); bcoef=(z+np.expm1(-z))/(lam*z); acoef=-np.expm1(-z)/lam-bcoef
    last=rhs(a)[1][10:10+M]; peak_pi=np.maximum(peak_pi,last)
    for i in range(1,nsteps+1):
        b,p=rhs(a);c,q=rhs(a+dt*b/2);d,r=rhs(a+dt*c/2);e,s=rhs(a+dt*d);a=proj(a+dt*(b+2*c+2*d+e)/6);ledger+=dt*(p+2*q+2*r+s)/6; peak_flux=np.maximum(peak_flux,ledger[10:10+M])
        new=rhs(a)[1][10:10+M]; memory=decay*memory+acoef*last+bcoef*new; positive_memory=decay*positive_memory+acoef*np.maximum(last,0)+bcoef*np.maximum(new,0);last=new
        maximum_signed=np.maximum(maximum_signed,memory);maximum_positive=np.maximum(maximum_positive,positive_memory);peak_pi=np.maximum(peak_pi,new)
        if i%stride==0 or i==nsteps:rows.append(metrics(a,ledger,i*dt))
    return dict(case=case,N=N,dt=dt,nu=nu,cuts=cuts.tolist(),rows=rows,maximum_signed=maximum_signed.tolist(),maximum_positive=maximum_positive.tolist(),peak_pi=peak_pi.tolist())
if __name__=='__main__':
    N=int(sys.argv[1]);case=sys.argv[2];dt=float(sys.argv[3]);T=float(sys.argv[4]);start=time.time();r=run(N,case,dt,T);Path(__file__).with_name(f'{case}_{N}.json').write_text(json.dumps(r,indent=2));print(case,N,'seconds',time.time()-start,flush=True)
