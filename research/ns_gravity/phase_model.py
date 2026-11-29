import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
import json, sys, time
from pathlib import Path

def run(N,nu,dt,T=10,nsur=24,seed=909):
    x=np.arange(N)*2*np.pi/N
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    v=np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros((N,N,N))])
    k=np.array(np.broadcast_arrays((fftfreq(N)*N)[:,None,None],(fftfreq(N)*N)[None,:,None],(rfftfreq(N)*N)[None,None,:]))
    k2=np.sum(k*k,axis=0); ksafe=np.where(k2==0,1,k2)
    mask=np.max(np.abs(k),axis=0)<N/3
    w=np.ones(N//2+1);w[1:-1]=2
    w=w[None,None,:]/N**6
    axes=(1,2,3)
    fft=lambda u:rfftn(u,axes=axes)
    ifft=lambda a:irfftn(a,s=(N,N,N),axes=axes)
    def project(a):
        return (a-k*np.sum(k*a,axis=0)/ksafe)*mask
    def cross(a,b):
        return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def nonlinear(a):
        om=1j*cross(k,a)
        return project(fft(cross(ifft(a),ifft(om))))
    def rhs(a):return nonlinear(a)-nu*k2*a
    rng=np.random.default_rng(seed)
    def metrics(a,t):
        modal=.5*np.sum(np.abs(a)**2,axis=0)*w
        transfer=np.real(np.sum(np.conj(a)*nonlinear(a),axis=0))*w
        E=modal.sum(); en=(k2*modal).sum()
        P=(k2*transfer).sum(); D=2*nu*(k2*k2*modal).sum()
        om=ifft(1j*cross(k,a)); loc=np.zeros((N,N,N))
        for j in range(3):
            du=ifft(1j*k[j]*a)
            loc+=om[j]*np.sum(om*du,axis=0)
        pos=np.maximum(loc,0).mean();neg=np.maximum(-loc,0).mean()
        gross=np.abs(k2*transfer).sum()
        ret=dict(t=t,E=E,Z=en,P=P,D=D,net=P-D,ratio=P/D,positive=pos,negative=neg,local_coherence=P/(pos+neg) if pos+neg>1e-14 else 0.,spectral_coherence=P/gross if gross>1e-14 else 0.,gross_spectral=gross,stretch_check=abs(pos-neg-P),energy_residual=abs(transfer.sum()),div=np.max(np.abs(np.sum(k*a,axis=0)))/N**3,omega_max=np.sqrt(np.sum(om**2,axis=0)).max(),edgeE=modal[np.max(np.abs(k),axis=0)>=N/3-2].sum()/E)
        if abs(t-round(t))<dt/2:
            ps=[];err=[]
            for _ in range(nsur):
                b=rfftn(rng.normal(size=(N,N,N))); b=b/np.maximum(abs(b),1e-300)
                ar=a*b[None,...]
                mr=.5*np.sum(np.abs(ar)**2,axis=0)*w
                tr=np.real(np.sum(np.conj(ar)*nonlinear(ar),axis=0))*w
                ps.append(float((k2*tr).sum()));err.append(float(np.max(np.abs(mr-modal))))
            ret.update(surrogates=ps,surrogate_mean=float(np.mean(ps)),surrogate_std=float(np.std(ps,ddof=1)),surrogate_max_energy_error=max(err),surrogate_quantiles=np.quantile(ps,[.025,.5,.975]).tolist())
        return ret
    a=project(fft(v)); n=round(T/dt); dt=T/n; record=round(.2/dt)
    out=[metrics(a,0.)]
    for j in range(1,n+1):
        a1=rhs(a);a2=rhs(a+dt/2*a1);a3=rhs(a+dt/2*a2);a4=rhs(a+dt*a3)
        a=project(a+dt/6*(a1+2*a2+2*a3+a4))
        if j%record==0 or j==n:out.append(metrics(a,j*dt))
    return {'N':N,'nu':nu,'dt':dt,'surrogates_per_integer_time':nsur,'seed':seed,'rows':out}
if __name__=='__main__':
    N=int(sys.argv[1]); nu=float(sys.argv[2]); dt=float(sys.argv[3]);T=float(sys.argv[4]) if len(sys.argv)>4 else 10.
    start=time.time();r=run(N,nu,dt,T)
    path=Path(__file__).parent/f'N{N}_nu{nu}_dt{dt}.json';path.write_text(json.dumps(r,indent=2))
    rows=r['rows']; peak=max(rows,key=lambda x:x['Z']);print('runtime',time.time()-start,'start',rows[0],'peak',peak,'end',rows[-1],flush=True)
