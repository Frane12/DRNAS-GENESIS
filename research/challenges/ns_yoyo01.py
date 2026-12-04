"""Numerical pilot on T^3, not an R^3 proof. No imposed feedback."""
import json
import numpy as np

def run(n, nu, dt, T):
    x = np.arange(n)*2*np.pi/n
    X,Y,Z = np.meshgrid(x,x,x,indexing='ij')
    k = np.fft.fftfreq(n,1/n)
    K = np.array(np.meshgrid(k,k,k,indexing='ij'))
    k2 = np.sum(K*K,axis=0); safe = np.where(k2==0,1,k2)
    mask = np.all(abs(K)<n/3,axis=0)
    def fft(v): return np.fft.fftn(v,axes=(1,2,3))
    def inv(v): return np.fft.ifftn(v,axes=(1,2,3)).real
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(v): return (v-K*np.sum(K*v,axis=0)/safe)*mask
    def curl(v): return 1j*cross(K,v)
    def rhs(v): return proj(fft(cross(inv(v),inv(curl(v)))))-nu*k2*v
    v=proj(fft(np.array([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros_like(X)])))
    def diag(v):
        w=inv(curl(v)); E=.5*np.mean(np.sum(inv(v)**2,axis=0)); Q=.5*np.mean(np.sum(w*w,axis=0))
        S=sum(np.mean(w[i]*w[j]*inv(1j*K[j]*v)[i]) for j in range(3) for i in range(3))
        D=nu*sum(np.mean(np.sum(inv(1j*K[j]*curl(v))**2,axis=0)) for j in range(3))
        rate=np.mean(np.sum(w*inv(curl(rhs(v))),axis=0))
        assert abs(rate-(S-D))<1e-9*max(1,abs(S),D)
        return E,Q,S,D
    rows=[]; steps=round(T/dt)
    for i in range(steps+1):
        if i%5==0 or i==steps: rows.append((i*dt,*diag(v)))
        if i==steps: break
        a=rhs(v); b=rhs(v+dt*a/2); c=rhs(v+dt*b/2); d=rhs(v+dt*c); v=proj(v+dt*(a+2*b+2*c+d)/6)
    peak=max(rows,key=lambda r:r[2]); signs=[np.sign(r[3]-r[4]) for r in rows]
    return dict(n=n,nu=nu,dt=dt,initial=rows[0],peak=peak,final=rows[-1],positive_to_negative=sum(int(a>0 and b<0) for a,b in zip(signs,signs[1:])),energy_nonincreasing=all(b[1]<=a[1]+1e-10 for a,b in zip(rows,rows[1:])),max_ratio=max(r[3]/r[4] for r in rows),rows=rows)

if __name__=='__main__':
    # Exact imposed-strain ODE counterexample, not an NS singularity:
    # q'=4nu-2q/(1-t), q(0)=1, nu=.1.
    ts=[0,.5,.9,.99,.999]
    print('YOYO_ODE',json.dumps([(t,(1-t)**2+.4*t*(1-t)) for t in ts]),flush=True)
    for n,nu,dt,T in [(16,.1,.02,4),(24,.1,.02,4),(16,.03,.02,4),(24,.03,.02,4),(24,.015,.025,7),(32,.015,.025,7),(32,.015,.0125,7)]:
        print('YOYO_NS',json.dumps(run(n,nu,dt,T)),flush=True)
    print('YOYO_SCOPE',json.dumps(dict(domain='T3',scope='numerical pilot only',universal_regularity='UNKNOWN',R3_gate='UNKNOWN',feedback_theorem='UNKNOWN')))
