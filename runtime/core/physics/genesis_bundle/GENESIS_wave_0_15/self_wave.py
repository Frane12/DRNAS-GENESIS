"""Source-free 1+1 Galerkin experiment, exact GENESIS 0.13 action, finite Fourier basis."""
import json,sys,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'DRNAS_GENESIS_0_13'))
from unknown_search import candidate,Q
m=candidate(Q(1,4),Q(7,8),1,Q(4),Q(4)); a=float(m['a'])
pol={n:np.polynomial.Polynomial(list(map(float,m[n]))) for n in ('w','C','C1','C2')}; w=pol['w']; wp=w.deriv(); wpp=wp.deriv()
I=np.eye(2); J=np.array([[0.,1.],[-1.,0.]])
def local(v,x):
    S=np.sum(v*v-x*x,axis=1); W=np.sum(v*(x@J.T),axis=1)
    A=.5+a*(pol['C1'](S)+W*W*wp(S)); B=a*(pol['C2'](S)+W*W*wpp(S)); H=2*a*W*wp(S); R=2*a*w(S); U=R*W
    sv=2*v; sx=-2*x; wv=x@J.T; wx=v@J
    out=lambda y,z: y[:,:,None]*z[:,None,:]
    p=A[:,None]*sv+U[:,None]*wv; lx=A[:,None]*sx+U[:,None]*wx
    M=2*A[:,None,None]*I+B[:,None,None]*out(sv,sv)+H[:,None,None]*(out(sv,wv)+out(wv,sv))+R[:,None,None]*out(wv,wv)
    C=B[:,None,None]*out(sv,sx)+H[:,None,None]*(out(sv,wx)+out(wv,sx))+R[:,None,None]*out(wv,wx)+U[:,None,None]*J
    L=.5*S+a*(pol['C'](S)+W*W*w(S))
    return p,lx,M,C,L,S

def simulate(N,A,seed,T,rtol,quad=96,sign=1,s0=.75):
    grid=np.arange(quad)/quad; k=2*np.pi; B=np.ones((quad,2*N+1)); Bx=np.zeros_like(B)
    for j in range(1,N+1):
        B[:,2*j-1]=np.sqrt(2)*np.cos(k*j*grid); B[:,2*j]=np.sqrt(2)*np.sin(k*j*grid)
        Bx[:,2*j-1]=-k*j*B[:,2*j]; Bx[:,2*j]=k*j*B[:,2*j-1]
    d=B.shape[1]; v0=np.sqrt(s0)
    f=.5+a*pol['C1'](s0); f2=a*pol['C2'](s0); K=np.array([2*f+4*s0*f2,2*f]); G=np.array([2*f,2*f-2*a*s0*w(s0)]); speeds=np.sqrt(G/K)
    q=np.zeros((d,2)); v=q.copy(); v[0,0]=v0
    q[1,0]=A/(k*np.sqrt(2)); v[2,0]=A*speeds[0]/np.sqrt(2)
    q[1,1]=A*seed/(k*np.sqrt(2)); v[2,1]=sign*A*seed*speeds[1]/np.sqrt(2)
    BB=np.einsum('ia,ic->aci',B,B).reshape(d*d,quad)/quad
    def fun(t,z):
        q,v=z.reshape(2,d,2); x=Bx@q; vl=B@v; vx=Bx@v
        p,lx,M,C,_,_=local(vl,x)
        MM=(BB@M.reshape(quad,4)).reshape(d,d,2,2).transpose(0,2,1,3).reshape(2*d,2*d)
        rhs=(Bx.T@lx-B.T@np.einsum('ibj,ij->ib',C,vx))/quad
        acc=np.linalg.solve(MM,rhs.ravel()).reshape(d,2)
        return np.stack((v,acc)).ravel()
    ts=np.linspace(0,T,401); sol=solve_ivp(fun,(0,T),np.stack((q,v)).ravel(),t_eval=ts,method='DOP853',rtol=rtol,atol=rtol*.02,max_step=.18/N)
    assert sol.success,sol.message
    data=[]
    for t,z in zip(ts,sol.y.T):
        q,v=z.reshape(2,d,2); x=Bx@q; vl=B@v; field=B@q; p,_,_,_,L,S=local(vl,x)
        E=float(np.mean(np.sum(vl*p,axis=1)-L)); P=np.mean(p,axis=0); charge=float(np.mean(field[:,0]*p[:,1]-field[:,1]*p[:,0])); norm=np.sum(vl**2+x**2,axis=1)
        e=.5*(K*np.sum(v[1:]**2,axis=0)+G*np.mean(x*x,axis=0)); theta=np.arctan2(v[0,1],v[0,0]);
        data.append(dict(t=float(t),E=E,P=P.tolist(),charge=charge,Bmax=float(max(norm)),Smin=float(min(S)),Smax=float(max(S)),e_phi=float(e[0]),e_chi=float(e[1]),fraction=float(e[1]/sum(e)),theta=float(theta),chi_max=float(np.max(abs(field[:,1])))))
    first=data[0]; last=data[-1]; return dict(N=N,A=A,seed=seed,S0=s0,T=T,rtol=rtol,quad=quad,sign=sign,speeds=speeds.tolist(),nfev=sol.nfev,max_B=max(r['Bmax'] for r in data),max_energy_abs_drift=max(abs(r['E']-first['E']) for r in data),max_P_drift=max(np.linalg.norm(np.array(r['P'])-first['P']) for r in data),max_charge_drift=max(abs(r['charge']-first['charge']) for r in data),max_fraction=max(r['fraction'] for r in data),max_theta=max(abs(r['theta']) for r in data),initial=first,final=last,curve=data)
if __name__=='__main__':
    T=float(sys.argv[1]) if len(sys.argv)>1 else 110
    cases=[(2,.03,0.,T,2e-9,96,1),(2,.03,.001,T,2e-9,96,1),(2,.06,.001,T,2e-9,96,1),(2,.06,.01,T,2e-9,96,-1),(3,.06,.001,T,2e-10,128,1)]
    results=[]
    for case in cases:
        start=time.monotonic(); r=simulate(*case); results.append(r); print({k:v for k,v in r.items() if k not in ('curve','initial','final')},'seconds',time.monotonic()-start,flush=True); Path(__file__).with_name('self_results.json').write_text(json.dumps(dict(status='FINITE_GALERKIN_SOURCE_FREE',model='GENESIS 0.13',runs=results),indent=2))
