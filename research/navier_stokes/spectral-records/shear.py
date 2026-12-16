"""Reproduce the exact-inviscid and viscous periodic shear tests."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.integrate import solve_ivp,simpson
from scipy.optimize import minimize_scalar

D=Path(__file__).parent/'data'
def write(name,rows):
    with (D/(name+'.csv')).open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def best(k,d,e=.25):
    # k strictly increasing. Test both endpoints of every linear piece.
    tail=lambda v: np.r_[np.cumsum(v[::-1])[::-1],0.]
    F=tail(d)
    if e==0:
        q=k*F[:-1]; return k[q.argmax()],q.max()
    K=np.unique(np.r_[k,k/(1+e)])
    i=np.searchsorted(k,K,side='right')
    j=np.searchsorted(k,(1+e)*K,side='right')
    G=tail(d*k)
    q=K*F[j]+(G[i]-G[j]-K*(F[i]-F[j]))/e
    z=K[q.argmax()]
    assert abs(z*np.dot(d,np.clip((k/z-1)/e,0,1))-q.max())<2e-8
    return z,q.max()

def inviscid():
    rows=[]
    for n in range(21):
        a,b=2*np.sqrt(2.**np.arange(n,n+2)-1.)
        j=np.arange(int(b+25*(1+b)**(1/3)+35))
        k=np.sqrt(1.+j*j)
        def spectrum(s):
            E=jv(j,s)**2/2; E[0]/=2;E[0]+=.25
            assert abs(E.sum()-.5)<2e-10
            assert abs(2*(E@k**2)/(1+s*s/4)-1)<2e-10
            assert abs(2*(E@k**4)/(1+.75*s*s+3*s**4/16)-1)<2e-10
            return E
        d=spectrum(b)-spectrum(a)
        for e in [0,.125,.25,.5,1.]:
            z,g=best(k,d,e)
            rows.append(dict(n=n,width=e,start=a,stop=b,K=z,M=g,M_scaled=g/2**(n/2),K_scaled=z/2**(n/2)))
    write('euler',rows)
    def integ(x):
        y=np.clip(x,0,1)
        return (y*np.arccos(y)-np.sqrt(1-y*y))*2/np.pi
    def objective(z):
        f=lambda t: 4*t*(integ(1.25*z/t)-integ(z/t))
        return .25*(f(np.sqrt(8))-f(2))
    peak=minimize_scalar(lambda z:-objective(z),bounds=(1.25,2.4),method='bounded')
    print('Candidate limiting maximum and location',-peak.fun,peak.x)
    print('Last 1/4-width tests',[(r['n'],r['M_scaled']) for r in rows if r['width']==.25][-5:])

def viscous(mu,N,step):
    j=np.arange(-N,N+1)
    k2=1.+j*j;k=np.sqrt(k2)
    def rhs(t,c):
        return .5*np.exp(-mu*t)*(np.r_[c[1:],0]-np.r_[0,c[:-1]])-mu*k2*c
    def event(n):
        def hit(t,c):
            return .5*(np.exp(-2*mu*t)+k2@(c*c))-2.**n
        hit.direction=1
        return hit
    sol=solve_ivp(rhs,[0.,24.],(j==0)*1.,events=[event(n) for n in range(1,10)],
                  rtol=2e-11,atol=2e-13,method='DOP853',dense_output=True,max_step=step)
    assert sol.success
    times=[0.]+[ts[0] for ts in sol.t_events if len(ts)]
    result=[]
    for n,(a,b) in enumerate(zip(times,times[1:])):
        t=np.linspace(a,b,513); c=sol.sol(t); f=np.exp(-mu*t)
        E=.25*c*c; E[N]+=.25*f*f
        d=E[:,-1]-E[:,0]
        K,M=best(k[N:],np.r_[d[N],d[N+1:]+d[:N][::-1]])
        m=np.clip(4*(k/K-1),0,1)
        def flux(band):
            v=c*band[:,None]
            return .25*f*band[N]*((m[:-1]-m[1:])@(v[:-1]*v[1:]))
        J=flux(np.ones_like(k)); H=2*mu*((k2*m)@E)
        B=flux((k>=.8*K)&(k<=1.3*K))
        wide=flux((k>=.5*K)&(k<=2*K))
        w=np.exp(-2*mu*K*K*(b-t))
        I=lambda g: K*simpson(g,x=t)
        err=I(J)-I(H)-M
        err2=I((J-H+2*mu*K*K*(m@E))*w)-K*(m@(E[:,-1]-w[0]*E[:,0]))
        assert max(abs(err),abs(err2))<5e-8
        result.append(dict(mu=mu,N=N,max_step=step,n=n,start=a,stop=b,K=K,M=M,
                           J=I(J),loss=I(H),A=I(J*w),A_band=I(B*w),A_wide=I(wide*w),
                           err=err,weighted_err=err2,edge_max=np.max(abs(c[0]))))
    return result
if __name__=='__main__':
    inviscid()
    allrows=[]
    for mu in [0.,1e-6,1e-5,1e-4,.001,.0025,.005,.01,.02,.05]:
        for N,h in [(40,.12),(64,.06),(96,.03)]:
            v=viscous(mu,N,h)
            allrows+=v
        print(mu,len(v),[round(x['M'],5) for x in v],flush=True)
    write('viscous',allrows)
