"""Viscous perturbations of the large-index shears, in s=b*t units."""
import numpy as np
from scipy.integrate import solve_ivp,simpson
from shear import best,write

def run(n,d,N,step):
    m=2.**n
    b=np.sqrt(2/m-1/m**2)
    j=np.arange(-N,N+1)
    k2=j*j+m**-2
    k=np.sqrt(k2)
    def rhs(s,c):
        return .5*np.exp(-d*s)*(np.r_[c[1:],0]-np.r_[0,c[:-1]])-d*k2*c
    def mark(value):
        def event(s,c):
            return .5*(b*b*np.exp(-2*d*s)+k2@(c*c))-value
        event.direction=1
        return event
    r=solve_ivp(rhs,[0,6],(j==0)*1.,events=[mark(1),mark(2)],method='DOP853',
        dense_output=True,max_step=step,rtol=2e-11,atol=2e-13)
    assert r.success
    row=dict(n=n,d=d,mu=d*b/m**2,N=N,step=step,complete=int(bool(r.t_events[1].size)))
    if not row['complete']:
        row.update({name:'' for name in ('start','stop','K','M','J','D','A','band','narrow','error','weighted_error')})
        return row
    a,z=[s[0] for s in r.t_events]
    s=np.linspace(a,z,513)
    c=r.sol(s)
    f=np.exp(-d*s)
    E=.25*c*c
    diff=E[:,-1]-E[:,0]
    q=np.r_[k[N],1.,k[N+1:]]
    delta=np.r_[diff[N],b*b*(f[-1]**2-f[0]**2)/4,diff[N+1:]+diff[:N][::-1]]
    K,M=best(q,delta)
    mask=np.clip((k/K-1)*4,0,1)
    sh=np.clip((1/K-1)*4,0,1)*b*b*f*f/4
    def flux(h):
        active=(k>=K/h)&(k<=K*h)
        v=c*active[:,None]
        return .25*f*((mask[:-1]-mask[1:])@(v[:-1]*v[1:])) if K/h<=1<=K*h else np.zeros_like(s)
    I=lambda v: K*simpson(v,x=s)
    F=flux(np.inf)
    D=2*d*((mask*k2)@E+sh)
    w=np.exp(-2*d*K*K*(z-s))
    P=mask@E+sh
    e1=I(F-D)-M
    e2=I((F-D+2*d*K*K*P)*w)-K*(P[-1]-w[0]*P[0])
    assert max(abs(e1),abs(e2))<1e-8
    row.update(start=a,stop=z,K=K,M=M,J=I(F),D=I(D),A=I(w*F),band=I(w*flux(2.)),
               narrow=I(w*flux(1.3)),error=e1,weighted_error=e2)
    return row
if __name__=='__main__':
    rows=[run(n,d,N,step) for n in (2,4,8,12,16,24,32) for d in (0.,.0001,.001,.005,.01,.025,.05,.1)
          for N,step in ((18,.04),(36,.02))]
    write('late_viscous',rows)
    for r in rows:
        if r['n']==8 and r['N']==36:print(r)
