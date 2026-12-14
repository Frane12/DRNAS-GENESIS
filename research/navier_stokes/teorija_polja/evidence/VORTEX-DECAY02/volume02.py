"""Paired material probes, uniform phase labels. Derivatives from a five-point stencil."""
import sys,json
import numpy as np
from pathlib import Path
from lattice02 import Grid,cross,B,corners
from curvature02 import eta
def process(R,dt):
    r=np.hypot(1.,R)
    M,O,C,P,Q=r[:-4],r[1:-3],r[2:-2],r[3:-1],r[4:]
    v=(M-8*O+8*P-Q)/(12*dt)
    w=(-M+16*O-30*C+16*P-Q)/(12*dt**2)
    s=slice(round(.02/dt)-2,len(C)-(round(.02/dt)-2))
    rate=np.where(v>0,v*(w+eta*C**3)/(eta*C**4+2*v**2),v/C)
    cost=(v>0)*np.maximum(0.,w/C**2+eta*C)/(2*np.sqrt(2*eta))
    assert np.max(rate-cost)<1e-10
    F=(C**4+2*np.maximum(v,0.)**2/eta)**.25
    change=np.log(F[s][-1]/F[s][0]);err=np.abs(change-np.trapezoid(rate[s],dx=dt,axis=0))
    return np.trapezoid(cost[s],dx=dt,axis=0),err,change
def run(key,N):
    g=Grid(int(key.split('-')[1]))
    data=np.load(key+'.npz');a=data['v'];da=data['dv']
    dt=.005;seed=14122026
    phase=np.vstack([np.random.default_rng(seed).uniform(-np.pi,np.pi,size=(N,3)),corners*np.pi])
    def vel(v,y):return (-B@(v*g.w)@np.sin(g.L@y.T)).T
    def rho(v,y):return np.linalg.norm((cross(g.k,v)*g.w)@np.cos(g.L@y.T),axis=0)
    y=phase
    out=[]
    for i in range(76,165):
        if i%20==0:print(key,i,flush=True)
        out.append(rho(a[i],y))
        if i==164:break
        mid=(a[i]+a[i+1])/2+(dt/8)*(da[i]-da[i+1])
        k1=vel(a[i],y);k2=vel(mid,y+k1*(dt/2));k3=vel(mid,y+k2*(dt/2));k4=vel(a[i+1],y+k3*dt)
        y=y+dt/6*(k1+2*k2+2*k3+k4)
    R=np.array(out)
    ref=json.load(open(key+'.json'))['rows'][76:165]
    e=float(np.max(abs(R[:,N:]-np.array([r['rho']for r in ref]))))
    assert e<1e-7,e
    costs,err,change=process(R,dt)
    coarse,_,_=process(R[::2],2*dt)
    def report(x):
        return dict(zip(('median','p90','p99','max'),np.quantile(x,[.5,.9,.99,1]).tolist()))
    info=dict(key=key,count=N,seed=seed,t0=.38,interval=[.4,.8],h=1.,eta=eta,
       costs=report(costs[:N]),log_error=report(err[:N]),delta_stencil=report(abs(costs-coarse)[:N]),
       counts_above={str(k):int(sum(costs[:N]>k)) for k in (.1,.5,1,2,4,8)},
       center_cost=costs[N:].tolist(),center_rho_error=e,
       min_gap=float((costs-change)[:N].min()),finite_sample_only=True)
    print(info)
    np.save('cost-'+key+'.npy',costs[:N])
    Path('sample-'+key+'.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
