"""Check difficult sampled particle histories by direct Fourier summation and half steps."""
import json
from pathlib import Path
import numpy as np
from material04 import Fields,B,cross

F=Fields(256,128,10)
def value(tick):
    i,r=divmod(tick,4)
    if r==0:return F.a[i]
    z=r/4
    s=z*z*(3-2*z)
    return (1-s)*F.a[i]+s*F.a[i+1]+(.005*z*(1-z))*((1-z)*F.d[i]-z*F.d[i+1])
def move(x,t,sign):
    h=.0025*sign
    def vel(t,x):return F.direct(value(t),x,True)@B.T
    a=vel(t,x)
    b=vel(t+sign,x+.5*h*a)
    c=vel(t+sign,x+.5*h*b)
    d=vel(t+2*sign,x+h*c)
    return x+(h/6)*(a+2*b+2*c+d)
def test(start,stop,sign):
    f=np.load(f'trace-256-128-10-{start}.npz')
    r=f['R'];a=f['x0']
    key=r[:101] if start==136 else r[100:]
    worst=np.argsort(key.max(axis=0))[-12:]
    others=np.random.default_rng(1404).choice(np.setdiff1d(np.arange(len(a)),worst),12,replace=False)
    idx=np.r_[worst,others]
    x0=a[idx];x=x0.copy()
    error=0.;peak=0.
    for t in range(4*start,4*stop+sign,2*sign):
        rho=np.linalg.norm(F.direct(-cross(F.g.k,value(t)),x,False),axis=1)
        if t%4==0:error=max(error,float(abs(rho-r[t//4,idx]).max()))
        if (t-400)*sign>=0:peak=max(peak,float(rho.max()))
        if t!=4*stop:x=move(x,t,sign)
    for t in range(4*stop,4*start,-2*sign):x=move(x,t,-sign)
    rev=float(abs(np.angle(np.exp(1j*(x-x0)))).max())
    result=dict(start=start*.005,stop=stop*.005,dt_particle=.0025,indices=idx.tolist(),
                max_error_rho_shared_times=error,other_interval_peak=peak,max_round_trip_phase_error=rev)
    print(result,flush=True)
    assert peak<19 and error<1e-3 and rev<1e-5
    return result
out=[test(136,0,-1),test(52,160,1)]
Path('refine04.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
