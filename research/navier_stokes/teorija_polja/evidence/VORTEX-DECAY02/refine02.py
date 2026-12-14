"""Refine only the Lagrangian interpolation and integration for selected labels. NS step remains 0.005."""
import json,sys
import numpy as np
from pathlib import Path
from lattice02 import Grid,cross,B
from volume02 import process
def run(n):
    key=f'lat-{n}-0.005'
    mask=np.maximum(*[np.load(f'cost-lat-{r}-0.005.npy') for r in (128,160)])>2
    ids=np.flatnonzero(mask);g=Grid(n)
    y=np.random.default_rng(14122026).uniform(-np.pi,np.pi,size=(512,3))[mask]
    data=np.load(key+'.npz');a=data['v'];da=data['dv'];dt=.005
    def vel(v,y):return (-B@(v*g.w)@np.sin(g.L@y.T)).T
    def rho(v,y):return np.linalg.norm((cross(g.k,v)*g.w)@np.cos(g.L@y.T),axis=0)
    def val(i,z):
        return a[i]*(1-3*z**2+2*z**3)+a[i+1]*(3*z**2-2*z**3)+dt*z*(1-z)*((1-z)*da[i]-z*da[i+1])
    out=[]
    for i in range(76,164):
        for j in range(4):
            u=val(i,j/4);mid=val(i,(j+.5)/4);p=val(i,(j+1)/4)
            out.append(rho(u,y))
            k1=vel(u,y);k2=vel(mid,y+k1*(dt/8));k3=vel(mid,y+k2*(dt/8));k4=vel(p,y+k3*dt/4)
            y=y+dt/24*(k1+2*k2+2*k3+k4)
    out.append(rho(a[164],y));R=np.array(out)
    bv=np.load('cost-'+key+'.npy')[mask]
    summary=[dict(dt=dt,above4=int((bv>4).sum()),above8=int((bv>8).sum()),peak=float(bv.max()))]
    vals=[bv]
    for stride in (2,1):
        h=dt*stride/4
        b,err,change=process(R[::stride],h)
        summary.append(dict(dt=h,above4=int((b>4).sum()),above8=int((b>8).sum()),peak=float(b.max()),
            max_log_error=float(max(err)),max_change=float(max(abs(b-vals[-1])))))
        vals.append(b)
    print(n,len(ids),summary)
    Path('fine-'+key+'.json').write_text(json.dumps(dict(selected=ids.tolist(),summary=summary,
             B=np.stack(vals,axis=1).tolist()),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]))
