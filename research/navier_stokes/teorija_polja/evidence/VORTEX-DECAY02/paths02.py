"""Lagrangian particles close to center 4, integrated in physical coordinates."""
import itertools,sys,json
import numpy as np
from pathlib import Path
from lattice02 import Grid,B,cross,corners
def run(key):
    d=json.loads(Path(key+'.json').read_text())
    dt=d['dt'];g=Grid(d['n'])
    data=np.load(key+'.npz');a=data['v'];da=data['dv']
    # opposite offsets are equivalent by inversion. Track both to verify.
    unit=np.r_[np.eye(3),-np.eye(3),np.array(list(itertools.product([-1,1],repeat=3)))/np.sqrt(3)]
    y=np.vstack((np.zeros((1,3)),.005*unit,.02*unit,.05*unit))
    y0=y.copy()
    wt=g.pat[4]
    def vel(v,y):return -(v*wt@np.sin(g.k.T@y.T)).T
    def rho(v,y):return np.linalg.norm((cross(g.k,v)*wt)@np.cos(g.k.T@y.T),axis=0)
    out=[];maxsym=0
    for i in range(round(.5/dt),round(.8/dt)+1):
        t=i*dt
        r=rho(a[i],y)
        assert abs(r[0]-d['rows'][i]['rho'][4])<1e-10
        for z in r[1:].reshape(-1,len(unit)):
            maxsym=max(maxsym,np.max(abs(z[:3]-z[3:6])),np.max(abs(z[6:10]-z[13:9:-1])))
        out.append(dict(t=t,rho=r.tolist(),dist=np.linalg.norm(y,axis=1).tolist()))
        if i==round(.8/dt):break
        # Cubic Hermite velocity in time, exact Fourier evaluation in space.
        mid=(a[i]+a[i+1])/2+(dt/8)*(da[i]-da[i+1])
        k1=vel(a[i],y);k2=vel(mid,y+k1*(dt/2));k3=vel(mid,y+k2*(dt/2));k4=vel(a[i+1],y+k3*dt)
        y+=dt/6*(k1+2*k2+2*k3+k4)
    assert maxsym<1e-8
    R=np.array([r['rho'] for r in out])
    groups=[]
    for i,radius in enumerate([.005,.02,.05]):
        block=R[:,1+14*i:15+14*i]
        ratio=block[round(.18/dt)]/block[0]
        groups.append(dict(radius=radius,min_ratio=float(ratio.min()),max_ratio=float(ratio.max()),
            increased=int((ratio>1).sum()),peak_times=[out[ix]['t'] for ix in block.argmax(axis=0)]))
    print(key,groups,flush=True)
    Path('traces-'+key+'.json').write_text(json.dumps(dict(n=g.n,dt=dt,max_symmetry_error=float(maxsym),
          initial=y0.tolist(),final=y.tolist(),groups=groups,series=out),allow_nan=False)+'\n')
if __name__=='__main__':run(sys.argv[1])
