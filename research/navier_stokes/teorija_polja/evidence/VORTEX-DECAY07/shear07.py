"""Independent Fourier evolution for the exact periodic shear class.
Per mode amplitudes are real coefficients of exp(i*k*x); the physical field uses the imaginary part.
"""
import numpy as np
from pathlib import Path
import json
def solve(ks,nu,M,h,T,save):
    ks=np.asarray(ks,dtype=float);k=ks[:,None];l=np.arange(-M,M+1)[None,:]
    d=l*l+k*k
    zero=np.zeros_like(d);u=zero.copy();u[:,M]=1.
    def rhs(v,t):
        b=zero.copy()
        b[:,:-1]+=v[:,1:];b[:,1:]-=v[:,:-1]
        return .5*np.exp(-nu*t)*k*b-nu*d*v
    out=[]
    assert abs(round(T/h)*h-T)<1e-10
    for i in range(round(T/h)+1):
        t=i*h
        a=rhs(u,t)
        if i%save==0:
            e=.25*(u*u);y=2*d*e
            out.append(dict(t=t,E=e.sum(axis=1).tolist(),Y=y.sum(axis=1).tolist(),
                       dY=(d*u*a).sum(axis=1).tolist(),edge=y[:,np.abs(l[0])>=.85*M].sum(axis=1).tolist()))
        if i==round(T/h):break
        b=rhs(u+.5*h*a,t+.5*h)
        c=rhs(u+.5*h*b,t+.5*h)
        r=rhs(u+h*c,t+h)
        u+=h/6*(a+2*b+2*c+r)
    return dict(ks=ks.tolist(),nu=nu,M=M,h=h,T=T,save=save,rows=out)
def combine(d,amps):
    w=np.array(amps)**2
    agg=[]
    for r in d['rows']:
        a=np.exp(-2*d['nu']*r['t'])
        agg.append(dict(t=r['t'],E=.25*a+w@r['E'],Y=.5*a+w@r['Y'],
                        dY=-d['nu']*a+w@r['dY'],edge=w@r['edge'],parts=(w*r['Y']).tolist()))
    return agg
def run(select=0):
    for ks,nu,M,h,T,save in [([1,6],.003,80,.005,9.,5),([1,7,49],1.e-5,320,.02,80.,5),([1,7,49],1.e-5,480,.01,80.,10),([1,7,49],1.e-5,640,.0025,80.,40),([1,7,49],1.e-5,960,.00125,80.,80)]:
        if select and M!=select:continue
        d=solve(ks,nu,M,h,T,save)
        Path(f'shear07-{M}.json').write_text(json.dumps(d,allow_nan=False)+'\n')
        print('shear',M,'completed')
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]) if len(sys.argv)>1 else 0)
