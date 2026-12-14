"""Forward/reverse particle histories on NS03 original, from stored velocity coefficients."""
import ctypes,sys,json
from pathlib import Path
import numpy as np
from scipy import fft
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY02'))
from lattice02 import Grid,B,cross
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
fun=ctypes.CDLL(str(Path('interp04.so').resolve())).sample
fun.argtypes=[arr,ctypes.c_int,arr,ctypes.c_int,arr,ctypes.c_int];fun.restype=None
class Fields:
    def __init__(self,n,m,degree):
        self.g=Grid(n);self.m=m;self.deg=degree
        d=np.load(f'lat-{n}-0.005.npz')
        self.a=d['v'];self.d=d['dv'];self.dt=.005
    def grid(self,v,m=None,odd=True):
        m=m or self.m
        assert m>2*np.max(abs(self.g.L))
        f=np.zeros((3,m,m,m//2+1),complex)
        i,j,k=self.g.L.T
        f[:,i,j,k]=1j*v if odd else v
        return np.ascontiguousarray(fft.irfftn(f,axes=(1,2,3),norm='forward',overwrite_x=True,workers=1))
    def sample(self,u,x):
        z=np.empty_like(x,order='C')
        fun(u,u.shape[1],np.ascontiguousarray(x),len(x),z,self.deg)
        return z
    def direct(self,v,x,odd):
        g=self.g
        return ((v*g.w)@(-np.sin(g.L@x.T) if odd else np.cos(g.L@x.T))).T
    def start(self,it,m,cap):
        f=self.grid(-cross(self.g.k,self.a[it]),m,False)
        r2=np.einsum('i...,i...->...',f,f)
        idx=np.flatnonzero(r2>400)
        total=len(idx)
        if cap and len(idx)>cap:idx=np.random.default_rng(1404).choice(idx,size=cap,replace=False)
        x=np.column_stack(np.unravel_index(idx,r2.shape))*(2*np.pi/m)
        return x,total
    def advance(self,x,i,j,u):
        h=(j-i)*self.dt
        mid=self.grid(.5*(self.a[i]+self.a[j])+(h/8)*(self.d[i]-self.d[j]))
        k1=self.sample(u,x)@B.T
        k2=self.sample(mid,x+.5*h*k1)@B.T
        k3=self.sample(mid,x+.5*h*k2)@B.T
        del mid
        end=self.grid(self.a[j]);k4=self.sample(end,x+h*k3)@B.T
        return x+(h/6)*(k1+2*k2+2*k3+k4),end
def trace(F,start,m,cap,lo,hi):
    x0,total=F.start(start,m,cap)
    T=np.arange(lo,hi+1)*F.dt
    R=np.zeros((len(T),len(x0)))
    checks=[]
    for end,step in [(lo,-1),(hi,1)]:
        x=x0.copy();u=F.grid(F.a[start])
        for i in range(start,end+step,step):
            w=-cross(F.g.k,F.a[i])
            om=F.sample(F.grid(w,odd=False),x)
            R[i-lo]=np.linalg.norm(om,axis=1)
            if i in (0,20,52,80,100,120,136,150,160):
                q=x[np.linspace(0,len(x)-1,12,dtype=int)]
                checks.append([i,float(abs(F.sample(u,q)-F.direct(F.a[i],q,True)).max()),
                       float(abs(F.sample(F.grid(w,odd=False),q)-F.direct(w,q,False)).max())])
            if i==end:break
            x,u=F.advance(x,i,i+step,u)
    def report(r):
        return dict(zip(('min','p10','median','p90','max'),np.quantile(r,[0,.1,.5,.9,1]).tolist()))
    def block(a,b):
        sel=(T>=a-1e-10)&(T<=b+1e-10)
        values=R[sel];dur=np.trapezoid((values>20).astype(float),T[sel],axis=0)
        return dict(peak=report(values.max(axis=0)),any20=int((values.max(axis=0)>20).sum()),any18=int((values.max(axis=0)>18).sum()),
                    residence20=report(dur))
    out=dict(selected_time=start*F.dt,grid=m,candidates=total,n=len(x0),check=np.max(checks,axis=0)[1:].tolist(),
             early=block(0,.5),late=block(.5,.8),at={str(i):dict(rho=report(R[i-lo]),count20=int((R[i-lo]>20).sum())) for i in (0,52,80,100,120,136,160) if lo<=i<=hi})
    return out,dict(T=T,R=R,x0=x0)
def run(n,m,deg,k):
    assert deg in (8,10)
    F=Fields(n,m,deg)
    res=dict(n=n,m=m,degree=deg,k=k,sets=[])
    for i,source,cap,lo,hi in [(136,k,None,0,160),(52,96,8192,0,160)]:
        s,a=trace(F,i,source,cap,lo,hi);res['sets'].append(s)
        print(n,m,i,json.dumps(s),flush=True)
        np.savez(f'trace-{n}-{m}-{deg}-{i}.npz',**a)
    Path(f'material-{n}-{m}-{deg}.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
