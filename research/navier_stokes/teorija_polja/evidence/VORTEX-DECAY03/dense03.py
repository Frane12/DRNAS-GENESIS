"""Spatial refinement of the same instantaneous vorticity polynomial in phase coordinates."""
import sys,json
from pathlib import Path
import numpy as np
from scipy import fft
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY02'))
from lattice02 import Grid,cross
def sample(g,v,m):
    L=g.L
    a,b,c=abs(L).max(axis=0)
    assert m>2*max(a,b,c)
    om=-cross(g.k,v)
    F=np.zeros((3,m,2*b+1,c+1),complex)
    F[:,L[:,0],L[:,1]+b,L[:,2]]=om
    F=fft.ifft(F,axis=1,norm='forward',overwrite_x=True)
    hh=np.array([12,16,18,19,20,21,22])
    N=m**3;counts=np.zeros(len(hh),dtype=np.int64)
    peak=0.;Y=0.;above=0.
    for i in range(0,m,8):
        d=F[:,i:i+8]
        z=np.zeros((3,d.shape[1],m,c+1),complex)
        z[:,:,np.arange(-b,b+1),:]=d
        w=fft.irfftn(z,s=(m,m),axes=(2,3),norm='forward',workers=1)
        vals=np.einsum('i...,i...->...',w,w)
        peak=max(peak,float(vals.max())**.5)
        Y+=float(vals.sum());above+=float(vals[vals>400].sum())
        counts+=np.array([(vals>h*h).sum() for h in hh])
    err=abs(Y/N-((om**2)@g.w).sum())
    assert err<1e-8,err
    return dict(m=m,peak=peak,V=dict(zip(map(str,hh),(counts/N).tolist())),Y=Y/N,enstrophy_fraction20=above/Y,mass_error=err)
def run(n,m,times):
    key=f'lat-{n}-0.005'
    data=np.load(key+'.npz');a=data['v'];g=Grid(n)
    out={}
    for t in times:
        ans=sample(g,a[round(t/.005)],m)
        print(n,m,t,ans['peak'],ans['V']['20'],flush=True)
        out[str(t)]=ans
    Path(f'dense-{n}-{m}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),list(map(float,sys.argv[3:])))
