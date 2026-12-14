"""Independent check of the boundary contribution by a triangular coarea kernel."""
from signed05 import Grid, dot, cross
from scipy import fft
import numpy as np
from pathlib import Path
import json
def run():
    g=Grid(256);a=np.load('lat-256-0.005.npz')['v']
    ref=json.loads(Path('signed05-256-1.json').read_text())['rows']
    out=[]
    for n in (192,256):
        def inv(b,odd=False):
            f=np.zeros((3,n,n,n//2+1),complex)
            i,j,k=g.L.T
            f[:,i,j,k]=1j*b if odd else b
            return fft.irfftn(f,axes=(1,2,3),norm='forward',overwrite_x=True,workers=1)
        for t in (52,60,130,136,140):
            v=ref[t]['k']['20'];h=v['h'];m=h-20
            w=-cross(g.k,a[t]);om=inv(w)
            sel=np.flatnonzero(dot(om,om)>400)
            om=om.reshape(3,-1)[:,sel]
            r=np.sqrt(dot(om,om))
            grad_sq=np.zeros_like(r);total=np.zeros_like(r)
            for k in g.k:
                b=inv(k*w,True).reshape(3,-1)[:,sel]
                grad_sq+=(dot(om,b)/r)**2
                total+=dot(b,b)
            neg_lap=dot(om,inv(g.x*w).reshape(3,-1)[:,sel])/r-(total-grad_sq)/r
            scale=g.nu*m/n**3
            sharp=scale*neg_lap[r>h].sum()
            data=dict(grid=n,t=t*.005,H=h,base=v['Ledge'],sharp=sharp,
                      base_rel=sharp/v['Ledge']-1,windows=[])
            for frac in (.4,.2,.1):
                d=m*frac
                z=(r-h)/d
                q=scale/d*(np.maximum(1.-abs(z),0.)*grad_sq).sum()
                smooth=np.where(z>0,1.,0.)-np.where(z>0,.5,-.5)*np.maximum(1-abs(z),0.)**2
                alt=scale*(neg_lap*smooth).sum()
                data['windows'].append(dict(frac=frac,coarea=q,by_parts=alt,smooth_rel=q/alt-1,sharp_rel=q/sharp-1))
            print(n,t,round(data['base_rel'],5),[(round(i['smooth_rel'],5),round(i['sharp_rel'],5)) for i in data['windows']],flush=True)
            out.append(data)
    Path('edge05.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
