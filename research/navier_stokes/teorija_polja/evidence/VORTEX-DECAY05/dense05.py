"""Independent check of the boundary contribution by a triangular coarea kernel."""
from signed05 import Grid, dot, cross
from scipy import fft
import numpy as np
from pathlib import Path
import json,sys
def run():
    g=Grid(256);a=np.load('lat-256-0.005.npz')['v']
    ref=json.loads(Path('signed05-256-1.json').read_text())['rows']
    out=[]
    for n in (int(sys.argv[1]),):
        def inv(b,odd=False):
            i,j,k=g.L.T
            # Interleaved phase grids. Peak memory stays below a dense 512^3 FFT.
            for off in np.ndindex(n//128,n//128,n//128):
                phase=np.exp((2j*np.pi/n)*(g.L@off))
                f=np.zeros((3,128,128,65),complex)
                f[:,i,j,k]=((1j*b) if odd else b)*phase
                yield fft.irfftn(f,axes=(1,2,3),norm='forward',overwrite_x=True,workers=1)
        for t in (136,130,140):
            v=ref[t]['k']['20'];h=v['h'];m=h-20
            w=-cross(g.k,a[t]);sel=[];samples=[]
            for sample in inv(w):
                idx=np.flatnonzero(dot(sample,sample)>400)
                sel.append(idx)
                samples.append(sample.reshape(3,-1)[:,idx])
            om=np.concatenate(samples,axis=1)
            def sparse(b,odd=False):
                return np.concatenate([ff.reshape(3,-1)[:,ii] for ff,ii in zip(inv(b,odd),sel)],axis=1)
            r=np.sqrt(dot(om,om))
            grad_sq=np.zeros_like(r);total=np.zeros_like(r)
            for k in g.k:
                b=sparse(k*w,True)
                grad_sq+=(dot(om,b)/r)**2
                total+=dot(b,b)
            neg_lap=dot(om,sparse(g.x*w))/r-(total-grad_sq)/r
            scale=g.nu*m/n**3
            sharp=scale*neg_lap[r>h].sum()
            data=dict(grid=n,t=t*.005,H=h,base=v['Ledge'],sharp=sharp,
                      base_rel=sharp/v['Ledge']-1,windows=[])
            for frac in (.4,.2,.1):
                d=m*frac
                z=(r-h)/d
                q=scale/d*(np.maximum(1.-abs(z),0.)*grad_sq).sum()
                kernel=np.maximum(1.-abs(z),0.)/(d*n**3)
                vol=float((r>h).sum()/n**3)
                c=(36*np.pi)**(1/3)
                j0=max(0.,c*vol**(2/3)-6*vol,c*(1-vol)**(2/3)-6*(1-vol))/(2*np.pi)
                I=kernel.sum()
                J=(kernel*np.sqrt(grad_sq)).sum()
                Q=(kernel*grad_sq).sum()
                area=(J/j0)**2
                contact=2*vol/(m*I)
                uneven=Q*I/J**2
                assert abs(area*contact*uneven-Q/(j0**2*m/(2*vol)))<1.e-7
                smooth=np.where(z>0,1.,0.)-np.where(z>0,.5,-.5)*np.maximum(1-abs(z),0.)**2
                alt=scale*(neg_lap*smooth).sum()
                data['windows'].append(dict(vol=vol,area=area,contact=contact,uneven=uneven,J=J,I=I,Q=Q,frac=frac,coarea=q,by_parts=alt,smooth_rel=q/alt-1,sharp_rel=q/sharp-1))
            print(n,t,data['windows'][1],flush=True)
            out.append(data)
    Path(f'dense05-{n}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
