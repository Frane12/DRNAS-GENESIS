"""Low-memory mapped storage must equal already validated full signed implementation."""
from pathlib import Path
import tempfile,numpy as np
from scipy import fft
from archive_signed_sources import run as baseline
from archive_signed_sources_large import run as large
def main():
    with tempfile.TemporaryDirectory() as work:
        n=16;k=fft.fftfreq(n,1/n).round();kk=np.array(np.broadcast_arrays(k[:,None,None],k[None,:,None],k[None,None,:]));q=np.sum(kk*kk,axis=0)
        f=fft.fftn(np.random.default_rng(42).standard_normal((3,n,n,n)),axes=(-3,-2,-1),norm='forward')*(q<=16)
        f-=kk*np.sum(kk*f,axis=0)*np.divide(1,q,out=np.zeros_like(q),where=q>0)
        # Nonzero clipped portions as additional storage/sign regression.
        f*=50
        p=Path(work)/'fixture.npz';np.savez(p,u=f,n=n,cut=4,nu=.01,t=0.)
        a=baseline(p,work,strain_centroid=True);b=large(p,work,strain_centroid=True)
        for key,value in a.items():
            if isinstance(value,(int,float)) and isinstance(b.get(key),(int,float)):
                assert abs(value-b[key])<1e-8*max(1.,abs(value)),(key,value,b[key])
        print('PASS mapped large-field source equals validated baseline for all numeric outputs')
if __name__=='__main__':main()
