"""Opposite signs of the unobserved interaction on two unforced 3D initial data."""
import json
import numpy as np
from align import MAC, full_spectrum, ip


def check(n):
    grid=MAC(n,.004)
    q=(np.arange(n)+0.5)*grid.h
    z,y,x=np.meshgrid(q,q,q,indexing="ij")
    u=np.stack([np.cos(3*y),np.sin(3*z),np.sin(x-2*y)+np.cos(x+y)])
    assert np.max(abs(grid.project(u)-u))<1e-12
    a=full_spectrum(u)
    assert np.max(abs(a[:,0,1,0]))<1e-13
    def flux(v):
        N=grid.advect(v,v)
        assert abs(ip(v,N))<1e-13
        s=full_spectrum(v)[:,0,[1,-1],1]
        f=full_spectrum(N)[:,0,[1,-1],1]
        return 2*np.vdot(s,f).real
    expected=-np.sin(grid.h)/(4*grid.h)
    values=[flux(u),flux(-u)]
    np.testing.assert_allclose(values,[expected,-expected],rtol=0,atol=1e-13)
    return dict(n=n,expected=expected,flux_u=values[0],flux_negative_u=values[1])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps([check(n) for n in (32,64)],indent=2,allow_nan=False))
