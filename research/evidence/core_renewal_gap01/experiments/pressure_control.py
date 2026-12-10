"""Reproduce the four-mode PRESSURE-WEIGHTED01 field on two independent grids."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy import fft
from budget import budget


def check():
    modes=[((1,0,0),(0,0,-1)),((0,1,0),(2,0,1)),((1,1,0),(2,-2,1)),((0,0,1),(2,1,0))]
    result={}
    for n in (24,32):
        xyz=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
        u=np.zeros((3,n,n,n))
        for k,v in modes:
            assert np.dot(k,v)==0
            wave=2*np.sin(sum(i*x for i,x in zip(k,xyz)))
            u+=np.array(v)[:,None,None,None]*wave
        r=budget(fft.rfftn(u,axes=(-3,-2,-1)),.04)
        out=dict(Z=r['Z'],Q=r['Q'],W=r['W'],pressure_term=-r['P'],Zdot=r['W']-.04*r['Q'])
        assert np.allclose(list(out.values()),[29.,94.,4.,-128/5,6/25],atol=1.e-10)
        result[str(n)]=out
    return result


if __name__=='__main__':
    Path(sys.argv[1]).write_text(json.dumps(check(),indent=2)+'\n')
