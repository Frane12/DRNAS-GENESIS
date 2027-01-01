"""Compare all numeric leaves of two saved diagnostic frames (same snapshot).
Usage: python test_handover_lowmem_compare.py reference_dir candidate_dir 010 020
"""
import argparse,gzip,json
from pathlib import Path
import numpy as np

def compare(a,b):
    errs=[]
    def walk(x,y,path=''):
        if isinstance(x,dict):
            assert set(x)==set(y),path
            for k in x:
                if k!='observer':walk(x[k],y[k],path+'/'+k)
        elif isinstance(x,(int,float,list)):
            ax=np.asarray(x);ay=np.asarray(y)
            if np.issubdtype(ax.dtype,np.number):
                assert ax.shape==ay.shape,path
                e=float(np.max(abs(ax-ay))) if ax.size else 0.
                scale=float(np.max(abs(ax))) if ax.size else 0.
                errs.append((e,e/(1+scale),path))
            else:assert x==y,path
        else:assert x==y,path
    walk(a,b)
    e=max(z[0] for z in errs);r=max(z[1] for z in errs)
    assert r<1e-10,(e,r)
    return {'abs_max':e,'relative_max':r,'numeric_leaves':len(errs)}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('candidate',type=Path);p.add_argument('nodes',nargs='+');a=p.parse_args()
    for i in a.nodes:
        load=lambda f:json.load(gzip.open(f/(i+'.json.gz'),'rt'))
        print(i,compare(load(a.reference),load(a.candidate)))
