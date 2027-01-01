from slabs import S,ceil,root
import json,sys,subprocess,os
from pathlib import Path
from itertools import product
from functools import lru_cache

def units(den):
    # Choose a coarser enclosure grid at very large amplitudes.
    return 10**(10 if den>=6 else 8 if den>=3 else 5)

@lru_cache(None)
def represented(top):
    return {i*i+j*j+k*k for i,j,k in product(range(12),repeat=3)
            if 0<i*i+j*j+k*k<top}

def load(path):
    with open(path+'.jsonl') as f:
        meta=json.loads(next(f));rows=[json.loads(line) for line in f]
    assert meta['den']>=1 and meta['A']==f"1/{meta['den']}" and meta['scale']==S and len(rows)==meta['N']*meta['T']
    return meta,rows
def prepare(path,exe="./gram"):
    meta,rows=load(path)
    U=units(meta["den"])
    errors=[];tops=[]
    with open(path+'.in','w') as f:
        print(len(rows),file=f)
        for V,R,X,end,mid,rads in rows:
            top=min(144,max(25,ceil((sum(V.values())*1000)**2,(72*S)**2)))
            tops.append(top)
            print(top,len(meta['dirs']),file=f)
            err=0
            for d,p,idx in meta['dirs']:
                a=[];s=0
                for i in idx:
                    c=mid[abs(i)-1]*(1 if i>0 else -1)
                    x=(c*U+S//2)//S
                    a.append(x)
                    s+=(rads[abs(i)-1]+abs(c-x*(S//U)))**2
                print(*p,*a,file=f)
                err+=2*root(s)
            errors.append(err)
    with open(path+'.in') as f,open(path+'.out','w') as g:
        subprocess.run([exe],stdin=f,stdout=g,check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
    with open(path+'.out') as f,open(path+'.gram','w') as g:
        for i,line in enumerate(f):
            ints=list(map(int,line.split()))
            assert len(ints)==2*tops[i]
            assert {n for n,b in enumerate(ints[::2]) if b>=0}==represented(tops[i])
            assert all(a<=b for a,b in zip(ints[::2],ints[1::2]))
            print(json.dumps([errors[i],ints[::2],ints[1::2]]),file=g)
        assert i+1==len(rows)
    for ext in ('.in','.out'):
        Path(path+ext).unlink()
if __name__=='__main__':prepare(sys.argv[1])
