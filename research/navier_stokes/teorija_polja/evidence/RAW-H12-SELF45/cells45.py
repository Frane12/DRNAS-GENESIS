"""Identical 3200-mode support activated at cell 1 or 21. Segments carry hashed endpoints."""
from pathlib import Path
import sys
ROOT45=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT45.parent/'RAW-H12-BLOCK43'))
from lap44 import *
parts={'a':('early',1,13),'b':('early',14,26),'c':('early',27,39),'d':('early',40,52),'e':('late',42,52)}
def digest(v):
    return hashlib.sha256(json.dumps(sorted(v.items()),separators=(',',':')).encode()).hexdigest()

def active(key,j):
    assert key in ('early','late')
    return BASIS if key=='late' and j<=20 else modes('deep')[1]

def generate(key,first,last):
    v=field;used=None
    for j in range(1,last+1):
        s=active(key,j)
        assert set(v)<=s
        if j<first:
            if used!=s:step=Cubic(s);used=s
            _,v=step.cell(v)
            continue
        p,raw,end=prev.polynomial(v,s,h,nu)
        assert p[0]==v and all(set(w)<=s for w in p)
        fa=prev.resbox(p,raw,h,nu)
        z,u=record(p,fa,s)
        rates=dict(zmax=[interval(slice_poly(u['dz'],i,16))[1] for i in range(16)],M=u['M'],dual=u['dual'])
        yield dict(j=j,start=digest(v),end=digest(end),cell=z,lap=lap(p),rates=rates,
                   stats=[poly_stats(p),end_stats(end)])
        v=end
def main(name):
    import fast
    controls();prev.controls(case);fast.enable()
    key,first,last=parts[name];rows=[]
    for r in generate(key,first,last):
        print('H12_CELL',key,r['j'],float(r['cell']['r1']),r['cell']['outputs'],flush=True)
        rows.append(r)
    obj=dict(key=key,case=case,h=h,support=sorted(modes('deep')[1]),rows=rows)
    raw=(json.dumps(obj,default=str,sort_keys=True,separators=(',',':'))+'\n').encode()
    (ROOT45/(name+'.json.out')).write_bytes(raw)
    print('H12_ROWS',name,hashlib.sha256(raw).hexdigest(),len(rows),flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    main(sys.argv[1])
