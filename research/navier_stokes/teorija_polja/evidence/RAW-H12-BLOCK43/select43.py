"""H12: target cells 21-24, enforce a continuous reference and rank only conjugate pairs."""
from pathlib import Path
import sys
ROOT43=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT43.parent/'RAW-H12-TRANSFER41'))
from self42 import *
from slope import sharper
BASIS=chosen('r24')
assert len(BASIS)==1920 and set(field)<=BASIS

def select(rows):
    # All old and new rankings use exact integer scores. Only the resulting recomputation counts.
    outside=defaultdict(int);kept=defaultdict(int)
    for i,(pol,fa) in enumerate(rows):
        if i<20:continue
        assert i<24
        for k,r in fa.items():
            if k in BASIS or k<prev.neg(k):continue
            val=r*Q
            assert val.denominator==1
            outside[k]+=q2(k)*val.numerator**2
        for k in BASIS:
            if k in field or k<prev.neg(k):continue
            d=q2(k)
            # h=25/576 and nu=1/200. Scale (v'+nu A v)(left endpoint) by 1800 Q.
            x=pol[0].get(k,prev.Z6);y=pol[1].get(k,prev.Z6)
            kept[k]+=d*sum((41472*b+9*d*a)**2 for a,b in zip(x,y))
    assert i==23
    ranked=sorted(outside,key=lambda q:(-outside[q],q))
    drop=sorted(kept,key=lambda q:(kept[q],q))
    gains=[q for q,w in zip(ranked,drop) if outside[q]*1800**2>kept[w]]
    n=min(len(gains),64)
    assert n>0
    return dict(add=[list(q) for q in ranked[:640]],remove=[list(q) for q in drop[:n]])

def modes(key):
    d=json.loads((ROOT43/'pairs.json').read_text())
    def both(ks):
        return {p for k in map(tuple,ks) for p in (k,prev.neg(k))}
    add=both(d['add']);remove=both(d['remove'])
    assert len(add)==1280 and add.isdisjoint(BASIS) and remove<=BASIS and remove.isdisjoint(field)
    if key=='swap':s=(BASIS-remove)|both(d['add'][:len(remove)//2]);at=0
    elif key=='early':s=BASIS|both(d['add'][:320]);at=0
    elif key=='late':s=BASIS|both(d['add'][:320]);at=20
    elif key=='deep':s=BASIS|add;at=20
    elif key=='base':s=BASIS;at=0
    else:raise ValueError(key)
    assert len(s)==dict(base=1920,swap=1920,early=2560,late=2560,deep=3200)[key]
    assert set(field)<=s and all(0<max(map(abs,q))<64 and prev.neg(q) in s for q in s)
    return at,s

def trajectory(key,first=0,start=None,limit=56):
    at,s=modes(key)
    v=field if start is None else start
    for j in range(first,limit):
        active=BASIS if j<at else s
        assert set(v)<=active
        pol,raw,v=prev.polynomial(v,active,h,nu)
        fa=prev.resbox(pol,raw,h,nu)
        yield pol,fa

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    d=select(series(BASIS,24))
    assert d==json.loads((ROOT43/'pairs.json').read_text())
    print('H12_BLOCK_SUPPORT',len(d['add']),len(d['remove']),flush=True)
