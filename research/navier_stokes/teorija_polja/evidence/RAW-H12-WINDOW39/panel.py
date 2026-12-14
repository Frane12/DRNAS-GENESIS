"""Fixed H12. Build two 480-mode supports and a larger stress test from the same 12 cells."""
from pathlib import Path
import sys,json,hashlib
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-LOCAL38'))
from rates import (F,prev,up,rt,q2,inputs,directional,CG,advance,poly_data,rate,barrier,controls,shift)
from check28 import sexp
from check33 import Q
from audit import localcontext,D,dec,transfer
BASE='H12-320'
case,field,base=inputs(BASE)
nu=F(case['nu']);h=1/(128*nu*case['K']**2)
assert (case['seed'],nu,h)==(417150,F(1,200),F(25,576))
def geom(pol):
    va=prev.refbox(pol)
    g=up(sum(rt(q2(k))*x/2 for k,x in va.items()))
    H=up(sum(q2(k)*x for k,x in va.items()))
    _,(g,H),m=directional(pol,g,H)
    return g,H,m
def build(rows):
    vals=[]
    for i,(pol,fa) in enumerate(rows):
        g,H,m=geom(pol)
        r1=rt(sum(q2(k)*x*x for k,x in fa.items()))
        vals.append((fa,sexp(CG*g*h),r1))
    assert len(vals)==12
    mx={};wt={};w=F(1)
    for fa,E,r in reversed(vals):
        for k,x in fa.items():
            if k in base or k<prev.neg(k):continue
            v=q2(k)*x*x
            mx[k]=max(mx.get(k,0),v)
            wt[k]=wt.get(k,0)+up(w*v/r)
        w=up(w*E)
    supports={'base320':sorted(base)}
    for label,rank,n in [('max480',mx,80),('weight480',wt,80),('weight960',wt,320)]:
        s=prev.enrich(base,rank,n)
        assert len(s)==320+2*n
        supports[label]=sorted(s)
    return supports
def get(label):
    S=json.loads((HERE/'supports.json').read_text())
    s=set(map(tuple,S[label]))
    assert len(s)==int(''.join(i for i in label if i.isdigit())) and base<=s
    assert all(prev.neg(q) in s and q2(q)>0 for q in s)
    return s
def series(s,t):
    v=field
    for j in range(t):
        p,r,v=prev.polynomial(v,s,h,nu)
        fa=prev.resbox(p,r,h,nu)
        yield p,fa
if __name__=='__main__':
    assert __debug__
    builds=build(series(base,12))
    assert json.dumps(builds,sort_keys=True)==json.dumps(json.loads((HERE/'supports.json').read_text()),sort_keys=True)
    print('MATCHED H12 SUPPORTS')
