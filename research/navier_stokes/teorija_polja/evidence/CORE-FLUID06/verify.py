#!/usr/bin/env python3
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json, random
def verify_scalar(r):
    x=t=Q(0);nu=Q(r['nu']);k=Q(r['kappa']);cost=g=Q(0);dmin=Q(1)
    for row in r['rows']:
        lo,hi,b,d,e,U,m,f,G=map(Q,(row['t'],row['tn'],row['barrier'],row['delta'],row['exp'],row['upper'],row['m2'],row['f'],row['g']))
        assert lo==t and hi>lo and Q(row['x'])==x
        assert 0<d<1 and x<b<(1-d)*nu/k
        A=k*k*m/((1-d)*nu-k*b);assert 0<=A<=Q(1,2)
        assert e>=sum(A**j/factorial(j) for j in range(25))+A**25/factorial(25)/(1-A/26)
        assert e*(x+f)<=U<b
        x=U;t=hi;cost+=A*U+f;g+=G;dmin=min(dmin,d)
    assert t==Q(r['covered']) and x==Q(r['error'])
    if r['rows']:assert Q(r['gradient_upper'])>=g+cost/(nu*dmin)
    assert r['passed']==(t==Q(r['target']))
    return len(r['rows'])
def kernel_checks():
    def ca(a,b):return(a[0]+b[0],a[1]+b[1])
    def cs(a,s):return(a[0]*s,a[1]*s)
    def cm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def norm(a):return sum(x*x+y*y for x,y in a)
    def dot(k,a):return(tuple(sum(k[i]*a[i][j] for i in range(3)) for j in range(2)))
    def check(k,a,b):
        K=sum(z*z for z in k);u=dot(k,a);v=dot(k,b)
        W=[ca(cm(u,b[i]),cm(v,a[i])) for i in range(3)]
        num=[ca(cs(W[i],K),cs(dot(k,W),-k[i])) for i in range(3)]
        lhs=norm(num);rhs=K**3*norm(a)*norm(b);assert lhs<=rhs
        return lhs==rhs
    rng=random.Random(366);n=0
    for _ in range(10000):
        k=[rng.randint(-5,5) for i in range(3)]
        if not any(k):continue
        a=[(rng.randint(-9,9),rng.randint(-9,9)) for i in range(3)];b=[(rng.randint(-9,9),rng.randint(-9,9)) for i in range(3)]
        check(k,a,b);n+=1
    assert check([1,0,0],[(1,0),(0,0),(0,0)],[(0,0),(0,0),(1,0)])
    return n+1
if __name__=='__main__':
    root=Path(__file__).parent
    rs=json.loads((root/'results.json').read_text());count=sum(verify_scalar(r) for r in rs)
    assert len(rs)==17
    assert any(r['order']==2 and r['h']=='1/2000' and r['covered']=='973/2000' for r in rs)
    assert any(r['order']==2 and r['h']=='1/200' and r['passed'] and r['target']=='2/5' for r in rs)
    assert any(r['order']==4 and r['kappa']=='1' and r['heat'] and r['covered']=='19/100' for r in rs)
    assert any(r['order']==4 and r['kappa']=='1' and not r['heat'] and r['covered']=='37/200' for r in rs)
    task=json.loads((root/'native_task.json').read_text());assert len(task['segments'])==80 and sum(Q(s['duration']) for s in task['segments'])==Q(2,5)
    assert all(all(Q(a)>=0 for k in ('m2','f','g1') for a in s[k]) for s in task['segments'])
    output={'cases':len(rs),'exact_scalar_rows':count,'exact_multiplier_checks':kernel_checks(),'native_task_segments':len(task['segments']),'scope':'local exact scalar and multiplier audit; native Core result pending; general R3 unknown'}
    (root/'audit.json').write_text(json.dumps(output,indent=2));print(output)
