"""General initial Gram gate and perturbative whole-space continuation using COMPOSITE37.
Full flow need not have the reference's reflection symmetries.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
import gram38 as g
p=g.p;c=g.c;old=g.old;up=g.up
D=g.datum
BASE=[D('.62',(0,0,1),(0,1,0)),D('.62',(1,0,0),(0,-1,0))]

def encode(x):
    if isinstance(x,Q):
        n=10**22;return {'lower':str(Q(x.numerator*n//x.denominator,n)),'upper':str(Q(-(-x.numerator*n//x.denominator),n)),'approx':float(x)}
    if isinstance(x,(tuple,list)):return [encode(z) for z in x]
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    return x

def initial_gate(data):
    l=g.velocity_norm(data,Q(1));h=g.velocity_norm(data,Q(1),1)
    a=c.sq(l[1]);b=c.sq(h[1]);cap=up(c.mstar*a*b/(2*c.NU**2))
    at=old.B0*sum(abs(A)*c.sq(sum(x*x for x in axis)) for A,axis,center in data)
    bt=old.B1*sum(abs(A)*c.sq(sum(x*x for x in axis)) for A,axis,center in data)
    return dict(a=a,b=b,cap=cap,triangle_cap=up(c.mstar*at*bt/(2*c.NU**2)),passed=cap<c.GATE)

def run(tiltparam,eps,h=Q('.005'),T=Q('.6')):
    # Rational rotation of second axis in x-z plane. Third axis = (3/5,4/5,0).
    m=Q(tiltparam);axis=((1-m*m)/(1+m*m),Q(0),2*m/(1+m*m));assert sum(x*x for x in axis)==1
    delta=[D('.62',(axis[0]-1,0,axis[2]),(0,-1,0)),D(eps,(Q(3,5),Q(4,5),0),(1,0,1))]
    data=[BASE[0],D('.62',axis,(0,-1,0)),delta[1]]
    a=up(c.sq(g.velocity_norm(delta,Q(1))[1]));b=up(c.sq(g.velocity_norm(delta,Q(1),1)[1]));a0=a;b0=b
    # F_sigma at sigma=.46 gives rigorous lower bound for initial critical supremum.
    sig=Q('.46');B0=g.velocity_norm(data,Q(1));Bsig=g.velocity_norm(data,1+sig)
    initial_lo=(B0[0]-Bsig[1])/(2*c.NU**2*c.sq(sig))
    t=Q(0);dc=(Q(0),)*5;rows=[];best=None
    while True:
        total,pc,ec=p.gate(Q('.62'),Q('.62'),Q(1),t,a,b,'fullpicard',dc)
        if best is None or total<best:best=total
        if total<c.GATE:status='ENTRY';break
        if t>=T:status='HORIZON';break
        z=min(h,T-t);rec=None
        for _ in range(10):
            rec=p.step(Q('.62'),Q('.62'),Q(1),t,z,a,b,'fullpicard',dc)
            if rec is not None:break
            z/=2
        if rec is None:status='ABSORPTION_FAILED';break
        a,b,dc,info=rec;t+=z;rows.append(info)
    assert all(x['theta']<1 and x['window_ratio']<1 for x in rows)
    return dict(m=m,eps=Q(eps),axis=axis,a_initial=a0,b_initial=b0,initial_lower=initial_lo,status=status,T=t,gate=total,best=best,steps=len(rows),a=a,b=b,rows=rows)

def main():
    cases=[(D('.40',(0,0,1),(0,1,0)),D('.45',(Q(3,5),0,Q(4,5)),(0,-1,0)),D('.38',(0,1,0),(1,0,1))), (D('.45',(0,0,1),(0,1,0)),D('-.40',(Q(3,5),0,Q(4,5)),(0,-1,0)),D('.32',(0,1,0),(1,0,1)),D('.28',(Q(4,5),Q(3,5),0),(-1,0,0)))]
    gates=[]
    for i,base in enumerate(cases):
        for amp in (Q(1),Q('1.25'),Q('1.5')):
            data=[(a*amp,axis,center) for a,axis,center in base];r=initial_gate(data);r.update(case=i+3,scale=amp);gates.append(r);print('initial',i+3,float(amp),float(r['cap']),float(r['triangle_cap']),r['passed'],flush=True)
    runs=[]
    for m,eps in [('0','.002'),('.001','.002'),('.002','.003'),('.005','.005'),('.01','.01'),('.02','.02')]:
        r=run(Q(m),Q(eps));runs.append(r);print('perturb',m,eps,r['status'],float(r['T']),float(r['initial_lower']),float(r['gate']),r['steps'],flush=True)
    Path(__file__).with_name('entry38_results.json').write_text(json.dumps(encode(dict(gates=gates,runs=runs)),indent=2))
if __name__=='__main__':main()
