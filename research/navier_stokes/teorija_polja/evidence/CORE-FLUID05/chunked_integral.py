"""Research-only whole-panel replay, no PDE or native Core admission."""
from fractions import Fraction as Q
from math import factorial
from hashlib import sha256
from pathlib import Path
import json,sys
NU=Q(2,25); K=Q(1,2); GRID=10**14
def req(c,m):
    if not c:raise ValueError(m)
def digest(obj):
    return sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def audit(cert,source_hash,block=128):
    req(type(block) is int and 1<=block<=128,'block size')
    req(cert['order']==3 and cert['mode']==1 and cert['grouped'] is True,'source parameters')
    h=Q(cert['h']);req(h==Q(1,800),'step')
    rows=cert['rows'];req(len(rows)==cert['steps']==640,'row count')
    req(Q(cert['covered'])==Q(4,5),'target')
    x=t=cost=Q(0);minimum=Q(1);chunks=[];prev=source_hash
    for start in range(0,len(rows),block):
        start_x,start_t=x,t
        for i,row in enumerate(rows[start:start+block],start):
            lo,hi,old,u,d,b,m,f,a,e=(Q(row[key]) for key in ('t','tn','x','upper','delta','barrier','m2','f','a','exp'))
            req(lo==t and hi-lo==h and old==x,f'gap/carry {i}')
            req(0<d<1 and 0<=x<b<(1-d)*NU/K and m>=0 and f>=0,f'premises {i}')
            aa=K*K*m/((1-d)*NU-K*b)
            req(0<=aa<=a<=Q(1,2),f'exponent {i}')
            exp19=sum((aa**j/factorial(j) for j in range(19)),Q(0))+aa**19/factorial(19)/(1-aa/20)
            req(e>=exp19 and e*(x+f)<=u<b,f'barrier {i}')
            cost+=aa*u+f;minimum=min(minimum,d);x=u;t=hi
        payload=dict(previous=prev,source=source_hash,start=str(start_t),end=str(t),error_in=str(start_x),error_out=str(x),rows_digest=digest(rows[start:start+block]))
        prev=digest(payload);chunks.append(dict(payload,receipt=prev))
    req(x==Q(cert['error']) and t==Q(cert['covered']),'endpoint')
    J=cost/(NU*minimum);grid=10**8;J=Q(-(-J.numerator*grid//J.denominator),grid)
    return dict(status='CONDITIONAL_INTEGRAL_REPLAY',source=source_hash,covered=str(t),error=str(x),integrated_error_chi1_upper=str(J),chunks=chunks,continuum_R3='UNKNOWN',native_core=False)
def ceilq(x):return -(-x.numerator*GRID//x.denominator)
def budget_lower(z,b,delta):
    r=(b-z)/(b+z);r2=r*r;term=r;s=Q(0)
    for j in range(6):
        s+=term/(2*j+1);term*=r2
    return (1-delta)*NU*2*s-K*(b-z)
def step(x,m,f,delta=Q(1,10000)):
    z=x+f;cap=(1-delta)*NU/K
    if z==0:return Q(0)
    if z>=cap:return None
    lo=ceilq(z);hi=ceilq(cap)-1;target=K*K*m
    def passes(v):
        b=Q(v,GRID);return z<=b<cap and budget_lower(z,b,delta)>target
    if not passes(hi):return None
    while hi-lo>1:
        mid=(hi+lo)//2
        if passes(mid):hi=mid
        else:lo=mid
    if passes(lo):hi=lo
    assert passes(hi)
    return Q(hi,GRID)
def sharp(cert):
    x=t=Q(0);trace=[];delta=Q(1,10000)
    for r in cert['rows']:
        assert Q(r['t'])==t
        m,f=Q(r['m2']),Q(r['f']);z=x+f
        assert min(m,f)>=0
        b=step(x,m,f,delta)
        if b is None:break
        assert (z==b==0) or (z<=b<(1-delta)*NU/K and budget_lower(z,b,delta)>K*K*m)
        trace.append(dict(t=r['tn'],x_in=str(x),upper=str(b),m2=str(m),f=str(f),delta=str(delta)))
        x=b;t=Q(r['tn'])
    return dict(covered=str(t),error=str(x),error_float=float(x),steps=len(trace),trace=trace)
def main():
    from copy import deepcopy
    p=Path(sys.argv[1]);data=p.read_bytes();c=json.loads(data);s=sha256(data).hexdigest();r=audit(c,s)
    bad=[]
    for key,index,value in [('x',128,'0'),('t',128,'0'),('upper',639,'0'),('barrier',639,'4/25'),('m2',10,'-1'),('f',10,'-1'),('exp',10,'1')]:
        z=deepcopy(c);z['rows'][index][key]=value
        try:audit(z,s)
        except ValueError:bad.append(key)
        else:raise AssertionError(key)
    r['negative_controls']=bad
    print(json.dumps(r,indent=2))
    q=sharp(c)
    assert q['steps']==640 and q['error']=='11864431926249/100000000000000'
    print(json.dumps({k:v for k,v in q.items() if k!='trace'},indent=2))
if __name__=='__main__':main()
