"""Exact retarded scalar memory for prescribed conformal 1+1 backgrounds.
Coordinates u=t-x, v=t+x; ds²=-Omega² du dv. Box U=-S.
Input pulses specify densitized source Omega² S, not a solved gravitational field.
All supported operations are rational; separate quadrature audit in causal_verify.py.
"""
import argparse,hashlib,json,re
from fractions import Fraction as Q
from pathlib import Path

def rational(x):
    if type(x) not in (int,str) or len(str(x))>80 or not re.fullmatch(r'-?\d+(?:/\d+|\.\d+)?',str(x)):
        raise ValueError('expected bounded rational literal')
    q=Q(x)
    if abs(q)>10**12 or q.denominator>10**12: raise ValueError('rational range')
    return q

def load_task(t,budget):
    if t.get('kind')!='retarded_1p1' or set(t)!={'kind','pulses','events'}: raise ValueError('task schema')
    p,e=t['pulses'],t['events']
    if not isinstance(p,list) or not isinstance(e,list) or len(p)>128 or not 1<=len(e)<=128 or len(p)*len(e)>budget: raise ValueError('pulse-event budget')
    pp=[]; ee=[]; names=set()
    for x in p:
        if set(x)!={'channel','u','v','amplitude','shape'} or x['shape'] not in ('box','smooth') or not isinstance(x['channel'],str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',x['channel']): raise ValueError('pulse')
        u=tuple(map(rational,x['u']));v=tuple(map(rational,x['v']))
        if len(u)!=2 or len(v)!=2 or not u[0]<u[1] or not v[0]<v[1]:raise ValueError('pulse interval')
        pp.append((x['channel'],u,v,rational(x['amplitude']),x['shape']))
    for x in e:
        if set(x)!={'id','u','v'} or not isinstance(x['id'],str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,40}',x['id']) or x['id'] in names:raise ValueError('event')
        names.add(x['id']);ee.append((x['id'],rational(x['u']),rational(x['v'])))
    return pp,ee

def weight(s,shape):
    if not 0<s<1:return Q(0)
    return Q(1) if shape=='box' else 30*s*s*(1-s)**2

def integral(x,ab,shape):
    a,b=ab;s=max(Q(0),min(Q(1),(x-a)/(b-a)))
    return (b-a)*(s if shape=='box' else 10*s**3-15*s**4+6*s**5)

def encode(t,rows):
    return {'schema':1,'kind':'retarded_1p1','status':'EXACT_MODEL','task_sha256':hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'rows':rows}

def solve(t,budget=2000):
    p,e=load_task(t,budget);channels=sorted({x[0] for x in p});rows=[]
    for name,u,v in e:
        m={c:Q(0) for c in channels};local=m.copy();parts=[]
        for c,ab,cd,A,shape in p:
            term=A*integral(u,ab,shape)*integral(v,cd,shape)/4
            m[c]+=term;local[c]+=A*weight((u-ab[0])/(ab[1]-ab[0]),shape)*weight((v-cd[0])/(cd[1]-cd[0]),shape)
            parts.append(str(term))
        rows.append({'event':name,'memory':{c:str(m[c]) for c in channels},'local_density':{c:str(local[c]) for c in channels},'pulse_contributions':parts})
    return encode(t,rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--audit');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        t=json.loads(Path(a.task).read_text())
        if a.audit:
            from causal_verify import audit
            ok=audit(t,json.loads(Path(a.audit).read_text()),a.budget);r={'audit':'VERIFIED' if ok else 'REJECTED'}
        else:r=solve(t,a.budget)
        print(json.dumps(r,indent=2));return int(r.get('audit')=='REJECTED')
    except (ValueError,TypeError,KeyError,ArithmeticError) as ex:
        print(json.dumps({'status':'ERROR','error':str(ex)}));return 2
if __name__=='__main__':raise SystemExit(main())
