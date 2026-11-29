"""4D retarded scalar response on Minkowski / planar de Sitter, exact rational 4*pi*U.
Source a^4 S = sum p(eta) delta^3(x-xj). Equation (Box-xi R)U=-S.
Comoving point sources only; rational nonzero spatial separation. No backreaction.
"""
import argparse,json,hashlib,math,re
from pathlib import Path
from fractions import Fraction as Q
from causal_memory import rational

def parse(t,budget):
    if set(t)!={'kind','background','H','pulses','events'} or t['kind']!='retarded_4d' or t['background'] not in ('flat','ds_minimal','ds_conformal'):raise ValueError('schema')
    b=t['background']; H=rational(t['H']);p=t['pulses'];e=t['events']
    if (b=='flat' and H!=0) or (b!='flat' and H<=0):raise ValueError('H')
    if not isinstance(p,list) or not isinstance(e,list) or len(p)>128 or not 1<=len(e)<=128 or len(p)*len(e)>budget:raise ValueError('budget')
    def pos(v):
        if len(v)!=3:raise ValueError('position')
        return tuple(map(rational,v))
    pp=[];ee=[];names=set()
    for s in p:
        if set(s)!={'channel','position','interval','amplitude','shape'} or s['shape'] not in ('box','smooth') or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}',s['channel']):raise ValueError('pulse')
        a,z=map(rational,s['interval'])
        if not a<z or (b!='flat' and z>=0):raise ValueError('interval')
        pp.append((s['channel'],pos(s['position']),a,z,rational(s['amplitude']),s['shape']))
    for s in e:
        if set(s)!={'id','position','time'} or not re.fullmatch(r'[A-Za-z0-9_-]{1,40}',s['id']) or s['id'] in names:raise ValueError('event')
        names.add(s['id']);eta=rational(s['time'])
        if b!='flat' and eta>=0:raise ValueError('time')
        ee.append((s['id'],pos(s['position']),eta))
    return b,H,pp,ee

def distance(x,y):
    s=sum((a-b)**2 for a,b in zip(x,y));n=math.isqrt(s.numerator);d=math.isqrt(s.denominator)
    if not n or n*n!=s.numerator or d*d!=s.denominator:raise ValueError('requires nonzero rational distance')
    return Q(n,d)

def scale(b,H,t):return Q(1) if b=='flat' else -1/(H*t)
def pulse(s,a,z,A,shape):
    t=(s-a)/(z-a)
    return Q(0) if not 0<t<1 else A*(1 if shape=='box' else 30*t*t*(1-t)**2)
def integral(s,a,z,A,shape):
    t=max(Q(0),min(Q(1),(s-a)/(z-a)))
    return A*(z-a)*(t if shape=='box' else 10*t**3-15*t**4+6*t**5)
def encode(t,rows):return {'schema':1,'kind':'retarded_4d','status':'EXACT_MODEL','normalization':'4*pi*U','task_sha256':hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'rows':rows}
def solve(t,budget=2000):
    b,H,p,e=parse(t,budget);rows=[]
    for name,x,eta in e:
        channels={c:[Q(0),Q(0)] for c,*_ in p};parts=[]
        for c,y,a,z,A,shape in p:
            r=distance(x,y);s=eta-r;ao=scale(b,H,eta);ae=scale(b,H,s)
            direct=pulse(s,a,z,A,shape)/(ao*ae*r)
            tail=H*H*integral(s,a,z,A,shape) if b=='ds_minimal' else Q(0)
            channels[c][0]+=direct;channels[c][1]+=tail
            # Parallel transport of comoving emitter four-velocity on direct null ray,
            # components in receiver's orthonormal comoving tetrad (time, along ray).
            g=ae/ao;vt=(g+1/g)/2;vp=(g-1/g)/2
            parts.append({'direct':str(direct),'tail':str(tail),'retarded_time':str(s),'ray_frequency_ratio':str(g),'transported_u_t':str(vt),'transported_u_parallel':str(vp),'ray_direction':[str((i-j)/r) for i,j in zip(x,y)]})
        rows.append({'event':name,'channels':{c:{'direct':str(v[0]),'tail':str(v[1]),'total':str(sum(v))} for c,v in sorted(channels.items())},'parts':parts})
    return encode(t,rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--audit');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        t=json.loads(Path(a.task).read_text())
        if a.audit:
            from causal4_verify import audit
            ok=audit(t,json.loads(Path(a.audit).read_text()),a.budget);out={'audit':'VERIFIED' if ok else 'REJECTED'}
        else:out=solve(t,a.budget)
        print(json.dumps(out,indent=2));return int(out.get('audit')=='REJECTED')
    except (ValueError,TypeError,KeyError,ArithmeticError,AttributeError) as ex:print(json.dumps({'status':'ERROR','error':str(ex)}));return 2
if __name__=='__main__':raise SystemExit(main())
