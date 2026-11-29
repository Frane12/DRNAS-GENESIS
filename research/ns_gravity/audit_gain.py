"""Exact Fourier witness and numerical balance diagnostics; not an NHC receipt."""
import sympy as s
from collections import defaultdict
import json,sys
from pathlib import Path
I=s.I; nu=s.Rational(1,100)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,c):return tuple(s.expand(c*x) for x in a)
def modes(rows,sign=1):
    out={}
    for k,v,w in rows:
        k=tuple(k); a=s.Rational(sign,2)*(1 if w=='cos' else -I)
        out[k]=mul(v,a);out[mul(k,-1)]=mul(v,s.conjugate(a))
    return out
def adv(a,b):
    c=defaultdict(lambda:[0,0,0])
    for k,u in a.items():
        for l,v in b.items():
            t=add(k,l);f=I*dot(u,l)
            for j in range(3):c[t][j]+=f*v[j]
    return {k:tuple(map(s.expand,v)) for k,v in c.items()}
def ip(a,b):return s.expand(sum(dot(tuple(s.conjugate(x) for x in v),b.get(k,(0,0,0))) for k,v in a.items()))
def require(ok,msg):
    if not ok:raise RuntimeError(msg)
rows=[((0,1,0),(1,0,0),'sin'),((2,0,1),(0,1,0),'cos'),((2,1,1),(-1,2,0),'cos')]
results=[]
for sign in (1,-1):
    u=modes(rows,sign);l={k:v for k,v in u.items() if dot(k,k)<=1};h={k:v for k,v in u.items() if dot(k,k)>1}
    require(all(dot(k,v)==0 for k,v in u.items()),'divergence')
    E=ip(u,u)/2; U2=ip(h,h); F=-ip(h,adv(l,l)); G=-ip(h,adv(h,l));D=nu*sum(dot(k,k)*dot(tuple(s.conjugate(x) for x in v),v) for k,v in h.items());P=-ip(h,adv(u,u))
    require(ip(h,adv(l,h))==ip(h,adv(h,h))==0 and P==F+G,'port identity')
    require(E==s.Rational(7,4) and U2==3 and F==0 and G==s.Rational(sign,4) and D==s.Rational(7,40),'witness')
    require(G-D==(s.Rational(3,40) if sign==1 else -s.Rational(17,40)),'gain')
    results.append(dict(sign=sign,E=str(E),E_high=str(U2/2),F=str(F),G=str(G),D=str(D),gamma=str(G/U2),mu=str(D/U2),gain_ratio=str(G/D),E_high_rate=str(G-D)))
print(json.dumps({'exact_witness':'PASS','cases':results,'nhc_certificate':False},indent=2))
for name in sys.argv[1:]:
    d=json.loads(Path(name).read_text()); ps=[p for r in d['rows'] for p in r['ports']]
    err=max(max(p[x] for x in ('identity_error','skew_low','skew_high','pressure_work')) for p in ps)
    require(err<1e-12,'numerical residual');print('PASS',d['case'],d['N'],len(ps),'port samples; max residual',err)
