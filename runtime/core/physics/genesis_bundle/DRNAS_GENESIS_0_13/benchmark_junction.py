import json,itertools,copy,math
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from junction_engine import classify_junction,verify

rows=[]; rejected=0
prior=json.loads(Path('constraint_results.json').read_text())
tasks=[dict(z['input'],kind='closed',s=x) for z in prior['simulations'] for x in ['1/10','1/4','1/2','3/4','9/10','99/100']]
tasks += [dict(kind='effective',M=str(M),C=str(Q(27,16)*M**4*q)) for M,q in itertools.product([Q(1,2),Q(1),Q(2)], [Q(1,100),Q(1,10),Q(1,2),Q(99,100),Q(1),Q(101,100),Q(2)])]
for t in tasks:
    cert=classify_junction(t); audit=verify(t,cert)
    bad=copy.deepcopy(cert);bad['status']='FORGED'
    try:verify(t,bad)
    except ValueError:rejected+=1
    else:raise AssertionError('forgery accepted')
    rows.append(dict(input=t,certificate=cert,audit=audit))
# Exact symbolic matching and effective stress checks
r,a,b,m,l,C,v=s.symbols('r a b M l C v',positive=True)
f=1-2*m/r-l*r*r; mu=2*m/b**3
checks={}
def eq(name,x):
    checks[name]=str(s.simplify(x));assert checks[name]=='0', (name,checks[name])
eq('closed angular matching',f.subs(r,a*b)+b*b*(l*a*a-1+mu/a)-(1-b*b))
eq('closed radial acceleration',-s.diff(f,r).subs(r,a*b)/2-b*(l*a-mu/(2*a*a)))
eq('closed mass mismatch derivative',s.diff(m+l*r**3/2,r)-3*l*r*r/2)
fe=1-2*m/r+C/r**4; w=1-fe
rho=3*w/(8*s.pi*r**2); p=-(r*s.diff(w,r)+w)/(8*s.pi*r**2)
rhoext=(1-fe-r*s.diff(fe,r))/(8*s.pi*r**2)
eq('effective pressure matches exterior',p+rhoext)
eq('effective continuity',s.diff(rho,r)+3*(rho+p)/r)
eq('effective angular matching',fe+w-1)
eq('effective bounce acceleration',(-s.diff(fe,r)/2).subs(C,2*m*r**3)-3*m/r**2)
Kext=s.expand(s.diff(fe,r,2)**2+4*(s.diff(fe,r)/r)**2+4*((1-fe)/r**2)**2)
Kint=s.expand(12*((s.diff(w,r)/2/r)**2+(w/r**2)**2))
# Numeric independent integration of effective examples: both sides of turning point.
sims=[]
for t in tasks:
    if t['kind']!='effective' or classify_junction(t)['status']!='TWO_HORIZONS':continue
    M,C0=map(float,(Q(t['M']),Q(t['C'])));rb=(C0/(2*M))**(1/3); rm=(2*C0/M)**(1/3)
    F=lambda R:1-2*M/R+C0/R**4
    ri=brentq(F,rb,rm);ro=brentq(F,rm,2*M);R0=4*M
    assert rb<ri<ro<R0
    def rhs(t,y): R,V=y;return [V,-M/R**2+2*C0/R**5]
    def bounce(t,y):return y[1]
    bounce.direction=1;bounce.terminal=True
    vals=[]
    for method in ['DOP853','Radau']:
        sol=solve_ivp(rhs,[0,100*M],[R0,-math.sqrt(1-F(R0))],events=bounce,method=method,rtol=2e-11,atol=1e-12)
        assert sol.success and len(sol.t_events[0])==1
        R,V=sol.y;err=float(np.max(np.abs(V**2-(1-F(R)))));rt=float(sol.y_events[0][0][0]);assert abs(rt-rb)<1e-7*M and err<1e-7
        vals.append(dict(method=method,time=float(sol.t_events[0][0]),Rmin=rt,residual=err))
    assert abs(vals[0]['time']-vals[1]['time'])<1e-7*M
    sims.append(dict(input=t,Rbounce=rb,Rinner=ri,Router=ro,integrations=vals))
counts=Counter(r['certificate']['status'] for r in rows)
result=dict(counts=counts,negative_rejected=rejected,checks=checks,rows=rows,simulations=sims,Kext=str(Kext),Kint=str(Kint))
Path('junction_results.json').write_text(json.dumps(result,indent=2))
example=dict(kind='effective',M='1',C='27/160');Path('example_junction.json').write_text(json.dumps(example));Path('certificate_junction.json').write_text(json.dumps(classify_junction(example),indent=2))
print(counts,'negative',rejected,'symbolic',checks,'integrations',len(sims));print('Kext',Kext,'Kint',Kint);print('example',next(x for x in sims if x['input']==example));print('max residual',max(v['residual'] for row in sims for v in row['integrations']))
