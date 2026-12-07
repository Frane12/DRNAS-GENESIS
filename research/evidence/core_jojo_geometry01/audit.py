"""Research only: periodic exact Beltrami control and finite rational CORE queries.
Not a continuum regularity proof or a DNS of arbitrary initial data."""
import itertools, json, pathlib, subprocess, sys
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
out=pathlib.Path("jojo-output");out.mkdir(exist_ok=True)
x,y,z,ep=sp.symbols('x y z ep',real=True)
v=sp.Matrix([sp.cos(y)+sp.cos(z),-sp.sin(z)+ep*sp.cos(x),sp.sin(y)-ep*sp.sin(x)])
coords=(x,y,z); A=v.jacobian(coords)
curl=sp.Matrix([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
assert sp.trace(A)==0
assert all(sp.simplify(q)==0 for q in curl-v)
assert all(sp.simplify(q)==0 for q in sp.Matrix([sum(sp.diff(c,a,2) for a in coords) for c in v])+v)
assert all(sp.simplify(q)==0 for q in A*v-sp.Matrix([sp.diff(v.dot(v)/2,a) for a in coords]))
starts=np.array([[0,.5,0],[.7,1.1,.2],[1,1,1],[2,1.2,.5],[.4,2.4,1.2],[1.7,.8,2.1],[2.5,2.1,.4],[.3,.2,1.4]])
def vf(p,e):
 x,y,z=p; return np.array([np.cos(y)+np.cos(z),-np.sin(z)+e*np.cos(x),np.sin(y)-e*np.sin(x)])
def run(e,nu,p,tol,step):
 def f(s,p):return vf(p,e)
 def event(s,p):return vf(p,e)[2]
 event.direction=1
 def event_all(s,p):return vf(p,e)[2]
 S=-np.expm1(-nu*40)/nu
 sol=solve_ivp(f,[0,S],p,rtol=tol,atol=tol*.1,max_step=step,events=[event,event_all],method='DOP853')
 assert sol.success
 ss=sol.t_events[0]; pp=sol.y_events[0]; ts=-np.log1p(-nu*ss)/nu
 m=np.array([(1-nu*s)*np.linalg.norm(vf(q,e)) for s,q in zip(ss,pp)])
 assert np.all(m>0)
 return sol.t_events[1],ss,ts,np.diff(np.log(m))
cases=list(itertools.product([0,.3],[.5,.2,.1,.05]))+list(itertools.product([.3,1.],[.02,.01,.005]))
rows=[]
for e,nu in cases:
 for i,p in enumerate(starts):
  a=run(e,nu,p,1e-10,.06);b=run(e,nu,p,1e-12,.03)
  assert len(a[0])==len(b[0]) and len(a[1])==len(b[1])
  assert np.allclose(a[2],b[2],atol=1e-7,rtol=0) and np.allclose(a[3],b[3],atol=1e-7,rtol=0)
  rows.append(dict(epsilon=e,nu=nu,start=p.tolist(),crossings=len(b[0]),same_direction_times=b[2].tolist(),log_gains=b[3].tolist()))
g=np.array([j for r in rows for j in r["log_gains"]])
num=dict(configurations=len(rows),cycles=len(g),decay=int(sum(g< -1e-8)),growth=int(sum(g>1e-8)),near_zero=int(sum(abs(g)<=1e-8)),rows=rows)
(out/"numerical.json").write_text(json.dumps(num,indent=2))
# Exact rational points on the unit circle, epsilon=1, t=0.
sc=[(F(0),F(1)),(F(0),F(-1)),(F(3,5),F(4,5)),(F(3,5),F(-4,5))]
data=[]
for i,j,k,n in itertools.product(range(4),range(4),range(4),[F(1,32),F(1,8),F(1,2),F(1)]):
 sx,cx=sc[i];sy,cy=sc[j];sz,cz=sc[k]
 w=(cy+cz,-sz+cx,sy-sx)
 a=(-sy*w[1]-sz*w[2],-sx*w[0]-cz*w[2],-cx*w[0]+cy*w[1])
 q=sum(x*y for x,y in zip(w,a))-n*sum(x*x for x in w)
 cross=w[2]==0 and a[2]>0 and sum(x*x for x in w)>0
 data.append((cross,q,n,(i,j,k),w,a))
queries={
 "upward_crossing_local_growth":lambda r:r[0] and r[1]>0,
 "upward_crossing_local_decay":lambda r:r[0] and r[1]<0,
 "upward_crossing_local_growth_nu_one_grid":lambda r:r[0] and r[1]>0 and r[2]==1,
}
summary=[]
for name,fn in queries.items():
 allowed=[i for i,r in enumerate(data) if fn(r)]
 clauses=[" ".join(str(-(j+1) if (i>>j)&1 else j+1) for j in range(8))+" 0" for i in range(256) if i not in allowed]
 src=out/(name+".cnf"); cert=out/(name+".cert")
 src.write_text("p cnf 8 "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
 raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
 (out/(name+".json")).write_text(raw); result=json.loads(raw)
 expected="SAT" if allowed else "UNSAT"
 summary.append(dict(query=name,expected=expected,allowed=len(allowed),result=result))
 (out/"native_summary.json").write_text(json.dumps(summary,indent=2))
 assert result["status"]==expected and cert.is_file(),result
print(json.dumps(dict(numerical={k:v for k,v in num.items() if k!="rows"},native=summary),indent=2))
