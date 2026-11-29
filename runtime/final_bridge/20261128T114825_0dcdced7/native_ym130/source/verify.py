import itertools as it,json
import numpy as np,pandas as pd,sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from pathlib import Path
x,y=sp.symbols('x y',real=True); a,b=sp.symbols('a b',real=True); k,w=sp.symbols('k w', positive=True)
def parse(s): return tuple(tuple(map(int,t.split(':'))) for t in s.rstrip(';').split(';'))
gen=pd.read_csv('generated.csv'); res=pd.read_csv('resolved.csv'); tr=pd.read_csv('policy_trace.csv'); prior=pd.read_csv('search.csv')
mons=[(a0,d-a0) for d in (2,3) for a0 in range(d+1)]
expected={ (tuple((i[0],i[1],s) for i,s in zip(z,(1,s1,s2))),kv,wv) for z in it.combinations(mons,3) for s1,s2 in it.product((-1,1),repeat=2) for kv,wv in it.product((.125,.5,1.),(.5,1.,1.5,2.)) }
assert expected=={(parse(r.terms),r.k,r.w) for r in gen.itertuples()};assert len(expected)==len(gen)
for z in {p[0] for p in expected}:
 p=sum(s*x**i*y**j for i,j,s in z); U=(x*x+w*w*y*y)/2+k*p*p; H=U+(a*a+b*b)/2
 assert sp.expand(sp.diff(H,x)*a+sp.diff(H,y)*b-sp.diff(H,a)*sp.diff(U,x)-sp.diff(H,b)*sp.diff(U,y))==0
 assert sp.hessian(U,(x,y)).subs({x:0,y:0})==sp.diag(1,w*w)
rows=[]; best=None; max_ledger=0
for r in res.itertuples():
 p=sum(s*x**i*y**j for i,j,s in parse(r.terms)); U=(x*x+r.w*r.w*y*y)/2+r.k*p*p
 grad=sp.lambdify((x,y),(sp.diff(U,x),sp.diff(U,y)),'numpy');pot=sp.lambdify((x,y),U,'numpy')
 def rhs(t,z):
  fx,fy=grad(z[0],z[1]);return z[2],z[3],-fx,-fy
 sol=solve_ivp(rhs,(0,20),[r.x0,r.y0,0.,0.],method='DOP853',rtol=2e-13,atol=2e-14,dense_output=True);assert sol.success
 t=np.linspace(0,20,r.n+1); xx,yy,vx,vy=sol.sol(t);H=pot(xx,yy)+(vx*vx+vy*vy)/2; ey=(vy*vy+r.w*r.w*yy*yy)/2
 zerr=np.max(np.abs(sol.y[:,-1]-[r.xf,r.yf,r.vxf,r.vyf])); perr=abs(np.max(ey)-r.peak); ledger=np.max(abs(H-H[0]));max_ledger=max(ledger,max_ledger)
 # independent dense maximum refinement around sampled maxima
 i=int(np.argmax(ey));lo=t[max(0,i-1)];hi=t[min(len(t)-1,i+1)]
 def e2(t):
  q=sol.sol(t);return (q[3]**2+r.w*r.w*q[1]**2)/2
 opt=minimize_scalar(lambda t:-e2(t),bounds=(lo,hi),method='bounded',options={'xatol':1e-12}); continuous=max(float(np.max(ey)),-opt.fun)
 status='VERIFIED_NUMERIC' if r.status=='CANDIDATE' and zerr<2e-5 and perr<2e-5 and ledger<1e-8 else 'UNKNOWN'
 rows.append(dict(kind=r.kind,id=r.id,x0=r.x0,y0=r.y0,state_error=zerr,peak_error=perr,independent_ledger=ledger,peak_fraction=continuous/H[0],status=status))
 if r.kind=='new' and (best is None or continuous/H[0]>best[0]):
  best=(continuous/H[0],r.id); tt=np.linspace(0,20,2001); xx,yy,vx,vy=sol.sol(tt); H=pot(xx,yy)+(vx*vx+vy*vy)/2; ex=(xx*xx+vx*vx)/2;ey=(vy*vy+r.w*r.w*yy*yy)/2;pd.DataFrame(dict(t=tt,Ex=ex,Ey=ey,Einteraction=H-ex-ey,H=H)).to_csv('best_trajectory.csv',index=False)
out=pd.DataFrame(rows);out.to_csv('verification.csv',index=False)
# Replay historical anomaly cases with complete physical ledger, then intentionally drop terms.
ctrl=pd.read_csv('anomalies.csv');audit=[]
for r in ctrl.itertuples():
 p=x**r.a*y**r.b+r.sign*x**r.c*y**r.d;U=(x*x+r.w*r.w*y*y)/2+r.k*p*p;grad=sp.lambdify((x,y),(sp.diff(U,x),sp.diff(U,y)),'numpy');pot=sp.lambdify((x,y),U,'numpy')
 def rhs(t,z):
  fx,fy=grad(z[0],z[1]);F=r.A*np.cos(r.f*t);return [z[2],z[3],-fx-r.g*z[2]+F,-fy-r.g*z[3],F*z[2],r.g*(z[2]**2+z[3]**2)]
 sol=solve_ivp(rhs,(0,20),[r.x0,r.y0,0,0,0,0],method='DOP853',rtol=2e-13,atol=2e-14);assert sol.success
 xx,yy,vx,vy,W,Q=sol.y; H=pot(xx,yy)+(vx*vx+vy*vy)/2;full=H-H[0]-W+Q;bad=H-H[0]-(W if r.fault!=1 else 0)+(Q if r.fault!=2 else 0);status='ANOMALY' if abs(bad[-1])>1e-5 else 'VERIFIED';assert status==('ANOMALY' if r.fault else 'VERIFIED') and max(abs(full))<1e-8
 audit.append(dict(id=r.id,fault=r.fault,status=status,recorded_residual=bad[-1],full_residual=full[-1],reason={0:'complete ledger',1:'missing external work',2:'missing dissipated heat'}[r.fault]))
pd.DataFrame(audit).to_csv('anomaly_audit.csv',index=False)
summary=dict(generated=len(gen),symbolic_shapes=len({p[0] for p in expected}),prior_nominal_best=float((prior.peak/prior.H0).max()),verified=int((out.status=='VERIFIED_NUMERIC').sum()),jobs=len(out),best=best,max_state_error=float(out.state_error.max()),max_peak_error=float(out.peak_error.max()),max_independent_ledger=float(max_ledger),replay=out[out.kind=='replay'].to_dict('records'),method_counts=res.method.value_counts().to_dict(),steps=tr.decision.value_counts().to_dict(),anomalies=int(sum(r['status']=='ANOMALY' for r in audit)))
print(json.dumps(summary,indent=2));Path('summary.json').write_text(json.dumps(summary,indent=2))
# Independent follow-up: sensitivity of best generated model to initial conditions.
r=res[(res.kind=='new')&(res.id==best[1])].iloc[0]
p=sum(s*x**i*y**j for i,j,s in parse(r.terms));U=(x*x+r.w*r.w*y*y)/2+r.k*p*p; grad=sp.lambdify((x,y),(sp.diff(U,x),sp.diff(U,y)),'numpy');pot=sp.lambdify((x,y),U,'numpy')
def rhs(t,z):
 fx,fy=grad(z[0],z[1]);return z[2],z[3],-fx,-fy
records=[]
for x0,y0 in it.product((.8,1.,1.2),(-.05,0.,.05)):
 sol=solve_ivp(rhs,(0,20),[x0,y0,0,0],method='DOP853',rtol=2e-13,atol=2e-14,t_eval=np.linspace(0,20,20001));assert sol.success
 xx,yy,vx,vy=sol.y;H=pot(xx,yy)+(vx*vx+vy*vy)/2;ey=(vy*vy+r.w*r.w*yy*yy)/2; i=np.argmax(ey);err=max(abs(H-H[0]));assert err<1e-8
 records.append(dict(x0=x0,y0=y0,peak_fraction=ey[i]/H[0],time=sol.t[i],ledger=err))
pd.DataFrame(records).to_csv('sensitivity.csv',index=False)
print(pd.DataFrame(records).to_string(index=False))
