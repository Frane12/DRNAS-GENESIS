"""Homogeneous dust + canonical scalar, physical Jordan metric A^2 g_E.
Numerical result only. 8*pi*G_E=c=1; H_E(0)=-1. N=-log(a_E)."""
import argparse,json,math,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
S6=math.sqrt(6); S32=math.sqrt(1.5)
def solve(task,method='DOP853',budget=2000,seconds=20):
 b=float(task['beta']);k=float(task['kappa']);end=float(task.get('N',12));n=int(task.get('samples',1201))
 if not all(map(math.isfinite,[b,k,end])) or abs(b)>1 or not 0<=k<=3 or not 0<end<=16 or not 3<=n<=min(budget,5001):raise ValueError('range or budget')
 started=time.monotonic()
 def rhs(N,y):
  if time.monotonic()-started>seconds:raise TimeoutError('budget')
  p,w,h,t,j=y;x=math.tanh(w);L=b*p+k*p*p/2
  return [-S6*x,1.5*x+S32*(b+k*p),1.5*(1+x*x),math.exp(-h),math.exp(L-h)]
 sol=solve_ivp(rhs,(0,end),[0,0,0,0,0],method=method,dense_output=True,rtol=2e-11,atol=2e-13)
 if not sol.success:raise RuntimeError(sol.message)
 N=np.linspace(0,end,n);p,w,h,t,j=sol.sol(N);x=np.tanh(w);alpha=b+k*p;L=b*p+k*p*p/2;B=1+S6*alpha*x
 residual=2*h-2*(np.logaddexp(w,-w)-math.log(2))-3*N-L
 def bfun(z):
  pp,ww,*_=sol.sol(z);return 1+S6*(b+k*pp)*math.tanh(ww)
 def at(z):
  pp,ww,hh,tt,jj=map(float,sol.sol(z));xx=math.tanh(ww);al=b+k*pp;ll=b*pp+k*pp*pp/2;bb=1+S6*al*xx;xn=(1-xx*xx)*(1.5*xx+S32*al);bn=S6*(-S6*k*xx*xx+al*xn);hn=1.5*(1+xx*xx);ln=-S6*al*xx
  Kfactor=12*((bb*bb-(hn-ln)*bb-bn)**2+bb**4)
  return dict(N=z,t_E=tt,t_J=jj,a_J=math.exp(ll-z),F=math.exp(-2*ll),H_J=-math.exp(hh-ll)*bb,K_J=math.exp(4*(hh-ll))*Kfactor,K_J_over_F2=math.exp(4*hh)*Kfactor,rho_J=3*math.exp(3*(z-ll)),H_E=-math.exp(hh))
 roots=[]
 for i in range(n-1):
  if B[i]>0 and B[i+1]<=0:
   root=at(brentq(bfun,N[i],N[i+1],xtol=1e-13));root["H_J"]=0.0;roots.append(root)
 return dict(status='NUMERICAL',task=dict(beta=b,kappa=k,N=end,samples=n),method=method,bounces=roots,final=at(end),max_log_dust_residual=float(np.max(np.abs(residual))),samples=[at(float(z)) for z in np.linspace(0,end,25)])
def audit(task,cert,seconds,budget):
 r=solve(task,'Radau',budget,seconds);assert cert['task']==r['task'];assert len(cert['bounces'])==len(r['bounces']);assert len(cert['samples'])==len(r['samples']);assert r['max_log_dust_residual']<1e-6
 for a,b in zip(cert['samples']+cert['bounces']+[cert['final']],r['samples']+r['bounces']+[r['final']]):
  assert set(a)==set(b)
  for k in a:assert math.isclose(a[k],b[k],rel_tol=3e-7,abs_tol=0.0 if k in ("F","a_J","K_J","K_J_over_F2","rho_J") else 3e-8), (k,a[k],b[k])
 return dict(status='VERIFIED_NUMERICAL',method='Radau',bounces=len(r['bounces']),dust_residual=r['max_log_dust_residual'])
def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();task=json.loads(Path(a.task).read_text())
 try:r=audit(task,json.loads(Path(a.audit).read_text()),a.seconds,a.budget) if a.audit else solve(task,budget=a.budget,seconds=a.seconds)
 except (AssertionError,ValueError,TimeoutError,RuntimeError,KeyError) as e:r=dict(status='REJECTED',reason=str(e))
 print(json.dumps(r,indent=2,allow_nan=False));return int(r['status']=='REJECTED')
if __name__=='__main__':raise SystemExit(main())
