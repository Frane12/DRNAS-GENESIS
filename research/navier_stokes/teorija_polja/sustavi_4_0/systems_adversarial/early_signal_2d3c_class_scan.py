import numpy as np
from scipy.integrate import solve_ivp
# Full unforced periodic NS on invariant 2D3C class u=(A e^-νt sin y,0, w(x,y,t)); p=constant.
# w=Re sum_{k>0,m} a_{km}(t) exp(i(kx+my)). Real amplitudes suffice.
def run(A,nu,ks,coeff,M=48,T=25,dt=.025,tol=2e-10):
 m=np.arange(-M,M+1);k=np.array(ks)[:,None];q=k*k+m*m; a=np.zeros(q.shape)
 for i,d in enumerate(coeff):
  for j,v in d.items():a[i,M+j]=v
 def diff(a):
  b=np.zeros_like(a);b[:,1:]+=a[:,:-1];b[:,:-1]-=a[:,1:];return b
 def rhs(t,a):
  a=a.reshape(q.shape);return (-nu*q*a-.5*A*np.exp(-nu*t)*k*diff(a)).ravel()
 ts=np.arange(0,T+dt/2,dt);sol=solve_ivp(rhs,[0,T],a.ravel(),t_eval=ts,method='DOP853',rtol=tol,atol=tol*1e-2);assert sol.success
 a=sol.y.T.reshape(len(ts),*q.shape);Z=[];Y=[];D=[];E=[];F=[];tail=[]
 for t,x in zip(ts,a):
  s=A*np.exp(-nu*t);v=rhs(t,x).reshape(q.shape);j=rhs(t,v).reshape(q.shape)+.5*nu*s*k*diff(x);zz=s*s/4+np.sum(q*x*x)/4;yy=-nu*s*s/2+np.sum(q*x*v)/2;dd=nu*nu*s*s+np.sum(q*(v*v+x*j))/2;Z.append(zz);Y.append(yy);D.append(dd);E.append(s*s/4+np.sum(x*x)/4);F.append(zz*dd-2*yy*yy);tail.append(np.sum(x[:,[0,-1]]**2))
 return ts,np.array(Z),np.array(Y),np.array(D),np.array(F),np.array(E),max(tail)
def events(r):
 t,Z,Y,Q,F,E,tail=r;pos=Y>1e-8;ix=np.where(np.diff(np.r_[False,pos,False].astype(int))!=0)[0].reshape(-1,2);ans=[]
 def cross(x,a,b,sgn):
  return [float(t[i]-x[i]*(t[i+1]-t[i])/(x[i+1]-x[i])) for i in range(a,b-1) if (x[i]*sgn<0 and x[i+1]*sgn>=0)]
 for a,b in ix:
  if Y[a:b].max()<1e-5:continue
  ans.append(dict(start=float(t[a]),end=float(t[b-1]),startF=float(F[a]),startQ=float(Q[a]),downs=cross(F,a,b,-1),ups=cross(F,a,b,1),turns=cross(Q,a,b,-1)))
 return ans
if __name__=='__main__':
 rng=np.random.default_rng(20261230);specs=[(2,.004,[1],[{0:1,1:-.5}]),(2,.01,[1],[{0:1}]),(2,.01,[1,3],[{0:1},{0:.3}])]
 for i in range(24):
  A=float(rng.choice([.7,1.,2.,3.]));nu=float(rng.choice([.004,.01,.025]));ks=[1,2,4];coeff=[{j:float(rng.normal(scale=.5/(k**.5))) for j in range(-2,3)}for k in ks];specs.append((A,nu,ks,coeff))
 out=[]
 for i,spec in enumerate(specs):
  r=run(*spec);ev=events(r);out.append((spec,ev));print(i,'initial',r[2][0],r[3][0],r[4][0],'events',ev,'tail',r[-1],flush=True)
  if any(e['ups'] or len(e['turns'])>1 for e in ev):print('RETURN CONFIG',repr(spec),flush=True)
 import pickle;pickle.dump(out,open('/tmp/classscan/specs.pkl','wb'))
