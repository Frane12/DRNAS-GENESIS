import sys,json,numpy as np
from pathlib import Path
from operator_model import Model
from scipy.linalg import eigh

def run(case,shell,dt):
 M=Model(shell,1); c=M.start(case); A,_=M.operator(c); H=(A+A.conj().T)/2; n=eigh(H)[1][:,-1]; n0=n.copy(); v=n.copy(); rows=[]; integ=np.zeros(3)
 def rhs(c,v):
  A,_=M.operator(c); return M.rhs(c),A@v
 def metrics(c,v):
  A,_=M.operator(c); H=(A+A.conj().T)/2; J=(A-A.conj().T)/2; dc=M.rhs(c); B,_=M.operator(dc); B=B+np.diag(M.diff); Hd=(B+B.conj().T)/2; n=v/np.linalg.norm(v); g=np.vdot(n,H@n).real; terms=np.array([np.vdot(n,Hd@n).real,2*(np.linalg.norm(H@n)**2-g*g),np.vdot(n,(H@J-J@H)@n).real]); return g,terms
 g,terms=metrics(c,v); g0=g
 for i in range(round(1/dt)):
  a,p=rhs(c,v);b,q=rhs(c+dt*a/2,v+dt*p/2);d,r=rhs(c+dt*b/2,v+dt*q/2);e,s=rhs(c+dt*d,v+dt*r);c+=dt*(a+2*b+2*d+e)/6;v+=dt*(p+2*q+2*r+s)/6; gn,tn=metrics(c,v);integ+=dt*(terms+tn)/2;g,terms=gn,tn
 return dict(case=case,shell=shell,dt=dt,g0=g0,g1=g,terms=integ.tolist(),residual=float(g-g0-integ.sum()),amplitude=float(np.linalg.norm(v)))
if __name__=='__main__':
 out=[run(c,s,d) for c in ['witness','minuswitness'] for s in [6,9] for d in [.025,.0125]];print(json.dumps(out,indent=2));open(Path(__file__).with_name('results.json'),'w').write(json.dumps(out,indent=2))
