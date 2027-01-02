"""Direct G_B' intensity/angular split through early reopening, no donor decomposition."""
import numpy as np,json,sys,time
from pathlib import Path
src=Path(sys.argv[1]);out=Path(sys.argv[2]);ratio=float(sys.argv[3])
ns={'__file__':str(Path(__file__).resolve().parent/'padded_donor_rate.py')}
prefix=Path(ns['__file__']).read_text().split('rows=[];start')[0];exec(compile(prefix,ns['__file__'],'exec'),ns);globals().update(ns)
def step_only(u,pp,h):
 v0,w,a=ustate(u);u2=u+h*a/2;v2,w,b=ustate(u2);u3=u+h*b/2;v3,w,c=ustate(u3);u4=u+h*c;v4,w,e=ustate(u4)
 p1=ip(v0,pp);p2=ip(v2,pp+h*p1/2);p3=ip(v3,pp+h*p2/2);p4=ip(v4,pp+h*p3)
 return u+h*(a+2*b+2*c+e)/6,pp+h*(p1+2*p2+2*p3+p4)/6
rows=[];Q=None
def sample(t,u,pp):
 global Q
 v,w,ud=ustate(u);wp=ip(w,pp);a=ip(real(curl(ud))+np.sum(grad(curl(u))*v,axis=1),pp)
 w2=np.sum(wp*wp,axis=0);alpha=np.divide(np.sum(wp*a,axis=0),w2,out=np.zeros_like(w2),where=w2>0)
 I=mom(wp,alpha*wp);O=mom(wp,a-alpha*wp);B=mom(wp,a)
 if Q is None:Q=np.linalg.eigh(B[1])[1][:,:2]
 weak=Q.T@B[1]@Q;wi=Q.T@I[1]@Q;wo=Q.T@O[1]@Q;e,V=np.linalg.eigh(weak)
 row=dict(t=t,B=B.tolist(),I=I.tolist(),O=O.tolist(),weak_eigen=e.tolist(),intensity_on_weak_eigen=np.diag(V.T@wi@V).tolist(),angle_on_weak_eigen=np.diag(V.T@wo@V).tolist(),split=float(np.max(abs(B-I-O))))
 rows.append(row)
pp=points;t=0;sample(t,u,pp)
for old in d['rows'][1:]:
 tt=min(old['t'],.075)
 while t<tt-1e-10:
  h=min(dt*ratio,tt-t);u,pp=step_only(u,pp,h);t+=h;sample(t,u,pp)
 if t>=.075-1e-10:break
out.write_text(json.dumps(dict(N=N,dt=dt*ratio,Q=Q.tolist(),rows=rows)))
print(N,dt*ratio,len(rows),'closure',max(x['split'] for x in rows),flush=True)
