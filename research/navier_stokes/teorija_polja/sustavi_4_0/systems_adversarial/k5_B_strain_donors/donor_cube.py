"""One physical K5 evolution, complementary transported vorticity labels.
Source-labelled Biot-Savart strain, not independent NS evolutions.
Usage: python donor.py k64.json result.json
"""
import numpy as np,json,sys,time
from pathlib import Path
from scipy.integrate import simpson
src=Path(sys.argv[1]);out=Path(sys.argv[2]);d=json.load(open(src));N=d['N'];dt=d['dt'];root=Path(__file__).resolve().parent
argv=sys.argv;sys.argv=['k5_history.py',str(N),str(dt),'/tmp/no_history_output.json']
prefix=(root/'k5_history.py').read_text().split('q,S=makeq(u);old=')[0]
ns={'__file__':str(root/'k5_history.py')};exec(compile(prefix,'k5_history.py','exec'),ns);sys.argv=argv
globals().update({k:ns[k] for k in ['u','m','points','lab','weights','nu','k','k2','shape','ip','grad','real','hat','curl','project','ustate','makeq','zval','advect_mask','inv','center','x','y','z']})
# Original soft masks and independent tighter/looser family.
r=sum(1-np.cos(a-b) for a,b in zip([x,y,z],center))
def mask_family(scale):
 a=.8*np.exp(-r/(.17*scale));b=.8*np.exp(-r/(.72*scale));return np.array([a,b-a,1-b])
def cubical_mask(width):
 ds=[abs((a-b+np.pi)%(2*np.pi)-np.pi) for a,b in zip([x,y,z],center)]
 def cube(radius):
  v=np.ones_like(x)
  for delta in ds:
   t=np.clip((radius+width-delta)/(2*width),0,1)
   v*=t*t*(3-2*t)
  return v
 a=cube(.4);b=cube(1.2);return np.array([a,b-a,1-b])
masks=np.stack([cubical_mask(.13),cubical_mask(.25)])
wlab=np.stack([weights*(lab==j) for j in range(3)])
def mom(x,y):
 M=np.einsum('rn,in,jn->rij',wlab,x,y,optimize=True);return (M+M.swapaxes(-1,-2))/2
def step(st,h):
 u,m,pp=st
 v0,w,a=ustate(u);u2=u+h*a/2;v2,w,b=ustate(u2);u3=u+h*b/2;v3,w,c=ustate(u3);u4=u+h*c;v4,w,e=ustate(u4)
 p1=ip(v0,pp);p2=ip(v2,pp+h*p1/2);p3=ip(v3,pp+h*p2/2);p4=ip(v4,pp+h*p3)
 un=u+h*(a+2*b+2*c+e)/6
 mn=np.stack([advect_mask(mm,h,v3,real(un)) for mm in m])
 return un,mn,pp+h*(p1+2*p2+2*p3+p4)/6
def ipmat(a,p):return ip(a.reshape(-1,*shape),p).reshape(*a.shape[:-3],p.shape[1])
rows=[];start=time.monotonic()
def sample(t,st,old):
 u,m,pp=st;v,w,ud=ustate(u);A=grad(u);S=(A+A.swapaxes(0,1))/2;wp=ip(w,pp);Sp=ipmat(S,pp)
 full=mom(wp,np.einsum('ijn,jn->in',Sp,wp))
 G=mom(wp,wp)/2
 result=[];errs=[]
 for mu in m:
  donor=[];total=np.zeros_like(S)
  for mj in mu:
   # projection/mode mask is linear; sum of all strains is exact resolved strain
   vj=curl(hat(mj*w))*inv;Aj=grad(vj);Sj=(Aj+Aj.swapaxes(0,1))/2;total+=Sj
   Sjp=ipmat(Sj,pp);donor.append(mom(wp,np.einsum('ijn,jn->in',Sjp,wp)))
  result.append(np.array(donor).tolist());errs.append([float(np.max(abs(total-S))),float(np.max(abs(np.sum(donor,axis=0)-full)))])
 row=dict(t=t,Z=zval(u),G=G.tolist(),stretch=full.tolist(),donor=result,errors=errs,volumes=m.mean(axis=(-3,-2,-1)).tolist(),event=0 if old is None else old['event'])
 if old is not None:
  row['archive_error']=float(np.max(abs(G-np.array(old['particle_G']))))
  print(N,round(t,5),'G err',row['archive_error'],'B trace',np.trace(np.array(result)[0,:,1],axis1=-2,axis2=-1).round(5),'sec',round(time.monotonic()-start,1),flush=True)
 rows.append(row);out.write_text(json.dumps(dict(N=N,dt=dt,nu=nu,scales=[.13,.25],rows=rows)))
st=(u,masks,points);t=0;archive=d['rows'];sample(t,st,archive[0])
for old in archive[1:]:
 tt=old['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);st=step(st,h);t+=h
  if abs(t-tt)<1e-10:sample(t,st,old)
print('COMPLETE',N,len(rows),t,flush=True)
