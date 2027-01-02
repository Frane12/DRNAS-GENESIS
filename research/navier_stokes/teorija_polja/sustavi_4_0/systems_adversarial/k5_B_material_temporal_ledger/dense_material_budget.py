"""Dense replay of archived, accepted RK4 steps with the same original Sobol particles.
No feedback cohort reintegration. Independent advected Gauss-face flux of enstrophy Gram.
"""
import numpy as np,json,sys,time
from pathlib import Path
src=Path(sys.argv[1]);out=Path(sys.argv[2]);d=json.load(open(src));N=d['N'];dt=d['dt'];root=Path(__file__).resolve().parent
archive=d['rows']
# Import only definitions, preserving original initialization and interpolation.
argv=sys.argv;sys.argv=['k5_history.py',str(N),str(dt),'/tmp/no_history_output.json']
prefix=(root/'k5_history.py').read_text().split('q,S=makeq(u);old=')[0]
ns={'__file__':str(root/'k5_history.py')};exec(compile(prefix,'k5_history.py','exec'),ns);sys.argv=argv
u=ns['u'];points=ns['points'];centre=ns['center'];lab=ns['lab'];weights=ns['weights'];nu=ns['nu'];k=ns['k'];k2=ns['k2'];shape=ns['shape'];ip=ns['ip'];grad=ns['grad'];real=ns['real'];hat=ns['hat'];curl=ns['curl'];project=ns['project'];ustate=ns['ustate'];makeq=ns['makeq'];pressure_fields=ns['pressure_fields'];zval=ns['zval']
wlab=np.stack([weights*(lab==j) for j in range(3)])
# Gauss nodes on each face, both the A cube and the outer A+B cube.
fs=[];fn=[];fmeta=[]
for order in [12,20]:
 c,w=np.polynomial.legendre.leggauss(order); c1,c2=np.meshgrid(c,c,indexing='ij')
 for radius in [.4,1.2]:
  for ax in range(3):
   for sign in [-1,1]:
    ij=[j for j in range(3) if j!=ax]
    pos=np.empty((3,order**2));pos[ax]=sign*radius;pos[ij[0]]=radius*c1.ravel();pos[ij[1]]=radius*c2.ravel();pos+=centre[:,None]
    normals=np.zeros_like(pos);normals[ax]=sign*(radius**2*np.outer(w,w).ravel())/(2*np.pi)**3
    fs.append(pos);fn.append(normals);fmeta.extend([(order,radius)]*(order**2))
fp=np.concatenate(fs,axis=1);normal=np.concatenate(fn,axis=1);fmeta=np.array(fmeta)
def ipmat(a,p):return ip(a.reshape(-1,*shape),p).reshape(*a.shape[:-3],p.shape[1])
def rhs(st):
 u,p,f,n=st;v,w,ud=ustate(u);A=grad(u)
 return ud,ip(v,p),ip(v,f),-np.einsum('jin,jn->in',ipmat(A,f),n)
def step(st,h):
 k1=rhs(st);k2=rhs(tuple(a+h*b/2 for a,b in zip(st,k1)));k3=rhs(tuple(a+h*b/2 for a,b in zip(st,k2)));k4=rhs(tuple(a+h*b for a,b in zip(st,k3)))
 return tuple(a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(st,k1,k2,k3,k4))
def mom(x,y):
 m=np.einsum('rn,in,jn->rij',wlab,x,y,optimize=True)
 return (m+m.swapaxes(-1,-2))/2
def trace(m):return np.trace(m,axis1=-2,axis2=-1).tolist()
rows=[];start=time.monotonic()
def sample(t,st,old=None):
 u,p,f,n=st;v,w,ud=ustate(u);q,S,qd,A=makeq(u,ud);_,hw=pressure_fields(q,S,w)
 wh=curl(u);gwh=grad(wh);wt=real(curl(ud));a=wt+np.sum(gwh*v,axis=1)
 wp=ip(w,p);ap=ip(a,p);lapw=real(-k2*wh);gp=ipmat(gwh,p)
 G=mom(wp,wp)/2;B=mom(wp,ap);stretch=mom(wp,np.einsum('ijn,jn->in',ipmat(S,p),wp));visc=nu*mom(wp,ip(lapw,p));diss=-nu*sum(mom(gp[:,i],gp[:,i]) for i in range(3))
 flux_vol=visc-diss;defect=B-stretch-visc
 # independent surface quadratures, volume normalizations identical to Sobol weights
 wf=ip(w,f);gf=ipmat(gwh,f);force=np.einsum('ijn,jn->in',gf,n);density=nu*np.einsum('in,jn->ijn',wf,force);density=(density+density.swapaxes(0,1))/2
 face=[]
 for order in [12,20]:
  inner=density[..., (fmeta[:,0]==order)&(fmeta[:,1]==.4)].sum(axis=-1)
  outer=density[..., (fmeta[:,0]==order)&(fmeta[:,1]==1.2)].sum(axis=-1)
  face.append(np.array([inner,outer-inner,-outer]))
 face=np.array(face)
 # Full B' from actual material jet, as in history.py.
 u2=project(hat(np.cross(real(ud),w,axisa=0,axisb=0,axisc=0)+np.cross(v,wt,axisa=0,axisb=0,axisc=0)))-nu*k2*ud
 acc=real(ud)+np.einsum('ij...,j...->i...',A,v)
 beta=real(curl(u2))+2*np.sum(grad(curl(ud))*v,axis=1)+np.sum(gwh*acc,axis=1)
 for i in range(3):
  for j in range(i,3):beta+=(1 if i==j else 2)*v[i]*v[j]*real(-k[i]*k[j]*wh)
 lapS=real(-k2*hat(S));DtLapw=real(-k2*curl(ud))+np.sum(grad(-k2*wh)*v,axis=1)
 bv=nu*(np.einsum('ij...,j...->i...',lapS,w)+np.einsum('ij...,j...->i...',S,lapw)+DtLapw)
 aa=mom(ap,ap); Bprime=aa+mom(wp,ip(beta,p)); Bpvisc=mom(wp,ip(bv,p)); Bppressure=-mom(wp,ip(hw,p)); Bpproj=Bprime-aa-Bpvisc-Bppressure
 row=dict(t=t,event=0 if old is None else old['event'],archive_node=old is not None,Z=zval(u),G=G.tolist(),B=B.tolist(),Bstretch=stretch.tolist(),Bdiss=diss.tolist(),Bflux_volume=flux_vol.tolist(),Bflux_face=face.tolist(),Bvisc=visc.tolist(),Bprojection=defect.tolist(),Bprime=Bprime.tolist(),Bprime_aa=aa.tolist(),Bprime_visc=Bpvisc.tolist(),Bprime_pressure=Bppressure.tolist(),Bprime_projection=Bpproj.tolist())
 if old is not None:
  row['archive_replay']={k:float(np.max(abs(np.array(row[k])-np.array(old[ref]))))for k,ref in [('G','particle_G'),('B','particle_B'),('Bprime','particle_Bprime'),('Bprime_aa','particle_Bprime_aa'),('Bprime_visc','particle_Bprime_visc')]}
  row['archive_replay']['pressure']=float(np.max(abs(Bppressure-np.array(old['particle_pressure_tensor'])[-1])))
  row['archive_replay']['Z']=abs(row['Z']-old['Z'])
  print(N,'t',round(t,6),'archive_err',max(row['archive_replay'].values()),'B stretch/diss/flux/proj',np.round([np.trace(x[1]) for x in [stretch,diss,flux_vol,defect]],5),'B face',np.round([np.trace(f[1]) for f in face],5),'secs',round(time.monotonic()-start,1),flush=True)
 rows.append(row);out.write_text(json.dumps(dict(N=N,dt=dt,nu=nu,rows=rows)))
st=(u,points,fp,normal);t=0
sample(t,st,archive[0])
for old in archive[1:]:
 tt=old['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);st=step(st,h);t+=h
  sample(t,st,old if abs(t-tt)<1e-10 else None)
print('COMPLETE',N,len(rows),t,flush=True)
