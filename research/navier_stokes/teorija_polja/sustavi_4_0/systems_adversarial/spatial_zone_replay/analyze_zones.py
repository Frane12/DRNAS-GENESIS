import os,sys,json,math,hashlib
from pathlib import Path
import numpy as np
from scipy import fft,ndimage
from full import reflect
os.environ['OMP_NUM_THREADS']='1'
N=int(sys.argv[1]); stride=int(sys.argv[2]); P=int(sys.argv[3]) if len(sys.argv)>3 else 40
nu=.002; sub=2; start=1024*sub; end=1088*sub; mid=1056*sub
T=np.loadtxt('times.txt'); ts={2*i:float(T[i]) for i in range(1024,1089)}
for i in range(1024,1088):ts[2*i+1]=(T[i]+T[i+1])/2
# physical z,y,x positions on common grid, offsets fixed pre-analysis
p=np.array(np.meshgrid(*[(np.arange(P)+offset)*2*np.pi/P for offset in (.37,.41,.53)],indexing='ij')).reshape(3,-1)
p0=p.copy(); h=2*np.pi/N

def load(k,prefix='u'):
 n=N//2; a=np.fromfile(f'parcel/{prefix}_{N}_{k}.f64','<f8').reshape(3,n,n,n)
 return np.stack([reflect(a[i],i) for i in range(3)])
def sample_vel(u,p):
 c=p/h-.5
 return np.array([ndimage.map_coordinates(u[i],c-np.eye(3)[2-i,:,None]/2,order=1,mode='grid-wrap',prefilter=False) for i in (2,1,0)])
def obs_scalar(f,p,order=3):
 return ndimage.map_coordinates(f,p/h-.5,order=order,mode='grid-wrap',prefilter=order>1)
def calc(u,g,p):
 freqs=np.fft.fftfreq(N)*N
 zz,yy,xx=np.meshgrid(freqs,freqs,freqs,indexing='ij',sparse=True)
 ks=[xx,yy,zz]; kd=[2*np.sin(k*h/2)/h for k in ks]
 nyq=(abs(xx)==N/2)|(abs(yy)==N/2)|(abs(zz)==N/2)
 q=sum(k*k for k in ks); qd=sum(k*k for k in kd)
 def transform(v):
  a=fft.fftn(v,axes=(-3,-2,-1),norm='forward',workers=3)
  for i in range(3):a[i]*=np.exp(-.5j*h*ks[i])
  z0=float(np.sum(qd*np.sum(abs(a)**2,axis=0))/2)
  a[:,nyq]=0
  return a,z0
 A,zall=transform(u); G,_=transform(g)
 def curl(A):
  return 1j*np.stack([kd[1]*A[2]-kd[2]*A[1],kd[2]*A[0]-kd[0]*A[2],kd[0]*A[1]-kd[1]*A[0]])
 def inv(A):return fft.ifftn(A,axes=(-3,-2,-1),norm='forward',workers=3).real
 W=curl(A); Wd=curl(G); div=float(np.sqrt(np.sum(abs(sum(kd[i]*A[i] for i in range(3)))**2)))
 out={}; vel=sample_vel(u,p)
 for cut in (12,16,20,24):
  mask=q>=cut*cut
  WH=W*mask; WHd=Wd*mask
  w=inv(WH); wdot=inv(WHd); e=.5*np.sum(w*w,axis=0); ed=np.sum(w*wdot,axis=0)
  # derivative of trigonometric curl reconstruction on physical centers
  grad=[np.sum(w*inv(1j*ks[i]*WH),axis=0) for i in (2,1,0)]
  vals=obs_scalar(e,p); fixed=obs_scalar(e,p0); edp=obs_scalar(ed,p); gradp=np.array([obs_scalar(x,p) for x in grad]); adv=np.sum(vel*gradp,axis=0); md=edp+adv
  out[cut]=dict(e=vals,fixed=fixed,ed=edp,adv=adv,md=md,gridmean=float(e.mean()),gridsigned=float(ed.mean()),min_e=float(vals.min()))
 return {'stats':out,'zall_native':zall,'zall_reconstructed':float(np.sum(abs(W)**2)/2),'div':div}

# Three actual checkpoints. Identity tracked via parcels, not coordinate overlap.
obs={}; u=load(start)
obs[start]=calc(u,load(start,'g'),p)
for k in range(start,end,stride):
 un=load(k+stride); dt=ts[k+stride]-ts[k]
 v0=sample_vel(u,p); xm=(p+dt/2*v0)%(2*np.pi)
 vm=.5*(sample_vel(u,xm)+sample_vel(un,xm))
 p=(p+dt*vm)%(2*np.pi);u=un
 if k+stride in (mid,end):
  obs[k+stride]=calc(u,load(k+stride,'g'),p)
  print('checkpoint',N,stride,k+stride,flush=True)
res={'N':N,'stride':stride,'P':P,'nu':nu,'checkpoints':[],'cuts':{}}
for k,v in obs.items():res['checkpoints'].append({'k':k,'t':ts[k],'zall_native':v['zall_native'],'zall_reconstructed':v['zall_reconstructed'],'div':v['div'],'cut_stats':{str(c):{a:j[a] for a in ('gridmean','gridsigned','min_e')} for c,j in v['stats'].items()}})
for cut in (12,16,20,24):
 orig=obs[start]['stats'][cut]['e']; r={}
 for frac in (.10,.20,.30):
  old=np.zeros(len(orig),bool); old[np.argsort(orig,kind='stable')[-round(frac*len(orig)):]]=True
  rows=[]
  for k,o in obs.items():
   x=o['stats'][cut]; e=x['e']; delta=e-orig; top=np.zeros(len(orig),bool);top[np.argsort(e,kind='stable')[-round(frac*len(orig)):]]=True
   topfix=np.zeros(len(orig),bool);topfix[np.argsort(x['fixed'],kind='stable')[-round(frac*len(orig)):]]=True
   rows.append(dict(k=k,t=ts[k],overlap=float(np.mean(top[old])),fixed_overlap=float(np.mean(topfix[old])),e_old=float(np.sum(e[old])/len(e)),e_other=float(np.sum(e[~old])/len(e)),delta_old=float(np.sum(delta[old])/len(e)),delta_other=float(np.sum(delta[~old])/len(e)),delta_total=float(delta.mean()),pos_gain_other_fraction=float(np.maximum(delta[~old],0).sum()/max(np.maximum(delta,0).sum(),1e-300)),material_old=float(np.sum(x['md'][old])/len(e)),material_other=float(np.sum(x['md'][~old])/len(e)),material_total=float(x['md'].mean()),positive_material_other_fraction=float(np.maximum(x['md'][~old],0).sum()/max(np.maximum(x['md'],0).sum(),1e-300)),adv_old=float(np.sum(x['adv'][old])/len(e)),adv_other=float(np.sum(x['adv'][~old])/len(e)),eulerian_old=float(np.sum(x['ed'][old])/len(e)),eulerian_other=float(np.sum(x['ed'][~old])/len(e)),parcel_mean=float(e.mean()),gridmean=x['gridmean'],gridsigned=x['gridsigned']))
  r[str(frac)]=rows
 res['cuts'][str(cut)]=r
Path(f'zone_{N}_{stride}_{P}.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res['cuts']['16']['0.2'],indent=2),flush=True)
