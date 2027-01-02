import os,sys,json,hashlib,time
import numpy as np
from scipy.fft import fftn,ifftn,fftfreq
from scipy.ndimage import spline_filter,map_coordinates
from scipy.stats import qmc
N=int(sys.argv[1]); dt=float(sys.argv[2]); case=sys.argv[3]; power=int(sys.argv[4]) if len(sys.argv)>4 else 11
out=sys.argv[5] if len(sys.argv)>5 else f'{case}_{N}_{dt}_{power}.json'
nu=.1; H=1.1; horizon=.2; margin=.002; eps=float(case); fixture=json.load(open('constructed.json'))
# All labels, fields and scoring fixed before evolution. Two nested shell centers.
xyz=np.arange(N)*2*np.pi/N
X,Y,Z=np.meshgrid(xyz,xyz,xyz,indexing='ij')
ks=np.rint(fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(ks,ks,ks,indexing='ij')); k2=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<=((N-1)//3)
ki=1j*k
def ft(a):return fftn(a,axes=(-3,-2,-1),workers=2)
def ift(a):return ifftn(a,axes=(-3,-2,-1),workers=2).real
def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def curl(v):return cross(ki,v)
def proj(v):return (v-k*np.sum(k*v,axis=0)/np.where(k2==0,1,k2))*mask
def rhs(v):
 u=ift(v); w=ift(curl(v)); return eps*proj(ft(cross(u,w)))-nu*k2*v,eps*u
def initial_field():
 v=np.zeros((3,N,N,N),complex)
 for K,w,phase in zip(fixture['modes'],fixture['amps'],fixture['phases']):
  K=np.array(K); w=np.array(w); u=-np.cross(K,w)/(K@K)
  coef=u*np.exp(1j*phase)/(2j)*N**3
  v[(slice(None),*tuple(K%N))]+=coef
  v[(slice(None),*tuple(-K%N))]+=coef.conj()
 return proj(v)
# Fixed shell, uniformly volume-weighted Sobol via rejection. Generate nested labels with a common seed.
r=qmc.Sobol(3,scramble=True,seed=20270102).random_base2(power-2)*2-1
centers=np.array(fixture['points'])
pts=np.concatenate([(centers[:,None,:]+h*r[None,:,:]).reshape(-1,3) for h in [.025,.05]])
n=4*len(r)
# cubic periodic interpolation. For velocity stages integrate markers by RK4 with same times.
def sample(a,p):
 a=np.asarray(a); sh=a.shape[:-3]; a=a.reshape((-1,N,N,N)); coord=(p%(2*np.pi)).T*N/(2*np.pi)
 return np.stack([map_coordinates(spline_filter(f,order=3,mode='grid-wrap'),coord,order=3,mode='grid-wrap',prefilter=False) for f in a],axis=1).reshape((len(p),)+sh)
def step(v,p,h):
 k1,u1=rhs(v); l1=sample(u1,p)
 k2,u2=rhs(v+h*k1/2); l2=sample(u2,p+h*l1/2)
 k3,u3=rhs(v+h*k2/2); l3=sample(u3,p+h*l2/2)
 k4,u4=rhs(v+h*k3); l4=sample(u4,p+h*l3)
 return v+h*(k1+2*k2+2*k3+k4)/6,p+h*(l1+2*l2+2*l3+l4)/6
def symmean(w,a):return (w.T@a+a.T@w)/(2*len(w))
def grad(v):return ift(v[:,None]*ki[None])
def matvec(A,w):return np.einsum('nij,nj->ni',A,w)
def diag(v,p,need_b=False):
 vt,u=rhs(v); wh=curl(v); wt=curl(vt)
 w=sample(ift(wh),p); ul=sample(u,p); gw=sample(grad(wh),p)
 A=eps*sample(grad(v),p); S=(A+A.transpose(0,2,1))/2
 a=sample(ift(wt),p)+matvec(gw,ul)
 stretch=matvec(S,w); visc=sample(ift(-nu*k2*wh),p); rem=a-stretch-visc
 den=np.sum(w*w,axis=1); nz=den>1e-24
 parallel=lambda a: w*np.divide(np.sum(w*a,axis=1),den,out=np.zeros_like(den),where=nz)[:,None]
 ap=parallel(a); b=None
 if need_b:
  # Differentiate actual Galerkin RHS, then use full material second derivative at initial positions.
  utt=eps*proj(ft(cross(ift(vt),ift(wh))+cross(ift(v),ift(wt))))-nu*k2*vt
  wtt=curl(utt); ut=eps*sample(ift(vt),p); gwt=sample(grad(wt),p)
  conv=matvec(A,ul)
  quad=np.zeros_like(w)
  for j in range(3):
   for ell in range(3):
    quad+=sample(ift(ki[j]*ki[ell]*wh),p)*ul[:,j,None]*ul[:,ell,None]
  b=sample(ift(wtt),p)+2*matvec(gwt,ul)+matvec(gw,ut+conv)+quad
  Ag=eps*grad(v); q=np.einsum('ijxyz,jixyz->xyz',Ag,Ag)
  qh=ft(q); Hess=ift(-k[:,None]*k[None,:]*qh/np.where(k2==0,1,k2))
  bp=-matvec(sample(Hess,p),w)
  dA=eps*sample(grad(-k2*v),p); dw=sample(ift(-k2*wh),p)
  bvis=nu*(matvec(dA,w)+matvec(A,dw)+sample(ift(-k2*wt),p)+matvec(sample(grad(-k2*wh),p),ul))
  br=b-bp-bvis
 rows=[]
 for j in range(2):
  sl=slice(j*n,(j+1)*n)
  M=lambda p,q:symmean(p[sl],q[sl])
  Bs=M(w,a); I=M(w,ap); O=M(w,a-ap)
  row={'G':(M(w,w)/2).tolist(),'B':Bs.tolist(),'I':I.tolist(),'O':O.tolist(),
       'Is':M(w,parallel(stretch)).tolist(),'Os':M(w,stretch-parallel(stretch)).tolist(),
       'Iv':M(w,parallel(visc)).tolist(),'Ov':M(w,visc-parallel(visc)).tolist(),'R':M(w,rem).tolist(),
       'closure':float(np.max(abs(Bs-I-O))), 'projection':float(np.linalg.norm(M(w,rem))),
       'min_w2':float(den[sl].min())}
  if b is not None:
   row.update(Bp=(M(a,a)+M(w,b)).tolist(),Bpsq=M(a,a).tolist(),Bpp=M(w,bp).tolist(),Bpv=M(w,bvis).tolist(),Bpr=M(w,br).tolist())
   row['jerk_closure']=float(np.max(np.abs(np.array(row['Bp'])-np.array(row['Bpsq'])-np.array(row['Bpp'])-np.array(row['Bpv'])-np.array(row['Bpr']))))

  rows.append(row)
 E=float(np.sum(abs(v)**2)/(2*N**6)); ZZ=float(np.sum(k2*abs(v)**2)/(2*N**6))
 tail=float(np.sum((np.max(abs(k),axis=0)>.8*((N-1)//3))*k2*abs(v)**2)/max(1e-300,np.sum(k2*abs(v)**2)))
 return {'E':E,'Z':ZZ,'tailZ':tail,'div':float(np.max(abs(np.sum(k*v,axis=0)))/N**3),'rows':rows}
v=initial_field(); p=pts.copy()
initial=diag(v,p,True)
# Use initially weakest TWO directions of actual slope B; independent of intensity.
for row in initial['rows']:
 B=np.array(row['B']); Bp=np.array(row['Bp']); vals,vec=np.linalg.eigh(B); Q=vec[:,:2]
 C=Q.T@B@Q; D=Q.T@Bp@Q
 hs=np.arange(0,horizon+1e-9,.005); pred=[float(np.linalg.eigvalsh(C+h*D)[0]) for h in hs]
 # No negative claim on absence. Freeze predicted occurrence for first 0.2 only; target 3 positive nodes.
 status='not_at_risk' if vals[0]>margin else 'abstain'
 hits=[float(hs[i]) for i in range(len(hs)-2) if min(pred[i:i+3])>margin]
 if vals[0]<-margin and vals[2]-vals[1]>margin and hits: status='forecast_event'
 row.update(Q=Q.tolist(),gap=float(vals[2]-vals[1]),forecast=status,linear_event=hits[0] if hits else None,linear_min=pred)
data={'case':case,'N':N,'dt':dt,'power':power,'nu':nu,'physical_amplitude':eps,'normalized_G':True,'horizon':H,'prediction_horizon':horizon,'margin':margin,'initial':initial,'times':[]}
def record(t,raw):
 for i,row in enumerate(raw['rows']):
  Q=np.array(initial['rows'][i]['Q'])
  for key in ['B','I','O','Is','Os','Iv','Ov','R']:
   C=Q.T@np.array(row[key])@Q
   row[key+'plane']=C.tolist();row[key+'eig']=np.linalg.eigvalsh(C).tolist()
 raw['t']=t; data['times'].append(raw)
def save():
 tmp=out+'.tmp';open(tmp,'w').write(json.dumps(data));os.replace(tmp,out)
record(0.,initial);save()
print(case,N,dt,'LOCKED FORECAST',[(r['forecast'],r['linear_event'],r['Beig'],r['gap']) for r in initial['rows']],flush=True)
for it in range(1,round(H/dt)+1):
 v,p=step(v,p,dt)
 if it%max(1,round(.02/dt))==0:
  record(it*dt,diag(v,p,any(abs(it*dt-t)<1e-8 for t in [.5,.6,.7,.74,.76,.78,.88,.90,1.,1.1])));save()
  if it%max(1,round(.2/dt))==0:print(case,N,dt,it*dt,[r['Beig'][0] for r in data['times'][-1]['rows']],flush=True)
print('COMPLETE',case,N,dt,power,flush=True)
