import sys,json
import numpy as np
from scipy import fft
from pathlib import Path
from full import reflect
N=int(sys.argv[1]); stride=int(sys.argv[2]); method=sys.argv[3]; n=N//2; dx=2*np.pi/N; start=2048; mid=2112; end=2176
T=np.loadtxt('times.txt'); ts={2*i:float(T[i]) for i in range(1024,1089)}
for i in range(1024,1088):ts[2*i+1]=(T[i]+T[i+1])/2
cuts=[12,16,20,24]; fracs=[.1,.2,.3]; rows=[]
def load(k,prefix='u'):return np.fromfile(f'parcel/{prefix}_{N}_{k}.f64','<f8').reshape(3,n,n,n)
def density(k):
 vel=load(k); deriv=load(k,'g'); freqs=np.fft.fftfreq(N)*N
 zz,yy,xx=np.meshgrid(freqs,freqs,freqs,indexing='ij',sparse=True); ks=[xx,yy,zz]; kd=[2*np.sin(k*dx/2)/dx for k in ks]
 nyq=(abs(xx)==N/2)|(abs(yy)==N/2)|(abs(zz)==N/2); q=sum(k*k for k in ks); qd=sum(k*k for k in kd)
 def transform(v):
  a=fft.fftn(np.stack([reflect(v[i],i) for i in range(3)]),axes=(-3,-2,-1),norm='forward',workers=3)
  for i in range(3):a[i]*=np.exp(-.5j*dx*ks[i])
  a[:,nyq]=0
  return a
 A=transform(vel); G=transform(deriv)
 def curl(A):return 1j*np.stack([kd[1]*A[2]-kd[2]*A[1],kd[2]*A[0]-kd[0]*A[2],kd[0]*A[1]-kd[1]*A[0]])
 def inv(A):return fft.ifftn(A,axes=(-3,-2,-1),norm='forward',workers=3).real
 W=curl(A); Wd=curl(G); z=float(np.sum(abs(W)**2)/2); result={}
 for c in cuts:
  mask=q>=c*c; w=inv(W*mask); wd=inv(Wd*mask); e=.5*np.sum(w*w,axis=0); ed=np.sum(w*wd,axis=0)
  p=e[:n,:n,:n].copy(); pd=ed[:n,:n,:n].copy(); result[c]=(p,pd,float(e.mean()),float(ed.mean()))
  assert abs(p.mean()-e.mean())<1e-10 and abs(pd.mean()-ed.mean())<1e-10
 return z,result
# conservative finite-volume flux with actual native face velocity. Reflect label at no-flow wall.
def roll_edge(a,axis,step):
 b=np.roll(a,step,axis=axis); s=[slice(None)]*a.ndim;s[axis]=0 if step==1 else -1;b[tuple(s)]=a[tuple(s)];return b

def rhs(c,u):
 d=np.zeros_like(c)
 for i in range(3):
  ax=3-i; cp=roll_edge(c,ax,-1)
  if method=='minmod':
   cm=roll_edge(c,ax,1); d1=c-cm;d2=cp-c
   slope=np.where(d1*d2>0,np.sign(d1)*np.minimum(abs(d1),abs(d2)),0)
   left=c+.5*slope; right=cp-.5*roll_edge(slope,ax,-1)
  else:left=c;right=cp
  a=u[i][None]; flux=a*np.where(a>=0,left,right)
  ss=[slice(None)]*4;ss[ax]=-1;flux[tuple(ss)]=0
  prev=np.roll(flux,1,axis=ax);ss[ax]=0;prev[tuple(ss)]=0
  d-=(flux-prev)/dx
 return d

def record(k,c,u):
 z,o=density(k); dc=rhs(c,u); r={'k':k,'t':ts[k],'Z':z,'min_label':c.min().item(),'max_label':c.max().item(),'max_mass_defect':float(max(abs(c.mean(axis=(1,2,3))-mass))),'rows':[]}
 for ci,cut in enumerate(cuts):
  e,ed,ez,yd=o[cut]
  for fi,f in enumerate(fracs):
   ix=ci*len(fracs)+fi; mark=c[ix]; D=dc[ix]
   eold=float(np.mean(mark*e)); eother=float(np.mean((1-mark)*e)); powerold=float(np.mean(mark*ed)); flowold=float(np.mean(D*e)); oldrate=powerold+flowold; otherrate=float(ed.mean()-oldrate)
   # overlap with top current strongest same volume, fractionally weighted
   top=np.zeros(e.size);top[np.argsort(e.ravel(),kind='stable')[-round(f*e.size):]]=1;top=top.reshape(e.shape)
   r['rows'].append(dict(cut=cut,frac=f,old=eold,other=eother,total=ez,eulerian_old=powerold,label_flux_old=flowold,material_old=oldrate,material_other=otherrate,total_rate=yd,overlap=float(np.mean(mark*top)/mass[ix]),balance_error=float(eold+eother-ez),rate_closure=float(oldrate+otherrate-yd)))
 rows.append(r); print('record',N,stride,method,k,'massdef',r['max_mass_defect'],'minmax',r['min_label'],r['max_label'],flush=True)

z,o=density(start); initial=[]
for cut in cuts:
 e=o[cut][0]
 for frac in fracs:
  a=np.zeros(e.size);a[np.argsort(e.ravel(),kind='stable')[-round(frac*e.size):]]=1;initial.append(a.reshape(e.shape))
c=np.stack(initial);mass=c.mean(axis=(1,2,3));u=load(start);record(start,c,u)
maxcfl=0
for k in range(start,end,stride):
 un=load(k+stride);dt=ts[k+stride]-ts[k];maxcfl=max(maxcfl,float(dt/dx*sum(np.max(abs(a)) for a in u)))
 c1=c+dt*rhs(c,u);c=.5*(c+c1+dt*rhs(c1,un));u=un
 if k+stride in (mid,end):record(k+stride,c,u)
result=dict(N=N,stride=stride,method=method,rows=rows,maxcfl=maxcfl)
for i,r in enumerate(rows):
 for j,x in enumerate(r['rows']):
  p=rows[0]['rows'][j];x.update(delta_old=x['old']-p['old'],delta_other=x['other']-p['other'],delta_total=x['total']-p['total'])
Path(f'advected_{N}_{stride}_{method}.json').write_text(json.dumps(result,indent=2)); print(json.dumps([x for r in rows for x in r['rows'] if x['cut']==16 and x['frac']==.2],indent=2),flush=True)
