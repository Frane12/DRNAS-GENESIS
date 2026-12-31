import sys,json,time
import numpy as np
from scipy import fft
from pathlib import Path
N=int(sys.argv[1]); method=sys.argv[2]; n=N//2; nu=.002; dx=2*np.pi/N; start=2048; end=2176; mid=2112; cut=16
T=np.loadtxt('times.txt'); ts={2*i:float(T[i]) for i in range(1024,1089)}
for i in range(1024,1088):ts[2*i+1]=(T[i]+T[i+1])/2
# Actual saved fields. All spatial inner products are octant means (even scalar parity).
def uload(k,j):
 p=f'parcel/u_{N}_{k}.f64' if j==0 else f'stages/u_{N}_{k}_{j}.f64'
 return np.fromfile(p,'<f8').reshape(3,n,n,n)
def pload(k,j):return np.fromfile(f'stages/p_{N}_{k}_{j}.f64','<f8').reshape(n,n,n)
def shift(a,axis,step):
 b=np.roll(a,step,axis=axis); s=[slice(None)]*a.ndim;s[axis]=0 if step==1 else -1;b[tuple(s)]=a[tuple(s)];return b
# Orthogonal MAC eigenbasis, matching periodic reflected field: DST-I normal, DCT-II tangent.
Q=[]; masks=[]
for i in range(3):
 ax=2-i; k=[np.arange(n) if j!=ax else np.arange(1,n) for j in range(3)]; z,y,x=np.meshgrid(*k,indexing='ij',sparse=True)
 Q.append(sum((2*np.sin(dx*a/2)/dx)**2 for a in (z,y,x)));masks.append(z*z+y*y+x*x>=cut*cut)
def trans(u):
 out=[]
 for i in range(3):
  ax=2-i; sel=[slice(None)]*3;sel[ax]=slice(0,n-1);a=fft.dst(u[i][tuple(sel)],type=1,axis=ax,norm='ortho',workers=2)
  for j in range(3):
   if j!=ax:a=fft.dct(a,type=2,axis=j,norm='ortho',workers=2)
  out.append(a)
 return out
def inv(a):
 out=np.zeros((3,n,n,n))
 for i in range(3):
  ax=2-i;b=a[i]
  for j in range(3):
   if j!=ax:b=fft.idct(b,type=2,axis=j,norm='ortho',workers=2)
  b=fft.idst(b,type=1,axis=ax,norm='ortho',workers=2);sel=[slice(None)]*3;sel[ax]=slice(0,n-1);out[i][tuple(sel)]=b
 return out
def div_rms(w):
 d=np.zeros((n,n,n))
 for i in range(3):
  ax=2-i; prev=np.roll(w[i],1,axis=ax);ss=[slice(None)]*3;ss[ax]=0;prev[tuple(ss)]=0;d+=(w[i]-prev)/dx
 return float(np.sqrt(np.mean(d*d)))
# One actual projected-source contraction, spatially allocated by the same conservative flux convention.
def stress(u,w):
 p=np.zeros((n,n,n))
 for l in range(3):
  axl=2-l
  for r in range(3):
   axr=2-r; fl=(shift(w[l],axr,-1)-w[l])*(u[l]+shift(u[l],axr,-1))*(u[r]+shift(u[r],axl,-1))/(4*dx)
   if l==r:
    # Normal component lives on faces; lower boundary contribution is the cell-center flux between face 0 and face 1.
    sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0;p+=np.roll(fl,1,axis=axl);sl[axl]=0;p[tuple(sl)]+=w[l][tuple(sl)]*u[l][tuple(sl)]**2/(4*dx)
   else:
    sl=[slice(None)]*3;sl[axl]=-1;fl[tuple(sl)]=0;sl=[slice(None)]*3;sl[axr]=-1;fl[tuple(sl)]=0
    p+=.25*(fl+np.roll(fl,1,axis=axl)+np.roll(fl,1,axis=axr)+np.roll(np.roll(fl,1,axis=axl),1,axis=axr))
 return p
def pressure(p,w):
 out=np.zeros((n,n,n))
 for i in range(3):
  ax=2-i;v=-w[i]*(shift(p,ax,-1)-p)/dx;out+=.5*(v+np.roll(v,1,axis=ax))
 return out
# For same material identity start with old top20% from the full MAC-centered curl exactly as previous test.
def init_marker(u):
 from full import reflect
 z,y,x=np.meshgrid(*([np.fft.fftfreq(N)*N]*3),indexing='ij',sparse=True);ks=[x,y,z];kd=[2*np.sin(k*dx/2)/dx for k in ks]
 mask=sum(k*k for k in ks)>=cut*cut; nyq=(abs(x)==N/2)|(abs(y)==N/2)|(abs(z)==N/2)
 a=fft.fftn(np.stack([reflect(u[i],i) for i in range(3)]),axes=(-3,-2,-1),norm='forward',workers=3)
 for i in range(3):a[i]*=np.exp(-.5j*dx*ks[i])
 a[:,nyq]=0
 w=1j*np.stack([kd[1]*a[2]-kd[2]*a[1],kd[2]*a[0]-kd[0]*a[2],kd[0]*a[1]-kd[1]*a[0]])*mask
 wp=fft.ifftn(w,axes=(-3,-2,-1),norm='forward',workers=3).real;e=.5*np.sum(wp*wp,axis=0)[:n,:n,:n];c=np.zeros(e.size);c[np.argsort(e.ravel(),kind='stable')[-round(.2*e.size):]]=1
 return c.reshape(e.shape),float(e.mean()),float(e.ravel()[c>0].sum()/e.sum())
def label_rhs(c,u):
 d=np.zeros_like(c)
 for i in range(3):
  ax=2-i; cp=shift(c,ax,-1)
  if method=='minmod':
   cm=shift(c,ax,1);d1=c-cm;d2=cp-c;slope=np.where(d1*d2>0,np.sign(d1)*np.minimum(abs(d1),abs(d2)),0);left=c+.5*slope;right=cp-.5*shift(slope,ax,-1)
  else:left=c;right=cp
  a=u[i];fl=a*np.where(a>=0,left,right);sl=[slice(None)]*3;sl[ax]=-1;fl[tuple(sl)]=0;prev=np.roll(fl,1,axis=ax);sl[ax]=0;prev[tuple(sl)]=0;d-=(fl-prev)/dx
 return d

def heat_pol(q,dt):
 x=nu*q*dt; return 1-x+x*x/2-x*x*x/6
A0=trans(uload(start,0)); Ae=trans(uload(end,0)); dts=[ts[k+1]-ts[k] for k in range(start,end)];prod=[np.ones_like(q) for q in Q];minR=1.
for dt in dts:
 for i in range(3):
  R=heat_pol(Q[i],dt);minR=min(minR,float(R.min()));prod[i]*=R
assert minR>0
old=[prod[i]*A0[i]*masks[i] for i in range(3)];aend=[Ae[i]*masks[i] for i in range(3)];fresh=[aend[i]-old[i] for i in range(3)];oldo=[np.exp(-nu*Q[i]*(ts[end]-ts[start]))*A0[i]*masks[i] for i in range(3)]
Z=lambda a:sum(float(np.sum(q*v*v)) for q,v in zip(Q,a))/(2*n**3)
inner=lambda a,b:sum(float(np.sum(q*v*w)) for q,v,w in zip(Q,a,b))/n**3
startZ=Z([a*m for a,m in zip(A0,masks)]);endZ=Z(aend);oldZ=Z(old);freshZ=Z(fresh);cross=inner(old,fresh);assert abs(endZ-oldZ-freshZ-cross)<1e-14
# w_case = L old (cross) and L f / 2 (fresh square). The total test recovers signed fresh contribution.
Wfinal=[[Q[i]*old[i] for i in range(3)],[.5*Q[i]*fresh[i] for i in range(3)]];W=[[prod[i]*t[i] for i in range(3)] for t in Wfinal]
c,checkZ,init_share=init_marker(uload(start,0));mass=float(c.mean());assert abs(checkZ-startZ)<1e-10,(checkZ,startZ)
# Check the local stress formula against previously verified full periodic receiver at t0.
prev=json.load(open(f'source_{N}_1_minmod.json'))['rows'][0]['rows'][1]
w0=inv([Q[i]*A0[i]*masks[i] for i in range(3)]);p0=stress(uload(start,0),w0);r0=pressure(pload(start,0),w0)
assert abs(float(p0.mean())-prev['source_total'])<1e-10,(p0.mean(),prev['source_total']);assert abs(float(np.mean(c*p0))-prev['source_old'])<1e-10
assert abs(float(np.mean(c*r0))-prev['pressure_old'])<1e-10
rows=[];maxdiv=0.;masserr=0.;minc=1.;maxc=0.;maxp=0.
for ki,k in enumerate(range(start,end)):
 dt=dts[ki];a=[1-nu*q*dt for q in Q];R=[heat_pol(q,dt) for q in Q];W=[[W[j][i]/R[i] for i in range(3)] for j in range(2)]
 u0=uload(k,0);u1=uload(k,1);u2=uload(k,2);c1=c+dt*label_rhs(c,u0);c2=.75*c+.25*(c1+dt*label_rhs(c1,u1));c3=(c+2*(c2+dt*label_rhs(c2,u2)))/3
 for cc in (c,c1,c2,c3):masserr=max(masserr,abs(float(cc.mean())-mass));minc=min(minc,float(cc.min()));maxc=max(maxc,float(cc.max()))
 result=np.zeros((2,4));pall=np.zeros((2,2))
 for stage,(u,cc,factor) in enumerate(((u0,c,[v*v*dt/6 for v in a]),(u1,c1,[v*dt/6 for v in a]),(u2,c2,[np.full_like(v,2*dt/3) for v in a]))):
  pr=pload(k,stage)
  for j in range(2):
   w=inv([W[j][i]*factor[i] for i in range(3)]);maxdiv=max(maxdiv,div_rms(w));ps=stress(u,w);pp=pressure(pr,w);maxp=max(maxp,abs(float(pp.mean())))
   result[j]+=np.array([np.mean(cc*ps),np.mean((1-cc)*ps),np.mean(cc*pp),np.mean((1-cc)*pp)])
 c=c3
 rows.append({'k':k,'t':ts[k],'dt':dt,'cross':result[0].tolist(),'fresh_square':result[1].tolist()})
 if (k+1)%32==0:print('step',N,method,k+1,flush=True)
res=np.array([[r['cross'],r['fresh_square']] for r in rows]);sums=res.sum(axis=0);half=[res[:64].sum(axis=0).tolist(),res[64:].sum(axis=0).tolist()]
# Total projected work includes pressure (global cancels). Exact discrete algebra should close to roundoff.
closure=[float(sums[0].sum()-cross),float(sums[1].sum()-freshZ)]
report=dict(N=N,method=method,cut=cut,t0=ts[start],t1=ts[end],startZ=startZ,endZ=endZ,oldZ=oldZ,old_expZ=Z(oldo),freshZ=freshZ,cross=cross,net=endZ-startZ,heat_loss=oldZ-startZ,fresh_total=endZ-oldZ,stage_sums={'cross':sums[0].tolist(),'fresh_square':sums[1].tolist(),'total':sums.sum(axis=0).tolist()},stage_order=['stress_old','stress_other','pressure_old','pressure_other'],half_sums=half,closure=closure,max_pressure_total=maxp,max_adjoint_div=maxdiv,label_mass=mass,label_initial_Z_share=init_share,label_mass_error=masserr,label_min=minc,label_max=maxc,min_R=minR,rows=rows)
Path(f'adjoint_{N}_{method}.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k!='rows'},flush=True)
