import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,json
from scipy import fft
from pathlib import Path
base=Path(__file__).parent
nu=.02
def engine(n):
 K=(n-1)//3; g=np.rint(np.fft.fftfreq(n)*n)
 z,y,x=np.meshgrid(g,g,g,indexing='ij')
 k=np.stack([x,y,z]);q=np.sum(k*k,axis=0);mask=(np.max(abs(k),axis=0)<=K)&(q>0);Q=np.where(q,q,1)
 def proj(v):return (v-k*np.sum(k*v,axis=0)/Q)*mask
 def F(x):return fft.fftn(x,axes=(-3,-2,-1),norm='forward')
 def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
 def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
 def phys(v):return inv(v),inv(1j*cross(k,v))
 def B(a,b):return proj(F((cross(a[0],b[1])+cross(b[0],a[1]))/2))
 def N(v):
  a,b=phys(v);return proj(F(cross(a,b)))
 def rhs(v):return N(v)-nu*q*v
 def norm(v):return float(np.sqrt(np.sum(abs(v)**2)))
 def Z(v):return float(np.sum(q*abs(v)**2))
 def read(path):
  u=np.zeros((3,n,n,n),complex)
  for line in Path(path).read_text().splitlines():
   x0,y0,z0,*b=line.split();x0,y0,z0=map(int,(x0,y0,z0));b=list(map(float,b));v=np.array([complex(*b[i:i+2]) for i in range(0,6,2)])
   u[:,z0%n,y0%n,x0%n]=v
   if x0!=0:u[:,-z0%n,-y0%n,-x0%n]=np.conj(v)
  return proj(u)
 def jets(u,m):
  v=[u];pv=[phys(u)];prod={}
  def conv(i,j):
   if (i,j) not in prod:prod[i,j]=B(pv[i],pv[j])
   return prod[i,j]
  for j in range(m):
   b=sum((conv(min(i,j-i),max(i,j-i)) for i in range(j+1)))
   vv=(b-nu*q*v[j])/(j+1);v.append(vv);pv.append(phys(vv))
  R=[]
  for j in range(2*m+1):
   b=sum(conv(min(i,j-i),max(i,j-i)) for i in range(max(0,j-m),min(j,m)+1))
   rr=-b+(nu*q*v[j] if j<=m else 0)+((j+1)*v[j+1] if j<m else 0)
   R.append(norm(rr))
  beta=[float(np.sum(np.sqrt(q)*np.sqrt(np.sum(abs(a)**2,axis=0)))) for a in v]
  return v,R,beta
 def bounds(v,R,beta,T):
  w=sum(a*T**j for j,a in enumerate(v));Kint=sum(b*T**(j+1)/(j+1) for j,b in enumerate(beta));rint=sum(b*T**(j+1)/(j+1) for j,b in enumerate(R))
  eta=np.exp(Kint)*rint;err=2*norm(q*w)*eta+float(q[mask].max())*eta**2
  center=Z(w)-Z(v[0]);return {'T':T,'center':center,'error':err,'lo':center-err,'hi':center+err,'eta':eta,'int_strain_upper':Kint,'int_residual_upper':rint,'class':'UP' if center>err else 'DOWN' if center < -err else 'OPEN'}
 return locals()
def main():
 allout=[]
 for n in [24,32]:
  e=engine(n)
  for name in ['severe','negative','median']:
   u=e['read']((base.parent/'normalization_search' if (base.parent/'normalization_search').exists() else base.parent/'normalization-search')/f'{name}.txt');Z0=e['Z'](u)
   # Every bound uses only initial field. Targets and orders fixed before evolving.
   Tlist=[.01,.025,.05,.1,.2,.25]
   rows=[]
   for m in [1,2,4,6]:
    v,R,beta=e['jets'](u,m)
    for T in Tlist:
     r=e['bounds'](v,R,beta,T);r.update(order=m,lower_coeff_defect=max(R[:m]));rows.append(r)
   actual={}
   for dt in [.001,.0005]:
    v=u.copy();t=0
    for target in Tlist:
     while t<target-1e-14:
      h=min(dt,target-t);f=e['rhs'];a=f(v);b=f(v+h*a/2);c=f(v+h*b/2);d=f(v+h*c);v=e['proj'](v+h*(a+2*b+2*c+d)/6);t+=h
     actual.setdefault(target,[]).append(e['Z'](v)-Z0)
   for r in rows:
    a,b=actual[r['T']];r.update(observed=b,dt_defect=abs(b-a),inside=bool(r['lo']<=b<=r['hi']))
   print(n,name,'U0',e['norm'](u)**2,'Z0',Z0,[(m,max([r['T'] for r in rows if r['order']==m and r['class']!='OPEN'],default=0)) for m in [1,2,4,6]],'inside',sum(r['inside'] for r in rows),'/',len(rows),flush=True)
   allout.append({'n':n,'name':name,'U0':e['norm'](u)**2,'Z0':Z0,'rows':rows})
   (base/'results.json').write_text(json.dumps(allout,indent=2))
if __name__=='__main__':main()
