from solver import *

from scipy.optimize import brentq
def refine(case,source=None,fields=None):
 p=pathlib.Path(fields) if fields else ROOT/'fields'/case
 start=pathlib.Path(source) if source else ROOT/'start'/case
 meta=json.loads((start/'meta.json').read_text())
 last=json.loads((p/'meta.json').read_text())
 x=np.load(start/'states.npy',mmap_mode='r')
 y=np.load(p/'states.npy',mmap_mode='r')
 a=np.asarray([r[:3] for r in meta['trace'][:-1]+last['trace']])
 def state(i):return x[i] if i<len(x)-1 else y[i-len(x)+1]
 N=meta['N']; m=meta['M']; nu=meta['nu'];assert 3*m<N
 k=np.array(np.meshgrid(*([np.rint(fft.fftfreq(N)*N)]*2),np.arange(N//2+1),indexing='ij'))
 k2=dot(k,k)
 cut=(slice(None),)+np.ix_(np.arange(-m,m+1),np.arange(-m,m+1),np.arange(m+1))
 w=np.full((1,1,N//2+1),2.);w[...,0]=w[...,-1]=1.
 mask=(np.max(abs(k),axis=0)<=m)&(k2>0)
 scale=mask/np.maximum(k2,1.)
 def pro(a):return a*mask-k*(dot(k,a)*scale)
 def adv(v):return pro(rft(cross(inv(v),inv(1j*cross(k,v)))))
 def rhs(v):return adv(v)-nu*k2*v
 def lift(u):
  v=np.zeros_like(k,dtype=complex);v[cut]=u;return v
 from scipy.integrate import simpson
 def norm(u):return np.sum(inner(u,u)*k2*w)
 def hit(n):
  target=2**n*a[0,2];j=np.flatnonzero(a[:,2]>=target)[0]
  v=lift(state(j-1)); z=lift(state(j));dt=a[j,0]-a[j-1,0]
  b=dt*rhs(v);c=dt*rhs(z)
  def cubic(t):return (1-3*t*t+2*t**3)*v+(3*t*t-2*t**3)*z+t*(1-t)*((1-t)*b-t*c)
  r=brentq(lambda t:norm(cubic(t))-target,0,1)
  return a[j-1,0]+dt*r,cubic(r)
 t0,v0=hit(2);t1,v1=hit(3)
 msk=np.clip(np.sqrt(k2)-4.,0,1)
 def sample(t,u):
  def flux(v):
   h=rft(cross(inv(v),inv(1j*cross(k,v))))
   r=inner(v,h)*w
   assert abs(r.sum())<1.e-10
   return np.sum(msk*r)
  E=.5*np.sum(msk*w*inner(u,u))
  visc=nu*np.sum(msk*w*k2*inner(u,u))
  f=flux(u); B=u*(k2>=4.); C=B*(k2<=64.)
  g=flux(B);h=flux(C)
  return [t,E,visc,f,f-g,g-h,h]
 rows=[sample(t0,v0)]
 for j in np.flatnonzero((a[:,0]>t0)&(a[:,0]<t1)):
  rows.append(sample(a[j,0],lift(state(j))))
 rows.append(sample(t1,v1))
 with (ROOT/(case+'_split.csv')).open('w',newline='') as f:
  wr=csv.writer(f);wr.writerow(['t','E','visc','all','any_below2','other_above8','inside2_8']);wr.writerows(rows)
 mat=np.asarray(rows)
 V,F,low,hi,mid=simpson(mat[:,2:],x=mat[:,0],axis=0)
 print(case,t0,t1,'inc',mat[-1,1]-mat[0,1],'err',mat[-1,1]-mat[0,1]+V-F,'flux',F,'parts',np.array([low,hi,mid])/F,flush=True)
if __name__=='__main__':refine(*sys.argv[1:])
