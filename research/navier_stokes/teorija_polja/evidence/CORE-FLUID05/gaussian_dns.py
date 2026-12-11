import numpy as np

def run(n,L,dt):
 m=np.fft.fftfreq(n)*n; k=2*np.pi*m/L
 ks=np.meshgrid(k,k,k,indexing='ij'); k2=sum(ki**2 for ki in ks); r=np.sqrt(k2); inv=np.zeros_like(r);np.divide(1,r,out=inv,where=r>0); ik2=inv**2
 mask=np.logical_and.reduce([abs(ki)<(2*np.pi/L)*n/3 for ki in ks])
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def project(a):
  dot=sum(ks[i]*a[i] for i in range(3))*ik2
  return (a-np.array([ki*dot for ki in ks]))*mask
 u=np.zeros((3,n,n,n),complex)
 for c,axis,s in [((0,0,0),(1,0,0),1),((1,0,0),(0,1,0),1),((0,1,1),(0,0,1),1.5)]:
  base=.2*(2*np.pi)**1.5*s**3/L**3*np.exp(-s*s*k2/2-1j*sum(ki*ci for ki,ci in zip(ks,c)))
  u+=1j*cross(ks,axis)*base
 u=project(u); axes=(1,2,3)
 def rhs(a):
  v=np.fft.ifftn(a,axes=axes).real*n**3; w=np.fft.ifftn(1j*cross(ks,a),axes=axes).real*n**3
  return project(np.fft.fftn(cross(v,w),axes=axes)/n**3)-.08*k2*a
 def norms(a):return float(np.sum(np.sqrt(np.sum(abs(a)**2,axis=0))*inv)),float(.5*L**3*np.sum(abs(a)**2))
 initial=norms(u)
 for _ in range(round(.1/dt)):
  a=rhs(u);b=rhs(u+dt*a/2);c=rhs(u+dt*b/2);d=rhs(u+dt*c);u+=dt/6*(a+2*b+2*c+d)
 print(n,L,dt,initial,norms(u),flush=True)
if __name__=='__main__':
 for n,L,dt in [(24,16,.01),(32,16,.01),(32,16,.005),(40,20,.01)]:run(n,L,dt)
