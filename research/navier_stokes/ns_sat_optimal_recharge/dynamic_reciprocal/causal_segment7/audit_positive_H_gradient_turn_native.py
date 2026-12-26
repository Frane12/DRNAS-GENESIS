import numpy as np,scipy.fft as fft,zipfile,io,json,hashlib
class Grid:
 def __init__(self,n):
  self.n=n;self.f=np.rint(fft.fftfreq(n)*n).astype(float);self.k=np.array(np.meshgrid(self.f,self.f,self.f,indexing='ij'));self.k2=np.sum(self.k*self.k,axis=0);self.ki=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
 def inv(self,v):return fft.ifftn(v,axes=(-3,-2,-1),norm='forward',workers=1).real
 def fwd(self,v):return fft.fftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
 def curl(self,v):
  a,b=self.k,v;return 1j*np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def nonlinear(self,u):
  a,b=self.inv(u),self.inv(self.curl(u));v=self.fwd(np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]));return v-self.k*(np.sum(self.k*v,axis=0)*self.ki)
def embed(u,g,h):
 out=np.zeros((3,h.n,h.n,h.n),complex);f=g.f.astype(int)%h.n;out[np.ix_(np.arange(3),f,f,f)]=u;return out
def axis(v,g,x):return (np.sum(v,axis=(-1,-2))@np.exp(1j*g.f*x)).real
def diag(u,g,h,x,nu):
 G=[np.column_stack([axis(1j*g.k[i]*u,g,xj) for i in range(3)]) for xj in x]
 dG=G[0]-G[1];pad=embed(u,g,h);gr=[h.inv(1j*h.k[i]*pad) for i in range(3)];tr=sum(gr[i][j]*gr[j][i] for i in range(3) for j in range(3));p=h.fwd(tr)*h.ki
 hp=[np.array([[float(axis(-h.k[i]*h.k[j]*p,h,xj)) for j in range(3)] for i in range(3)]) for xj in x];dH=hp[0]-hp[1];dH-=np.trace(dH)*np.eye(3)/3
 dLG=np.column_stack([axis(-1j*g.k[i]*g.k2*u,g,x[0])-axis(-1j*g.k[i]*g.k2*u,g,x[1]) for i in range(3)])
 rt=(g.k2<=int(g.n/3-1)**2)*(g.nonlinear(u)-nu*g.k2*u)
 dgn=[]
 for xj in x:
  v=axis(u,g,xj)[0]
  dgn.append(np.column_stack([axis(1j*g.k[i]*rt-g.k[0]*g.k[i]*u*v,g,xj) for i in range(3)]))
 nativeRate=float(np.sum(dG*(dgn[0]-dgn[1])))
 N=float(-np.sum(dG*(G[0]@G[0]-G[1]@G[1])));P=float(-np.sum(dG*dH));V=float(nu*np.sum(dG*dLG));K=.5*np.sum(dG*dG);return dict(K=float(K),nativeRate=nativeRate,N=N,P=P,V=V,rate=N+P+V,deltaS=np.diag(dG).tolist(),deltaHp0=np.diag(dH).tolist(),axes=(-np.diag(dG)*np.diag(dH)).tolist())
z=zipfile.ZipFile('github-actions-artifact-17857530441.zip')
for j,sha in enumerate(["4c96256440263a28bdd2c3d50683be426d9716c982ebd64e5a7b1acdf9fa840a","e1417c9e83c599f03ac316b80d8c83d13625b1402fa3be5d5fd22f0c11400cf0"]):
 f=np.load(io.BytesIO(z.read(f'pressure_tangent_results/t0.3000_n48_lane{j}.npz')));u=f['u'];x=f['x'];assert hashlib.sha256(u.tobytes()).hexdigest()==sha;dt=float(f['dt']);nu=float(f['nu']);g=Grid(int(f['n']));cut=int(f['cut']);h=Grid(fft.next_fast_len(4*cut+2));mask=g.k2<=cut**2;tailmask=g.k2>=(.8*cut)**2
 rhs=lambda u:mask*(g.nonlinear(u)-nu*g.k2*u)
 vel=lambda u,x:np.array([axis(u,g,z)[0] for z in x])
 def tail(a):
  den=np.sum(abs(a)**2,axis=0)*g.k2**2;return float(den[tailmask].sum()/den.sum())
 t=.3;prev=diag(u,g,h,x,nu);print('ROW',json.dumps(dict(t=t,j=j,tail=tail(u),**prev)),flush=True)
 for i in range(1,100):
  assert dt*cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))<=.2
  k1=rhs(u);l1=vel(u,x);v2=u+dt*k1/2;x2=x+dt*l1/2
  k2=rhs(v2);l2=vel(v2,x2);v3=u+dt*k2/2;x3=x+dt*l2/2
  k3=rhs(v3);l3=vel(v3,x3);v4=u+dt*k3;x4=x+dt*l3
  k4=rhs(v4);l4=vel(v4,x4);u=u+dt*(k1+2*k2+2*k3+k4)/6;x=x+dt*(l1+2*l2+2*l3+l4)/6
  assert max(tail(v2),tail(v3),tail(v4),tail(u))<1e-4
  t=.3+i*dt;a=diag(u,g,h,x,nu)
  print('ROW',json.dumps(dict(t=t,j=j,tail=tail(u),**a)),flush=True)
  if t>=.308-1e-13:break
  prev=a
