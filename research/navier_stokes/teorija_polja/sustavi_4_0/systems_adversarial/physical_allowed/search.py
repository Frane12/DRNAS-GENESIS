import numpy as np
rng=np.random.default_rng(2027)
n=16;x=np.arange(n)*2*np.pi/n
z,y,x=np.meshgrid(x,x,x,indexing='ij')
kz,ky,kx=np.meshgrid(np.fft.fftfreq(n,1/n),np.fft.fftfreq(n,1/n),np.fft.rfftfreq(n,1/n),indexing='ij');k=[kx,ky,kz];k2=sum(j*j for j in k)
fft=lambda x:np.fft.rfftn(x,axes=(-3,-2,-1),norm='forward')
inv=lambda x:np.fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
dot=lambda a,b:np.sum(a*b,axis=0)
ip=lambda a,b:float(np.mean(dot(a,b)))
cross=lambda a,b:np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
mv=lambda A,v:np.einsum('ij...,j...->i...',A,v)
modes=[(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1)]
nu=0.01
for i in range(1000):
 u=np.zeros((3,n,n,n));rows=[]
 for m in modes:
  a=np.cross(m,rng.integers(-2,3,size=3));b=np.cross(m,rng.integers(-2,3,size=3));angle=m[0]*x+m[1]*y+m[2]*z
  u+=a[:,None,None,None]*np.cos(angle)+b[:,None,None,None]*np.sin(angle)
  rows.append((m,a.tolist(),b.tolist()))
 h=fft(u);A=np.stack([inv(1j*q*h) for q in k],axis=1);S=(A+A.swapaxes(0,1))/2;oh=1j*cross(k,h);omega=inv(oh)
 X=ip(omega,omega);w=omega/np.sqrt(X);Sw=mv(S,w);alpha=ip(w,Sw)
 if alpha<0.03:continue
 K=ip(inv(-k2*oh),-omega)/X;d=nu*inv((K-k2)*oh)/np.sqrt(X);D=ip(d,d)
 q=np.sum(A*A.swapaxes(0,1),axis=(0,1));qh=fft(q);ph=np.divide(qh,k2,out=np.zeros_like(qh),where=k2>0)
 pw=sum(float(np.mean(w[a]*w[b]*inv(k[a]*k[b]*ph))) for a in range(3) for b in range(3))
 B=np.stack([inv(1j*q*oh)/np.sqrt(X) for q in k],axis=1)
 c=-float(np.mean(np.einsum('jk...,ij...,ik...->...',S,B,B)))
 R=ip(Sw,Sw)-1.5*alpha**2+pw+2*nu*c-2*D
 if pw<-1 and R>2 and alpha-nu*K>0.02 and R-alpha**2/2>1:
  print(rows);print('X alpha K P pw R Q c D',X,alpha,K,X*alpha,pw,R,R-alpha**2/2,c,D);break
else: print('not found')
