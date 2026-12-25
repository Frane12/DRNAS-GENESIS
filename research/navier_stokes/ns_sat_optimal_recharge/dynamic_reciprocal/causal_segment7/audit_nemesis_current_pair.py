import numpy as np,zipfile,io,json,sys
from scipy.fft import fftn,ifftn
ids=[17805039912,17805344333,17807639747,17809852121,17816160972]
def dot(a,b): return np.sum(a*b,axis=0)
def dh(n,r,v):return r*(v+n*dot(n,v))
def d2(n,v):return 2*dot(n,v)*v+(dot(v,v)-dot(n,v)**2)*n
def audit(id,M,step):
 z=zipfile.ZipFile("github-actions-artifact-%s.zip"%id);a=np.load(io.BytesIO(z.read("accepted.npz")));u0=a["u"];N=int(a["n"]);nu=float(a["nu"]);t=float(a["t"])
 f=np.fft.fftshift(u0,axes=(1,2,3)); kk=np.pad(f,((0,0),((M-N)//2,(M-N)//2),((M-N)//2,(M-N)//2),((M-N)//2,(M-N)//2)));u=np.fft.ifftshift(kk,axes=(1,2,3));del f,kk,u0
 k=np.fft.fftfreq(M,d=1/M); kv=[k[:,None,None],k[None,:,None],k[None,None,:]];k2=sum(x*x for x in kv)
 ift=lambda x: ifftn(x,axes=(-3,-2,-1),workers=4).real*M**3
 ft=lambda x: fftn(x,axes=(-3,-2,-1),workers=4)/M**3
 vel=ift(u);grad=[ift(1j*kv[i]*u) for i in range(3)];lap=ift(-k2*u)
 tr=sum(grad[i][j]*grad[j][i] for i in range(3) for j in range(3));p=ft(tr);p/=np.where(k2>0,k2,1);p[0,0,0]=0
 g=np.array([ift(1j*kv[i]*p) for i in range(3)]);a0=-g+nu*lap
 sl=(slice(None),slice(None,None,step),slice(None,None,step),slice(None,None,step));U=vel[sl];r=np.sqrt(dot(U,U));nU=U/np.where(r>0,r,1)
 gU=g[sl];laU=lap[sl];DU=[x[sl] for x in grad]
 out=[]
 for ax in range(3):
  sh=M//16
  V=np.roll(vel,sh,axis=ax+1)[sl];s=np.sqrt(dot(V,V));nV=V/np.where(s>0,s,1);w=(r+s)/2;d=U-V;h=r*U-s*V;J=dot(h,d);q=d[ax]
  gp=np.roll(g,sh,axis=ax+1)[sl];lp=np.roll(lap,sh,axis=ax+1)[sl]
  rho=2*np.pi/16;c=3/(8*np.pi);pref=c/3;K=np.full((3,1,1,1),.25/rho**3);K[ax]=3.25/rho**3;kd=K*d;Kh=K*h
  def pairforce(fU,fV,kd,Kh):return dot(dh(nU,r,fU)-dh(nV,s,fV),kd)+dot(Kh,fU-fV)
  P= -pref*pairforce(gU,gp,kd,Kh);Piso=-pref*(1.25/rho**3)*pairforce(gU,gp,d,h);Pan=P-Piso
  Vforce=pref*nu*pairforce(laU,lp,kd,Kh)
  C=-c*1.25*q*J/rho**4
  Pshape=(3,3,*r.shape)
  S=np.empty((*r.shape,3,3))
  for i in range(3):
   for j in range(3):
    ph=(w if i==j else 0)+(r*nU[i]*nU[j]+s*nV[i]*nV[j])/2
    S[...,i,j]=((K[i]+K[j])/2)*ph
  # all common derivative-direction Hessians. Use exact completed square with explicit positive definite S.
  loss=0;curv=0;G=0;Q=0
  for i in range(3):
   aa=DU[i];bb=np.roll(grad[i],sh,axis=ax+1)[sl];B=aa-bb;m=(aa+bb)/2
   b=K*(dh(nU,r,m)-dh(nV,s,m))
   bs=np.moveaxis(b,0,-1);sol=np.linalg.solve(S,bs[...,None])[...,0];lossi=.5*np.sum(bs*sol,axis=-1);loss+=lossi
   curvi=dot(d2(nU,aa)-d2(nV,bb),kd);curv+=curvi
   Gh=2*dot(B,K*(dh(nU,r,aa)-dh(nV,s,bb)))+curvi;G+=Gh
   z=np.moveaxis(B,0,-1)+sol/2;Q+=2*np.einsum("...i,...ij,...j->...",z,S,z)
  Mvis=-nu*pref*(curv-loss);Qvis=nu*pref*Q;Vgrad=-nu*pref*G;R=P+C+Mvis
  mm=lambda x:float(np.mean(x)); ab=lambda x:mm(abs(x));pplus=lambda x:mm(np.maximum(x,0));pminus=lambda x:mm(np.minimum(x,0))
  out.append(dict(ax=ax,P=mm(P),Piso=mm(Piso),Pan=mm(Pan),C=mm(C),Cplus=pplus(C),Cminus=pminus(C),Mvis=mm(Mvis),Mplus=pplus(Mvis),Mminus=pminus(Mvis),Qvis=mm(Qvis),Vgrad=mm(Vgrad),Vforce=mm(Vforce),viscIBP=mm(Vforce)-mm(Vgrad),squareErr=mm(abs(G-Q-curv+loss))/(1+ab(G)),R=mm(R),net=mm(R)-mm(Qvis),Rplus=pplus(R),Rminus=pminus(R),Epair=mm(dot(d,d)/2),J=mm(J),fraction_adverse=float(np.mean(Mvis>0))))
 keys=[k for k in out[0] if k!="ax"];print(json.dumps(dict(id=id,n=N,grid=M//step,force_pad=M,t=t,rho=rho,axis_mean={k:float(np.mean([v[k] for v in out])) for k in keys},axes=out)),flush=True)
for id in ids:
 audit(id,128,2)
audit(ids[-1],128,1)
