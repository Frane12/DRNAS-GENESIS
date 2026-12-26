import numpy as np,zipfile,io,json,sys
from scipy.fft import fftn,ifftn
ids=[17805039912,17805344333,17807639747,17809852121,17816160972]
def dot(a,b): return np.sum(a*b,axis=0)
def coeff(r,W,mode):
 if mode=="full": return r,np.ones_like(r),np.zeros_like(r)
 m=W*r/(W+r); mp=W**2/(W+r)**2; mpp=-2*W**2/(W+r)**3
 if mode=="cap":return m,mp,mpp
 return r-m,1-mp,-mpp
def dh(n,r,m,mp,v): return m*v+r*mp*n*dot(n,v)
def d2(n,r,mp,mpp,v):
 a=dot(n,v);return 2*mp*a*v+(r*mpp*a*a+mp*(dot(v,v)-a*a))*n
def audit(id,M,step):
 z=zipfile.ZipFile("github-actions-artifact-%s.zip"%id);a=np.load(io.BytesIO(z.read("accepted.npz")));u0=a["u"];N=int(a["n"]);nu=float(a["nu"]);t=float(a["t"]); row=json.loads(z.read('terminal.json'))['rows'][-1]
 Q=float(np.exp(row['L'])); Lp=2*row['H']/row['Z'] if abs(Q*764/row['Z']-1)<1e-8 and row['H']>0 else 0
 W=np.sqrt(250)*4/(9*Q)
 f=np.fft.fftshift(u0,axes=(1,2,3)); kk=np.pad(f,((0,0),((M-N)//2,(M-N)//2),((M-N)//2,(M-N)//2),((M-N)//2,(M-N)//2)));u=np.fft.ifftshift(kk,axes=(1,2,3));del f,kk,u0
 k=np.fft.fftfreq(M,d=1/M); kv=[k[:,None,None],k[None,:,None],k[None,None,:]];k2=sum(x*x for x in kv)
 ift=lambda x: ifftn(x,axes=(-3,-2,-1),workers=4).real*M**3
 ft=lambda x: fftn(x,axes=(-3,-2,-1),workers=4)/M**3
 vel=ift(u);grad=[ift(1j*kv[i]*u) for i in range(3)];lap=ift(-k2*u)
 tr=sum(grad[i][j]*grad[j][i] for i in range(3) for j in range(3));p=ft(tr);p/=np.where(k2>0,k2,1);p[0,0,0]=0
 g=np.array([ift(1j*kv[i]*p) for i in range(3)])
 sl=(slice(None),slice(None,None,step),slice(None,None,step),slice(None,None,step));U=vel[sl];r=np.sqrt(dot(U,U));nU=U/np.where(r>0,r,1)
 gU=g[sl];laU=lap[sl];DU=[x[sl] for x in grad]
 mm=lambda x:float(np.mean(x)); ab=lambda x:mm(abs(x));pplus=lambda x:mm(np.maximum(x,0));pminus=lambda x:mm(np.minimum(x,0))
 out=[]
 for ax in range(3):
  sh=M//16;V=np.roll(vel,sh,axis=ax+1)[sl];s=np.sqrt(dot(V,V));nV=V/np.where(s>0,s,1);d=U-V;q=d[ax]
  gp=np.roll(g,sh,axis=ax+1)[sl];lp=np.roll(lap,sh,axis=ax+1)[sl]
  rho=2*np.pi/16;c=3/(8*np.pi);pref=c/3;K=np.full((3,1,1,1),.25/rho**3);K[ax]=3.25/rho**3;kd=K*d;dp=d.copy();dp[ax]=0
  bU=W*r*r/(W+r)**2;bV=W*s*s/(W+s)**2;T=pref*Lp*dot(bU*U-bV*V,kd)
  comp={};arrays={}
  for mode in ["full","cap","ex"]:
   m0,mp,mpp=coeff(r,W,mode);m1,mp1,mpp1=coeff(s,W,mode);h=m0*U-m1*V;J=dot(h,d);JK=dot(h,kd);Kh=K*h
   def pairforce(fU,fV,kd,Kh):return dot(dh(nU,r,m0,mp,fU)-dh(nV,s,m1,mp1,fV),kd)+dot(Kh,fU-fV)
   P= -pref*pairforce(gU,gp,kd,Kh);Piso=-pref*(1.25/rho**3)*pairforce(gU,gp,d,h);Pan=P-Piso
   Vforce=pref*nu*pairforce(laU,lp,kd,Kh)
   C=-c*1.25*q*J/rho**4
   Gkern=pref*(-3*q/rho*JK+3/rho**4*(q*dot(h,dp)+h[ax]*dot(dp,dp)))
   S=np.empty((*r.shape,3,3));w=(m0+m1)/2
   for i in range(3):
    for j in range(3):
     ph=(w if i==j else 0)+(r*mp*nU[i]*nU[j]+s*mp1*nV[i]*nV[j])/2
     S[...,i,j]=((K[i]+K[j])/2)*ph
   loss=0;curv=0;G=0;Qsq=0
   for i in range(3):
    aa=DU[i];bb=np.roll(grad[i],sh,axis=ax+1)[sl];B=aa-bb;m=(aa+bb)/2
    b=K*(dh(nU,r,m0,mp,m)-dh(nV,s,m1,mp1,m))
    bs=np.moveaxis(b,0,-1);sol=np.linalg.solve(S,bs[...,None])[...,0];lossi=.5*np.sum(bs*sol,axis=-1);loss+=lossi
    curvi=dot(d2(nU,r,mp,mpp,aa)-d2(nV,s,mp1,mpp1,bb),kd);curv+=curvi
    Gh=2*dot(B,K*(dh(nU,r,m0,mp,aa)-dh(nV,s,m1,mp1,bb)))+curvi;G+=Gh
    z=np.moveaxis(B,0,-1)+sol/2;Qsq+=2*np.einsum("...i,...ij,...j->...",z,S,z)
   Mvis=-nu*pref*(curv-loss);Qvis=nu*pref*Qsq;Vgrad=-nu*pref*G;R=P+C+Mvis
   lossV=nu*pref*loss
   comp[mode]=dict(P=mm(P),Piso=mm(Piso),Pan=mm(Pan),C=mm(C),Cplus=pplus(C),Cminus=pminus(C),Mvis=mm(Mvis),Mplus=pplus(Mvis),Mminus=pminus(Mvis),Qvis=mm(Qvis),loss=mm(lossV),Vgrad=mm(Vgrad),Vforce=mm(Vforce),viscIBP=mm(Vforce)-mm(Vgrad),squareErr=mm(abs(G-Qsq-curv+loss))/(1+ab(G)),R=mm(R),net=mm(R)-mm(Qvis),Rplus=pplus(R),Rminus=pminus(R),J=mm(J),stock=pref*mm(JK),stock_min=pref*float(np.min(JK)),Gkern=mm(Gkern),force_geometry=mm(P+Vforce+Gkern),fraction_adverse=float(np.mean(Mvis>0)))
   arrays[mode]=(lossV,Qvis,R,P,C,JK,Gkern)
  arr0,arr1,arr2=arrays["full"],arrays["cap"],arrays["ex"]
  dloss=arr1[0]+arr2[0]-arr0[0];dq=arr1[1]+arr2[1]-arr0[1];dr=arr1[2]+arr2[2]-arr0[2]
  err=lambda x:ab(x)
  out.append(dict(ax=ax,comp=comp,T=mm(T),Tmin=float(np.min(T)),Dloss=mm(dloss),Dsq=mm(dq),DR=mm(dr),cross_min=float(np.min(dloss)),cross_err=err(dloss-dq),split_err=err(dr-dloss),stock_err=err(arr1[5]+arr2[5]-arr0[5]),max_speed=float(np.max(r)),frac_speed_above_W=mm(r>W),frac_one_above_W=mm((r>W)|(s>W)),frac_both_above_W=mm((r>W)&(s>W))))
 keys=[k for k in out[0] if k not in ["ax","comp"]];d0={k:float(np.mean([v[k] for v in out])) for k in keys};keys=list(out[0]["comp"]["full"]);d0["comp"]={m:{k:float(np.mean([v["comp"][m][k] for v in out])) for k in keys} for m in ["full","cap","ex"]}
 print(json.dumps(dict(id=id,n=N,grid=M//step,force_pad=M,t=t,rho=rho,W=W,Q=Q,Lp=Lp,axis_mean=d0),separators=(',',':')),flush=True)
for id in ids:
 audit(id,128,2)
audit(ids[-1],128,1)
# For a fixed-cap comparison, replace W line by W=6.402819195995789; Lp=0 and audit only final field on pad128,stride2.
