import os,sys,json,time,numpy as np
from scipy.fft import fftn,ifftn,fftfreq
from scipy.integrate import simpson
NU=.02; T=.4; norm=np.sqrt(3.48)
workers=3
def grid(n):
 k=np.meshgrid(*[fftfreq(n,1/n)]*3,indexing='ij',sparse=True);k2=sum(q*q for q in k);cut=np.ones((n,n,n),bool)
 for q in k:cut &= abs(q)<n/3
 return k,k2,cut
def fft(a):return fftn(a,axes=(-3,-2,-1),workers=workers)
def inv(a):return ifftn(a,axes=(-3,-2,-1),workers=workers).real
def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(a,k):return 1j*np.array([k[1]*a[2]-k[2]*a[1],k[2]*a[0]-k[0]*a[2],k[0]*a[1]-k[1]*a[0]])
def proj(a,k,k2):
 d=sum(k[i]*a[i] for i in range(3))/np.where(k2==0,1,k2)
 return a-np.array([q*d for q in k])
def initial(n,k,k2,cut):
 x=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij',sparse=True)
 u=np.array([np.broadcast_to((np.sin(x[(i+2)%3])+np.cos(x[(i+1)%3])+.8*np.sin(3*x[(i+1)%3])*np.cos(2*x[(i+2)%3]))/norm,(n,n,n)) for i in range(3)])
 return proj(fft(u),k,k2)*cut
def inner(a,b):return float(np.vdot(a,b).real/np.prod(a.shape[-3:])**2)
def rot(a,k,k2,cut):
 u=inv(a);o=inv(curl(a,k));N=proj(fft(cross(u,o)),k,k2)*cut
 return N,u,o
def rhs(a,k,k2,cut):return rot(a,k,k2,cut)[0]-NU*k2*a
def jet(a,k,k2,cut):
 N,u,o=rot(a,k,k2,cut);v=N-NU*k2*a;vv=inv(v);ov=inv(curl(v,k))
 Np=proj(fft(cross(vv,o)+cross(u,ov)),k,k2)*cut;J=Np-NU*k2*v
 jj=inv(J);oj=inv(curl(J,k))
 Npp=proj(fft(cross(jj,o)+2*cross(vv,ov)+cross(u,oj)),k,k2)*cut;K=Npp-NU*k2*J
 U=inner(a,a);Z=inner(k2*a,a);P=inner(k2*a,N);A=inner(k2*a,k2*a)
 Y=2*inner(k2*a,v);Yp=2*(inner(k2*v,v)+inner(k2*a,J));Ypp=2*(3*inner(k2*v,J)+inner(k2*a,K))
 Ppp=inner(k2*J,N)+2*inner(k2*v,Np)+inner(k2*a,Npp);App=2*(inner(k2*v,k2*v)+inner(k2*a,k2*J))
 return dict(U=U,Z=Z,Y=Y,Yp=Yp,Ypp=Ypp,P=P,A2=A,Ypp_P=2*Ppp,Ypp_visc=-2*NU*App,split_defect=Ypp-2*Ppp+2*NU*App,Pp=inner(k2*v,N)+inner(k2*a,Np)),(N,v,J,K,Np)
def physical(a,d,k,k2,cut,a0,t):
 n=a.shape[-1];m=2*n;K,K2,_=grid(m);ix=tuple(np.broadcast_to(q,(n,n,n))[cut].astype(int)%m for q in k)
 def pad(a):
  out=np.zeros((3,m,m,m),complex);out[(slice(None),*ix)]=a[:,cut]*(m/n)**3;return out
 N,v,J,Kt,Np=d
 aa=pad(a);vv=pad(v);u=inv(aa);grad=np.array([inv(1j*q*aa) for q in K]);S=(grad+np.swapaxes(grad,0,1))/2;om=inv(curl(aa,K));G=np.einsum('i...,ij...->j...',u,grad);Gh=fft(G);pr=fft(np.einsum('ij...,ji...->...',grad,grad))/np.where(K2==0,1,K2);pr[0,0,0]=0
 pg=np.array([inv(1j*q*pr) for q in K]);pg2=inv(proj(Gh,K,K2)-Gh);pH=np.array([[inv(-qi*qj*pr) for qj in K] for qi in K])
 def quad(x,A,y):return np.mean(np.einsum('i...,ij...,j...->...',x,A,y))
 Som=np.einsum('ij...,j...->i...',S,om)
 stretch=quad(om,S,om);convp=np.mean(np.sum(Som*Som,axis=0));pressp=-quad(om,pH,om)
 lapgrad=np.array([inv(-1j*q*K2*aa) for q in K]);lapS=(lapgrad+np.swapaxes(lapgrad,0,1))/2;lapom=inv(-K2*curl(aa,K));visp=NU*(quad(om,lapS,om)+2*quad(om,S,lapom))
 fullv=proj(-Gh,K,K2)-NU*K2*aa;leak=np.sqrt(inner(fullv-vv,fullv-vv)/max(inner(fullv,fullv),1e-300))
 # modal energies and rates; original modes are k2=1,13, remaining set is newly generated.
 E=np.sum(abs(a)**2,axis=0)/n**6; tr=2*np.real(np.sum(np.conj(a)*N,axis=0))/n**6;dertr=2*np.real(np.sum(np.conj(v)*N+np.conj(a)*Np,axis=0))/n**6
 shells={}
 for name,mask in [('rho2_1',k2==1),('rho2_13',k2==13),('new',(k2!=1)&(k2!=13)&(k2>0))]:
  shells[name]=dict(E=float(E[mask].sum()),Z=float((E*k2)[mask].sum()),T=float(tr[mask].sum()),Z_transfer=float((tr*k2)[mask].sum()),Tprime=float(dertr[mask].sum()),Z_transfer_prime=float((dertr*k2)[mask].sum()))
 old=a0*np.exp(-NU*t*k2);new=a-old
 shell=dict(old_Z=inner(k2*old,old),fresh_Z=inner(k2*new,new),cross_Z=2*inner(k2*old,new))
 # The dominantly enstrophy-fed receiving mode and exact signed triads in its native spectrum.
 kvals=np.array([np.broadcast_to(q,(n,n,n))[cut].astype(int) for q in k]).T
 coeff=a[:,cut].T/n**3;table={tuple(kk):z for kk,z in zip(kvals,coeff) if np.linalg.norm(z)>1e-14}
 idx=np.unravel_index(np.argmax(tr*k2),k2.shape);target=tuple(int(np.broadcast_to(q,(n,n,n))[idx]) for q in k);uz=table.get(target)
 tri=[]
 if uz is not None:
  for p,ap in table.items():
   q=tuple(target[i]-p[i] for i in range(3));b=table.get(q)
   if b is None:continue
   raw=np.vdot(uz,np.dot(ap,q)*b);val=2*raw.imag*sum(i*i for i in target)
   tri.append((float(val),list(p),list(q),float(np.angle(raw))))
 tri.sort(key=lambda x:abs(x[0]),reverse=True)
 return dict(pressure_rms=float(np.sqrt(np.mean(inv(pr)**2))),pressure_gradient_defect=float(np.sqrt(np.mean(np.sum((pg-pg2)**2,axis=0)))/np.sqrt(np.mean(np.sum(pg2**2,axis=0)))),stretch_P=float(stretch),Pprime_conv=float(convp),Pprime_pressure=float(pressp),Pprime_visc=float(visp),Pprime_sum=float(convp+pressp+visp),full_tangent_rel_leak=float(leak),strain_rms=float(np.sqrt(np.mean(np.sum(S*S,axis=(0,1))))),shells=shells,memory=shell,top_receiver=target,top_receiver_Ztransfer=float((tr*k2)[idx]),top_triad_sum=float(sum(x[0] for x in tri)),top_triads=tri[:8])
def run(n,dt):
 k,k2,cut=grid(n);a=initial(n,k,k2,cut);a0=a.copy();rows=[];samples={};steps=round(T/dt)
 for j in range(steps+1):
  t=j*dt;r,d=jet(a,k,k2,cut);r['t']=t
  if abs(t*10-round(t*10))<1e-9:
   if n>=48:r['physical']=physical(a,d,k,k2,cut,a0,t)
   samples[round(t,9)]=a.copy()
   print(n,dt,t,r['Y'],r['Ypp'],flush=True)
  rows.append(r)
  if j==steps:break
  v=d[1];b=rhs(a+dt*v/2,k,k2,cut);c=rhs(a+dt*b/2,k,k2,cut);e=rhs(a+dt*c,k,k2,cut);a+=dt*(v+2*b+2*c+e)/6
 ts=np.array([r['t'] for r in rows]);Ylin=rows[0]['Y']+ts*rows[0]['Yp'];res={}
 for k0 in ['Ypp','Ypp_P','Ypp_visc']:
  res[k0]=float(simpson((T-ts)*np.array([r[k0] for r in rows]),x=ts))
 res.update(Y_end=rows[-1]['Y'],Y_lin_end=float(Ylin[-1]),residual=float(rows[-1]['Y']-Ylin[-1]),identity_defect=float(rows[-1]['Y']-Ylin[-1]-res['Ypp']),down_or_up_crossings=int(np.sum(np.array([r['Y'] for r in rows[:-1]])*np.array([r['Y'] for r in rows[1:]])<0)))
 tag=f'N{n}_dt{dt}';json.dump(dict(n=n,dt=dt,rows=rows,summary=res),open(tag+'.json','w'),indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else list(x))
 np.savez_compressed(tag+'_end.npz',ah=a/n**3)
 print(tag,res,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]))
