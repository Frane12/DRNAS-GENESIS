#!/usr/bin/env python3
"""Read-only accepted N320/N352 sample diagnostics. No time evolution or interpolation."""
import numpy as np, scipy.fft as fft, zipfile, io, hashlib, csv, json, urllib.request,sys,gc
PINS={'Primary':'0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06','half':'880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d','spatial':'74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05'}
IDS={'Primary':18048261855,'half':18049653410,'spatial':18048795108}
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
class Grid:
 def __init__(self,N,padded=False):
  self.N=N;self.cut=N//3-1;target=4*self.cut+2 if padded else N
  self.shape=tuple(2*fft.next_fast_len((target+2*d-1)//(2*d)) for d in (3,4,2))
  assert all(d*n>(4 if padded else 3)*self.cut for d,n in zip((3,4,2),self.shape))
  f=[3*fft.fftfreq(self.shape[0],1/self.shape[0]),4*fft.fftfreq(self.shape[1],1/self.shape[1]),2*fft.rfftfreq(self.shape[2],1/self.shape[2])]
  self.k=np.meshgrid(*f,indexing='ij',sparse=True);self.l=sum(x*x for x in self.k);self.li=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0)
  self.mask=self.l<=self.cut**2;w=np.full((1,1,self.shape[2]//2+1),2.);w[...,0]=w[...,-1]=1.;self.w=w
 def from_sparse(self,k,u):
  assert np.all(k%np.array([3,4,2])==0)
  j=k//np.array([3,4,2]);a=np.zeros((3,*self.l.shape),complex);a[:,j[:,0]%self.shape[0],j[:,1]%self.shape[1],j[:,2]]=u;return a
 def inv(self,x):return fft.irfftn(x,s=self.shape,axes=(-3,-2,-1),norm='forward',workers=3)
 def fr(self,x):return fft.rfftn(x,axes=(-3,-2,-1),norm='forward',workers=3)
 def curl(self,u):
  k=self.k;return np.stack([1j*(k[1]*u[2]-k[2]*u[1]),1j*(k[2]*u[0]-k[0]*u[2]),1j*(k[0]*u[1]-k[1]*u[0])])
 def cross(self,a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def project(self,a,native=True):
  q=sum(x*y for x,y in zip(self.k,a))*self.li
  for i in range(3):a[i]-=self.k[i]*q
  if native:a[:,~self.mask]=0.
  a[:,0,0,0]=0.;return a
 def inner(self,a,b,we=1.):return float(np.sum(self.w*we*np.real(np.sum(np.conj(a)*b,axis=0))))
 def force(self,u):return self.project(self.fr(self.cross(self.inv(u),self.inv(self.curl(u)))))
 def force_t_rot(self,u,v):
  a,b=self.inv(u),self.inv(v);c,d=self.inv(self.curl(u)),self.inv(self.curl(v))
  return self.project(self.fr(self.cross(b,c)+self.cross(a,d)))
 def force_t_adv(self,u,v):
  a,b=self.inv(u),self.inv(v);r=np.zeros_like(a)
  for j in range(3):r-=b[j]*self.inv(1j*self.k[j]*u)+a[j]*self.inv(1j*self.k[j]*v)
  return self.project(self.fr(r))
def angular(g,u,nu,do_tangent):
 n=g.force(u);U=g.inner(u,u);Z=g.inner(u,u,g.l);A=g.inner(u,u,g.l*g.l);ell=np.sqrt(g.inner(n,n));p=g.inner(n,u,g.l);m=n/ell;v=n-nu*g.l*u
 out=dict(U=U,Z=Z,A=A,ell=ell,N2=ell*ell,N_Lu=p,neutrality=g.inner(n,u),Zprime=2*(p-nu*A))
 if do_tangent:
  dn=g.force_t_rot(u,v);dda=g.force_t_adv(u,v);ellp=g.inner(m,dn);mt=(dn-m*ellp)/ell
  out.update(Nt2=g.inner(dn,dn),ell_prime=ellp,angular_norm2=g.inner(mt,mt),unit_tangent=g.inner(mt,m),rotation_action=-(ell/Z)*g.inner(mt,u),rotation_source=(ell*ell-nu*p)/Z,rotation_defect=-(ell/Z)*g.inner(mt,u)-(ell*ell-nu*p)/Z,neutrality_derivative=g.inner(dn,u)+g.inner(n,v),Nt_route_relative=np.sqrt(g.inner(dn-dda,dn-dda)/max(g.inner(dn,dn),1e-300)))
 return out,n,m
def cubic(g,u,nu,M):
 a=g.inv(u);s=np.sqrt(np.sum(a*a,axis=0))
 # full unreduced stress pressure in alias-free padded invariant cell
 ph=np.zeros(g.l.shape,complex)
 for i in range(3):
  for j in range(i,3):ph-=(1 if i==j else 2)*g.k[i]*g.k[j]*g.fr(a[i]*a[j])
 ph*=g.li;p=g.inv(ph);G=np.zeros_like(s);B=np.zeros_like(s);us=np.zeros_like(s);adv=np.zeros_like(a)
 for j in range(3):
  du=g.inv(1j*g.k[j]*u);ds=np.sum(a*du,axis=0);ds=np.divide(ds,s,out=np.zeros_like(ds),where=s>0)
  G+=np.sum(du*du,axis=0);B+=ds*ds;us+=a[j]*ds;adv-=a[j]*du
 pdu=np.zeros_like(s)
 for j in range(3):
  gp=g.inv(1j*g.k[j]*ph);pdu-=a[j]*gp;adv[j]-=gp
 la=g.inv(g.l*u);native=g.project(g.fr(adv));Ntang= g.inv(native)-nu*la;full=adv-nu*la;U=g.inner(u,u);Z=g.inner(u,u,g.l);A=g.inner(u,u,g.l*g.l);Zp=2*(g.inner(native,u,g.l)-nu*A)
 out=[]
 for label,h in [('full',0.),('selective',2*(M/1348.250064)**.25)]:
  e=np.maximum(s-h,0);fac=np.divide(e*e,s,out=np.zeros_like(s),where=s>0)
  divq=np.where(s>h,1-np.divide(h*h,s*s,out=np.zeros_like(s),where=s>0),0)*us
  Wp=float(np.mean(fac*pdu));Pibp=float(np.mean(p*divq));D=nu*float(np.mean(fac*(G-B)+2*e*B));Y=float(np.mean(e**3)/3);J=float(np.mean(e**2))
  nativeY=float(np.mean(fac*np.sum(a*Ntang,axis=0)));fullY=float(np.mean(fac*np.sum(a*full,axis=0)));w=1/(1+np.log(M/1348.250064));memory=(w*w*Y+w*h/4*J)*max(Zp/Z,0)
  out.append(dict(label=label,h=h,Y=Y,J=J,D3h=D,Wp=Wp,Pibp=Pibp,IBP_defect=Pibp-Wp,nativeY=nativeY,fullY=fullY,GalCorr=nativeY-fullY,entropy_identity_defect=fullY+D-Wp,record_memory_rate_conditional=memory,w=w))
 return dict(shape=g.shape,U=U,Z=Z,A=A,Zprime=Zp,rows=out,native_force2=g.inner(native,native))
def lane(name,url):
 raw=urllib.request.urlopen(url,timeout=100).read();assert hashlib.sha256(raw).hexdigest()==PINS[name]
 z=zipfile.ZipFile(io.BytesIO(raw));status=json.loads(z.read('status.json'));summ=json.loads(z.read('summary.json'))
 assert status['status']=='first numerical doubling reached' and summ['all_accepted_sha_verified']
 hist=list(csv.DictReader(io.StringIO(z.read('history_native.csv').decode())))
 bysha={r['sha']:r for r in hist}
 g=Grid(status['N']);gp=Grid(status['N'],True);selected=['sample_00000000.npz','sample_03000000.npz','sample_06045000.npz','terminal.npz']
 prev=None;all=[];pairs=[]
 for fname in status['samples']:
  a=np.load(io.BytesIO(z.read(fname)));k=a['k'];u=a['u'];t=float(a['t']);nu=float(a['nu']);sha=str(a['sha']);assert digest(u)==sha and sha in bysha and abs(float(bysha[sha]['t'])-t)<1e-12
  v=g.from_sparse(k,u);r,n,m=angular(g,v,nu,fname in selected);r.update(t=t,file=fname,sha=sha,record=float(bysha[sha]['record']))
  if fname in selected:
   x=gp.from_sparse(k,u);r['cubic']=cubic(gp,x,nu,r['record']);r['cubic']['nativeN2_difference']=r['cubic']['native_force2']-r['N2']
  if prev is not None:
   tt,nn,mm,ll=prev
   d=m-mm;sq=g.inner(d,d);force=g.inner(n-nn,n-nn);c=g.inner(m,mm)
   pairs.append(dict(t0=tt,t1=t,angle_dot=c,angular_square_half=sq/2,unit_square_defect=sq/2-(1-c),force_difference2=force,amplitude_difference2=(r['ell']-ll)**2,angular_force2=r['ell']*ll*sq,force_square_defect=force-(r['ell']-ll)**2-r['ell']*ll*sq))
  prev=(t,n,m,r['ell']);all.append(r)
  print('SAMPLE',name,t,r.get('rotation_action'),flush=True)
 return dict(lane=name,artifact_id=IDS[name],zip_sha256=PINS[name],status=status['status'],native_shape=g.shape,padded_shape=gp.shape,samples=all,pairs=pairs,scope='read-only accepted discrete native samples; actual native derivative, not time integration; cubic entropy full polynomial vs projected(native) tangent; no R3 claim')
if __name__=='__main__':
 for name,url in json.loads(sys.argv[1]).items():
  print('LANE_RESULT',json.dumps(lane(name,url)),flush=True);gc.collect()
