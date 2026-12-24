import numpy as np, scipy.fft as fft, zipfile,io,json,hashlib,sys
def cr(a,b,i):
 j=(i+1)%3;k=(i+2)%3
 return a[j]*b[k]-a[k]*b[j]
def dot(a,b):
 d=a[0]*b[0];d+=a[1]*b[1];d+=a[2]*b[2];return d
path='n192_artifact_audit/17758674033.zip';lane='low-half';n=192;m=256;K=63
with zipfile.ZipFile(path) as z:
 ck=z.read(lane+'/segment_01_accepted.npz')
 assert hashlib.sha256(ck).hexdigest()=='dbf17a9b53659526fe21c055d7b86efa5a871b2e526f7e2595fb29f31a9274ca'
 with np.load(io.BytesIO(ck),allow_pickle=False) as a:
  h=a['u'];nu=float(a['nu'])
del ck
def embed(u):
 q=np.zeros((m,m,m//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   q[X,Y,:K+1]=u[x,y,:K+1]
 return q
k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round()
ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];k2=sum(x*x for x in ks)
def inv(x):return fft.irfftn(x,s=(m,)*3,norm='forward',workers=1)
uh=[embed(x) for x in h]; del h
u=[inv(x) for x in uh];om=[inv(1j*cr(ks,uh,i)) for i in range(3)]
E=float(dot(u,u).mean()/2);r2=dot(om,om);Z=float(r2.mean());N=Z;rho=np.log(E*N/(221.*966.));gamma=nu*Z/E;mean=Z/(2*E)
c=[inv((k2-mean)*x) for x in uh];del uh
ell=2*nu**2*N/E;d0=nu*Z*Z/(2*E)
out={str(f):dict(ell_a=ell+4*nu*f*nu/221.*N*(1+rho),term=0.,removed_mismatch=0.,orig_mask_enstrophy=0.,orig_mismatch=0.,direct_H=0.) for f in [16,256]}
for i in range(0,m,8):
 s=slice(i,min(i+8,m));us=[x[s] for x in u];os=[x[s] for x in om];cs=[x[s] for x in c]
 L=[cr(us,os,j) for j in range(3)];L2=dot(L,L);rr=r2[s];g=[cs[j]-L[j]/(2*nu) for j in range(3)];g2=dot(g,g)
 B=L2>ell*rr
 # Expanded shared physical terms with no subtraction of O(1/nu) stock.
 base=dot(cs,L)-nu*dot(cs,cs)
 for f,x in out.items():
  Ba=L2>x['ell_a']*rr;R=B&~Ba
  x['term']+=float(np.sum(base-x['ell_a']*rr/(4*nu),where=Ba))/m**3
  x['removed_mismatch']+=nu*float(np.sum(g2,where=R))/m**3
  x['orig_mask_enstrophy']+=float(np.sum(rr,where=B))/m**3
  x['orig_mismatch']+=nu*float(np.sum(g2,where=B))/m**3
  x['direct_H']+=float(np.sum(base))/m**3-d0*(min(8,m-i)/m)
for f,x in out.items():
 x['outside_d0']=d0*(1-x['orig_mask_enstrophy']/Z)
 x['numerator']=x['term']-x['removed_mismatch']-x['outside_d0']
 x['h_upper']=x['numerator']/Z**2
print(json.dumps(dict(E=E,Z=Z,nu=nu,rho=rho,d0=d0,out=out)),flush=True)
