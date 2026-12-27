import subprocess,sys,hashlib,zipfile,io,json,numpy as np,gc
from scipy import fft
meta=json.loads(sys.argv[1])
raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','240',meta['url']])
assert len(raw)==meta['bytes'] and hashlib.sha256(raw).hexdigest()==meta['zipsha']
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 manifest=z.read('SHA256SUMS').decode().splitlines()
 checks={name.removeprefix('./'):sha for sha,name in [s.split() for s in manifest]}
 assert set(checks)==set(z.namelist())-{'SHA256SUMS'}
 for name,sha in checks.items(): assert hashlib.file_digest(z.open(name),'sha256').hexdigest()==sha,name
 b=z.read('lane/latest-eligible-anchor.npz')
 assert hashlib.sha256(b).hexdigest()==meta['cksha']
 with np.load(io.BytesIO(b),allow_pickle=False) as a:
  h=a['h'];N=int(a['n']);K=int(a['K']);nu=float(a['nu']);t=float(a['t']);recordZold=float(a['M'])
 del b
del raw;gc.collect()
assert N==256 and K==84 and abs(t-meta['t'])<1e-12
# Full quadratic pressure solved dealiased, then folded for exact evaluation at native collocation.
m=4*K+2;k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round();ks=[k[:,None,None],k[None,:,None],kz[None,None,:]];k2=sum(x*x for x in ks)
def embed(x):
 q=np.zeros((m,m,m//2+1),complex)
 for a,A in [(slice(0,K+1),slice(0,K+1)),(slice(N-K,N),slice(m-K,m))]:
  for b,B in [(slice(0,K+1),slice(0,K+1)),(slice(N-K,N),slice(m-K,m))]:q[A,B,:K+1]=x[a,b,:K+1]/N**3
 return q
def inv(x):return fft.irfftn(x,s=(m,m,m),norm='forward',workers=2)
def fw(x):return fft.rfftn(x,norm='forward',workers=2)
def cross(A,B,i):
 j=(i+1)%3;l=(i+2)%3;return A[j]*B[l]-A[l]*B[j]
uh=[embed(x) for x in h]
# Do not retain padded physical arrays. Stream each product and pressure projection.
ph=np.zeros_like(uh[0])
def uv(i):return inv(uh[i])
def om(i):return inv(1j*cross(ks,uh,i))
for i in range(3):
 j=(i+1)%3;l=(i+2)%3
 a=uv(j);b=om(l);a*=b;del b
 b=uv(l);cc=om(j);b*=cc;del cc;a-=b;del b
 lh=fw(a);del a;ph+=ks[i]*lh;del lh
 gc.collect()
np.divide(ph,k2,out=ph,where=k2>0);ph*=-1j
for i in range(3):
 a=uv(i);a*=a;ph-=.5*fw(a);del a
ph[0,0,0]=0
# q stores every native collocation alias, not a low-pass filter.
blocks=[np.arange(0,2*K+1),np.arange(m-2*K,m)]
def fold_grad(i):
 q=np.zeros((N,N,N//2+1),complex)
 for ix in blocks:
  for iy in blocks:
   x=k[ix].astype(int);y=k[iy].astype(int)
   for iz,kind in [(np.arange(0,N//2+1),'positive'),(np.arange(N//2,2*K+1),'reflected')]:
    p=ph[np.ix_(ix,iy,iz)]
    kk=[x[:,None,None],y[None,:,None],iz[None,None,:]][i];p*=1j*kk
    if kind=='positive':q[np.ix_(x%N,y%N,iz)]+=p
    else:q[np.ix_((-x)%N,(-y)%N,N-iz)]+=p.conj()
    del p
 return q
pg=[fold_grad(i) for i in range(3)]
del ph,uh,k2;gc.collect()
print('pressure solved with full support and folded',file=sys.stderr,flush=True)
pad=m;m=N;k=np.fft.fftfreq(m,1/m).round();kz=np.fft.rfftfreq(m,1/m).round();ks=[k[:,None,None],k[None,:,None],kz[None,None,:]]
uh=[x/N**3 for x in h];del h;gc.collect()
u=[inv(x) for x in uh];w=[inv(1j*cross(ks,uh,i)) for i in range(3)]
def dot(A,B):return sum(a*b for a,b in zip(A,B))
u2=dot(u,u);r2=dot(w,w);g=dot(u,w);g2=g*g
E=.5*float(u2.mean());Z=float(r2.mean());ell=2*nu**2*Z/E
eta=(u2-ell)*r2;chi=eta-g2
B=chi>0;C=eta>0;D=C&~B
masks=[B,D,C];regions=['B','CminusB','C']
out={'id':meta['id'],'checkpoint_sha':meta['cksha'],'t':t,'grid':N,'K':K,'pressure_pad':pad,'indicator_grid':m,'nu':nu,'E':E,'Z_full':Z,'Z_old':Z/2,'ell_assuming_product_record':ell,'ell_fixed_old':Z/2,'M_old':recordZold,'domain_normalization':'spatial mean; same archive convention','record_caveat':'N=Z evaluated at sampled increasing product records; continuous true prior product maximum not independently verified','manifest_entries':len(checks),'region':{}, 'quadrature_caveat':'native 256³ sampling; full pressure polynomial solved without alias at 338³ and folded exactly to native collocation; higher order products and indicators are sampled quadrature, not exact integrals'}
def vals(x):return dict(zip(regions,(float(np.sum(x,where=q)/m**3) for q in masks)))
def store(name,x):out[name]=vals(x)
store('volume',np.ones_like(g));store('enstrophy',r2);store('chi_stock',np.maximum(chi,0)/Z**2);store('eta_stock',np.maximum(eta,0)/Z**2);store('parallel_stock',np.minimum(g2,np.maximum(eta,0))/Z**2);del eta,chi,g2;gc.collect()
pu=np.zeros_like(g);pw=np.zeros_like(g)
for i in range(3):
 dp=inv(pg[i]);pu+=u[i]*dp;pw+=w[i]*dp;del dp
del pg
p_total=-2*r2*pu; p_g=-2*g*pw;p_chi=p_total-p_g
store('pressure_eta',p_total);store('pressure_g',p_g);store('pressure_chi',p_chi);del p_total,p_g,p_chi,pu,pw
an=np.zeros_like(g);usw=np.zeros_like(g)
for j in range(3):
 def accum(name,field):
  rr=vals(field)
  for region,value in rr.items():out.setdefault(name,{r:0. for r in regions})[region]+=value
 wdu=np.zeros_like(g);udu=np.zeros_like(g);wdw=np.zeros_like(g);udw=np.zeros_like(g)
 for i in range(3):
  du=inv(1j*ks[j]*uh[i]);dw=inv(-ks[j]*cross(ks,uh,i))
  wdu+=w[i]*du;udu+=u[i]*du;wdw+=w[i]*dw;udw+=u[i]*dw
  accum('eta_diag_u',-2*nu*r2*du**2)
  accum('eta_diag_w',-2*nu*(u2-ell)*dw**2)
  accum('g_mixed',-4*nu*g*du*dw)
  del du,dw
 an+=w[j]*wdu;usw+=w[j]*udu
 mag=np.divide(wdw**2,r2,out=np.zeros_like(g),where=r2>0)
 accum('eta_diag_w_magnitude',-2*nu*(u2-ell)*mag)
 del mag
 accum('eta_mixed',-8*nu*udu*wdw)
 accum('g_gradient',-2*nu*(wdu+udw)**2)
 del wdu,udu,wdw,udw
 gc.collect()
 print('gradient axis '+str(j)+' finished',file=sys.stderr,flush=True)
alpha=np.divide(an,r2,out=np.zeros_like(an),where=r2>0)
tilt=2*g*(usw-g*alpha)
store('tilt_g',tilt);store('stretch_chi',2*alpha*((u2-ell)*r2-g*g));store('stretch_g',2*alpha*g*g);store('stretch_eta',2*alpha*(u2-ell)*r2)
for reg in regions:
 def get(key):return out[key][reg]
 vg=get('g_mixed')+get('g_gradient')
 ve=get('eta_diag_u')+get('eta_diag_w')+get('eta_mixed')
 qeta=get('pressure_eta')+get('stretch_eta')+ve
 qg=get('pressure_g')+get('stretch_g')+get('tilt_g')+vg
 qchi=get('pressure_chi')+get('stretch_chi')-get('tilt_g')+ve-vg
 out['region'][reg]={'Qeta':qeta,'Tg2':qg,'Qchi':qchi,'identity_defect':qeta-qg-qchi,'visc_eta':ve,'visc_g':vg,'visc_chi':ve-vg}
out['theta']={}
for theta in (0.,.25,.5,.75,1.):
 stock=out['chi_stock']['B']+theta*out['parallel_stock']['C']
 source=out['region']['B']['Qchi']+theta*out['region']['B']['Tg2']+theta*out['region']['CminusB']['Qeta']
 out['theta'][str(theta)]={'stock':stock,'inner_source':source,'normalized_source':source/Z**2}
print(json.dumps(out),flush=True)
