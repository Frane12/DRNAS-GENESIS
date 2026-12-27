"""Exact continuum H'' contraction on a finite periodic Fourier field.
All generated modes relevant to the scalar are accounted for; no trajectory is rerun."""
import argparse, csv, gc, hashlib, json, math, sys
from pathlib import Path
import numpy as np
from scipy import fft
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tg_causal_verification'))
from pseudo_tg import Grid,fftn,ifftn,pad_state,initial
from pseudo_tg_restart import read_state

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def ip(g,a,b,weight=None):
 return math.fsum(float(np.sum(g.wt*(a[i].conj()*b[i]).real*(1 if weight is None else weight))) for i in range(3))
def project(g,a):
 q=(g.kx*a[0]+g.ky*a[1]+g.kz*a[2])*g.ik2
 for i in range(3):a[i]-=g.k[i]*q
 return a
def real(g,a): return np.stack([ifftn(a[i],g.n) for i in range(3)])
def curl_real(g,a):
 out=np.empty((3,g.n,g.n,g.n),np.float64)
 for i in range(3):
  j=(i+1)%3;k=(i+2)%3
  out[i]=ifftn(1j*(g.k[j]*a[k]-g.k[k]*a[j]),g.n)
 return out
def cross_hat(g,a,b,c=None,d=None):
 out=np.empty((3,g.n,g.n,g.n//2+1),np.complex128)
 for i in range(3):
  j=(i+1)%3;k=(i+2)%3
  x=a[j]*b[k]-a[k]*b[j]
  if c is not None:x+=c[j]*d[k]-c[k]*d[j]
  out[i]=fftn(x)
 return project(g,out)
def cross_pair(a,b,c):
 return math.fsum(float(np.mean(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]))) for i in range(3))
def audit(old,U,nu,K,extra=0):
 # To obtain full w (support <=2K), then v projected onto <=2K,
 # m>5K prevents alias to any needed output from degrees 2 or 3.
 # In <a,b_tt> only v modes <=2K can interact with u<=K and a<=K.
 # w*w term has support <=4K and pairing a adds K, so m>5K suffices.
 m=fft.next_fast_len(5*K+2+extra)
 if m%2:m=fft.next_fast_len(m+1)
 assert m>5*K
 g=Grid(m);old.K=K
 U=pad_state(U,old,m)
 phys=real(g,U);omega=curl_real(g,U)
 a=g.k2*U
 b=cross_hat(g,phys,omega)
 P=ip(g,a,b);D=nu*ip(g,a,a);Z=ip(g,U,a);E=.5*ip(g,U,U);H=P-D
 w=b-nu*a
 del b
 wr=real(g,w);wc=curl_real(g,w)
 v=cross_hat(g,wr,omega,phys,wc)
 # Exact restriction only of v modes which cannot enter the desired scalar.
 mask=(abs(g.kx)<=2*K)&(abs(g.ky)<=2*K)&(g.kz<=2*K)
 v*=mask
 v-=nu*g.k2*w
 H1=ip(g,w,w,g.k2)+ip(g,a,v)
 vreal=real(g,v);vc=curl_real(g,v)
 ar=real(g,a)
 c1=cross_pair(ar,vreal,omega)
 c2=cross_pair(ar,phys,vc)
 c3=2*cross_pair(ar,wr,wc)
 Ntt=c1+c2+c3
 del omega,wc,vc,ar
 # Independent transport form of <a,b_tt>, integrating by parts.
 adv_terms=[0.,0.,0.]
 for i in range(3):
  for j in range(3):
   da=ifftn(1j*g.k[j]*a[i],m)
   adv_terms[0]+=float(np.mean(da*vreal[i]*phys[j]))
   adv_terms[1]+=float(np.mean(da*phys[i]*vreal[j]))
   adv_terms[2]+=2*float(np.mean(da*wr[i]*wr[j]))
 del phys,vreal,wr
 adv=math.fsum(adv_terms)
 wv=ip(g,w,v,g.k2)
 av=ip(g,a,v,g.k2)
 ww=ip(g,w,w,g.k2**2)
 # Rotation form direct H'' vs P''-D'' independent algebraic organization
 H2=3*wv+Ntt-nu*av
 P2=ip(g,v,w,g.k2)+nu*av+2*wv+2*nu*ww+adv
 D2=2*nu*(ww+av)
 H2check=P2-D2
 scale=max(abs(c1)+abs(c2)+abs(c3),abs(adv),abs(3*wv)+abs(Ntt)+abs(nu*av),1e-30)
 err=abs(H2-H2check)/scale
 errN=abs(Ntt-adv)/scale
 assert err<2e-10 and errN<2e-10,(H2,H2check,err,errN)
 return dict(n=old.n,K=K,pad_n=m,E=E,Z=Z,P=P,D=D,H=H,Hprime=H1,Hsecond=H2,Zthird=2*H2,
  Hsecond_check=H2check,Psecond=P2,Dsecond=D2,tangent_cross=3*wv,rotation_v_omega=c1,rotation_u_curl_v=c2,
  rotation_w_curl_w=c3,viscous_direct=-nu*av,independent_adv=adv,relative_Hsecond_check=err,
  relative_nonlinear_pair_check=errN)
def load_tg(root,times):
 for t in times:
  matches=[]
  for p in Path(root).rglob('field_*.npz'):
   d=json.loads(p.with_suffix('.json').read_text())
   if abs(d['t']-t)<1e-10:matches.append((p,d))
  assert len(matches)==1,(t,len(matches))
  p,d=matches[0];g,u,m=read_state(p)
  yield g,u,m['nu'],m['K'],m['t'],m['H'],m.get('HdotGalerkin'),m['sha256']
def load_mem(root):
 [p]=list(Path(root).rglob('accepted.npz'))
 [s]=list(Path(root).rglob('terminal.json'))
 m=json.loads(s.read_text());x=m['rows'][-1]
 with np.load(p,allow_pickle=False) as f:
  n=int(f['n']);K=int(f['cut']);nu=float(f['nu']);t=float(f['t'])
  assert abs(t-m['accepted'])<1e-12 and K==m['cut'] and nu==m['nu']
  full=f['u']; assert full.shape==(3,n,n,n) and np.isfinite(full).all()
  u=full[...,:n//2+1].copy()
  neg=(-np.arange(n))%n
  for z in range(1,(n+1)//2):
   assert np.max(abs(full[...,n-z]-u[:,neg[:,None],neg[None,:],z].conj()))<1e-12
  del full
 g=Grid(n);assert K<=g.K
 assert x['tail_u']<=m['gate'] and x['tail_w']<=m['gate']
 assert np.max(abs(u*(g.k2>K*K)))<1e-12
 return [(g,u,nu,K,t,x['H'],x['Hprime'],sha(p))]
def run(args):
 if args.case=='smoke':
  g=Grid(12);u=initial(g)
  a=audit(g,u,.01,g.K);b=audit(g,u,.01,g.K,extra=8)
  for k in ('H','Hprime','Hsecond'):
   assert abs(a[k]-b[k])<1e-10*max(1,abs(a[k]))
  print('SMOKE',json.dumps(a),flush=True);return
 data=load_tg(args.root,[float(t) for t in args.times.split(',')]) if args.case=='tg' else load_mem(args.root)
 output=[]
 for g,u,nu,K,t,H0,H1,hash_ in data:
  d=audit(g,u,nu,K)
  assert abs(d['H']-H0)<1e-9*max(1,abs(H0)),(d,H0)
  if args.case=='memory':assert abs(d['Hprime']-H1)<1e-8*max(1,abs(H1)),(d,H1)
  d.update(t=t,source_H=H0,source_Hprime=H1,field_sha256=hash_,case=args.case)
  output.append(d);print('JERK_AUDIT',json.dumps(d),flush=True)
  Path(args.out).mkdir(parents=True,exist_ok=True)
  (Path(args.out)/'results.json').write_text(json.dumps(output,indent=2))
  with (Path(args.out)/'results.csv').open('w') as f:
   writer=csv.DictWriter(f,fieldnames=output[0]);writer.writeheader();writer.writerows(output)
  del u;gc.collect()
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--case',choices=['smoke','tg','memory'],required=True)
 p.add_argument('--root');p.add_argument('--times',default='');p.add_argument('--out',default='audit')
 run(p.parse_args())
