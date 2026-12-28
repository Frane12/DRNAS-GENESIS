#!/usr/bin/env python3
"""Read-only native periodic archive. Strictly partial pre-doubling window, no interpolation/evolution."""
import pathlib, hashlib, subprocess, json, numpy as np
from scipy import fft
ROOT=pathlib.Path(__file__).parent.parent
nu=1e-8; M=1348.250064; U0=100.010016
def sha(x): return hashlib.sha256(x).hexdigest()
def load(path,pin,packed=False):
 p=ROOT/path
 if packed:
  x=b''.join(z.read_bytes() for z in sorted(p.parent.glob(p.name+'.part*')))
  assert sha(x)==pin,(path,sha(x))
  import io
  a=np.load(io.BytesIO(x))
 else:
  assert subprocess.check_output(['git','hash-object',str(p)],text=True).strip()==pin
  a=np.load(p)
 n=int(a['n']);cut=int(a['cut']);t=float(a['t']);assert float(a['nu'])==nu
 u=a['half'] if 'half' in a else a['u'][:,:,:,:n//2+1]
 if 'half' in a:
  # Recover and verify exact full Fourier bytes, including sign of zeros.
  f=np.arange(n); g=(-f)%n
  full=np.concatenate([u,np.conj(u[:,g[:,None],g[None,:],1:n//2][:,:,:,::-1])],axis=-1)
  assert sha(np.ascontiguousarray(full).view(np.uint8))==str(a['fourier_sha'])
 return dict(u=u,n=n,cut=cut,t=t,archive=path,pin=pin)
def mesh(n):
 f=fft.fftfreq(n,1/n);g=fft.rfftfreq(n,1/n);k=np.meshgrid(f,f,g,indexing='ij',sparse=True);l=sum(x*x for x in k);w=np.full((1,1,n//2+1),2.);w[...,0]=w[...,-1]=1.
 return k,l,w
def init(n):
 u=np.zeros((3,n,n,n//2+1),complex)
 for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:
  i,j,z=k;u[:,i%n,j%n,z]=v
  if z==0:u[:,-i%n,-j%n,z]=np.conj(v)
 return dict(u=u,n=n,cut=n//3-1,t=0.,archive='analytic frozen generator evolve.py',pin='exact given modes')
def norm(u,w,l=1):return float(np.sum(np.sum(abs(u)**2,axis=0)*w*l))
def ip(u,v,w,l=1):return float(np.sum(np.real(np.sum(np.conj(u)*v,axis=0))*w*l))
def nonlinear(u,k,l,cut,n):
 C=np.stack([1j*(k[1]*u[2]-k[2]*u[1]),1j*(k[2]*u[0]-k[0]*u[2]),1j*(k[0]*u[1]-k[1]*u[0])])
 x=fft.irfftn(u,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 om=fft.irfftn(C,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 N=fft.rfftn(np.cross(x,om,axis=0),axes=(-3,-2,-1),norm='forward',workers=1)
 p=sum(k[i]*N[i] for i in range(3));p=np.divide(p,l,out=np.zeros_like(p),where=l>0)
 for i in range(3): N[i]-=k[i]*p
 N[:,l>cut*cut]=0
 return N
def terminal(d):
 n=d['n'];k,l,w=mesh(n);v=d['u'];z=norm(v,w,l);a=M/(4*U0);b=d['cut']**2;mask=(l>a)&(l<=b)
 old=init(n)['u']*np.exp(-nu*l*d['t'])*mask;vB=v*mask;e=vB-old
 I=norm(e,w,l)/M
 delta=norm(e,w,l*(-np.expm1(-2*nu*l*d['t'])))/(M*I)
 return dict(e=e,n=n,k=k,l=l,w=w,a=a,b=b,t=d['t'],I=I,delta=delta,out=dict(t=d['t'],Z=z,U=norm(v,w),a=a,b=b,I=I,delta=delta,old_grad2=norm(old,w,l),new_grad2=norm(e,w,l),phase_cross=2*ip(old,e,w,l),band_grad2=norm(vB,w,l),outside_grad2=z-norm(vB,w,l),heat_loss=norm(e,w,l*(-np.expm1(-2*nu*l*d['t']))),old_heat_gate_nonempty=bool(np.any((l>a)&(l<=b)&(nu*l*d['t']>=1))),pin=d['pin']))
def sample(d,T):
 n=d['n'];k,l,w=mesh(n);u=d['u'];cut=d['cut'];s=d['t'];assert s<=T['t']+1e-14
 U=norm(u,w);Z=norm(u,w,l);A=norm(u,w,l*l);N=nonlinear(u,k,l,cut,n);P=ip(u,N,w,l);nn=norm(N,w)
 # Term Φ lives on the entire terminal support; restrict only inner products with actual native field.
 ph=T['l']*np.exp(-nu*T['l']*(T['t']-s))*T['e']/M
 ff=fft.fftfreq(n,1/n).astype(int);zz=np.arange(n//2+1)
 assert n<=T['n']
 phloc=ph[:,ff[:,None,None]%T['n'],ff[None,:,None]%T['n'],zz[None,None,:]]
 ph2=norm(ph,T['w']);m=ip(phloc,u,w);h=m/U;q=phloc-h*u;q2=ph2-m*m/U;rho2=m*m/(ph2*U)
 J=ip(N,q,w);energy=ip(N,u,w);raw=ip(N,phloc,w)
 # Low threshold Λ*=a/2 at j=0, below fixed receiver-band support.
 low=l<=T['a']/2;FL=ip(N,u*low,w);correction=-h*FL;qhigh=phloc-h*u*(~low);high=ip(N,qhigh,w)
 return dict(t=s,n=n,cut=cut,U=U,Z=Z,A=A,P=P,NN=nn,donor_clock=nn/Z**2,J=J,raw=raw,energy_neutral=energy,h=h,rho2=rho2,q2=q2,phi2=ph2,Z2q2=Z*Z*q2,weighted_heat=Z*Z*q2,heat=ph2,low_FL=FL,low_correction=correction,high=high,split_error=J-high-correction,archive=d['archive'],pin=d['pin'])
def main():
 inputs=[
 ('results/N64_dt5e-05.npz','43d3713ed0028a602a76c4a70713a7b161b274f1',False),
 ('segment2/N96_dt5e-05.npz','b1a4c3ff61938e26339158d13ae21d25f8b0a8d9',False),
 ('segment3/N96_dt0.0001.npz','fa1e9d5868fe752d427432ca2199c1395175e5e0',False),
 ('raw_segment4/N128_dt0.00015_snapshot_677.npz','b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c',True),
 ('causal_segment5/archive/N128_gate.npz','5ef4c9f2ed8e5b1274fec1341ba16539eb4180e440a4e59736341cb953a2c740',True),
 ('causal_segment5/archive/N160_t051525.npz','fab917b8eb394d13bbaca24879e9cbebe9debdc8f2dc1308e6f762a7b4f20c42',True),
 ('causal_segment6/archive/N160_gate.npz','0da31ea0302d72f6debf57ef96c3ae3a542af2e12fbed24d5c3884405e23b446',True),
 ('causal_segment6/archive/N192_t06045.npz','a6fc61a7d1b239a4f2f3c30d19fbd1568e9bb05332623936e199c6483f0b7ee5',True)]
 T=terminal(load(*inputs[-1])); rows=[sample(init(32),T)]
 for x in inputs:
  d=load(*x);r=sample(d,T);rows.append(r);print('PARTIAL_ARCHIVED_ROW',json.dumps(r),flush=True)
 assert abs(rows[0]['U']-U0)<1e-10 and abs(rows[0]['Z']-M)<1e-10 and abs(rows[-1]['Z']-2678.7337296182586)<1e-8
 assert np.all(np.diff([r['t'] for r in rows])>0)
 def integ(key): return float(np.trapezoid([r[key] for r in rows],x=[r['t'] for r in rows]))
 B=integ('Z2q2');An=integ('donor_clock');J=integ('J');heat=integ('heat');Theta=B/(M*M*heat);P=M*T['delta']*Theta
 out=dict(scope='strictly partial [0,.06045] native adaptive periodic history, before sampled first doubling .06045→.06105. Nine archive snapshots: coarse unvalidated trapezoid, NOT first-stage result or exact Duhamel integral. No new evolution, no continuous first-passage certification. No dt/2+spatial on entire interval; abstain.',terminal=T['out'],rows=rows,trapezoid=dict(Aj=An,Bj=B,Ij=J,heat=heat,Theta=Theta,Pj=P,M_over_Psq=M/P**2,AB=An*B,AP=An*P,J_defect=J-T['I'],low_correction=integ('low_correction'),high=integ('high'),partition_defect=J-integ('high')-integ('low_correction'),B_exact_factor_using_approx_theta=M*T['I']*T['delta']*Theta/(2*nu),exact_heat=T['I']*T['delta']/(2*nu*M)),abstain=['true τ1 and completed first-stage e,Φ,q,δ,Θ,P','true late-window C=1 signed fraction; no samples within time scale','strict whole-stage dt/2 & spatial controls','continuous off-record action and moving boundary'])
 print('PARTIAL_ARCHIVED_SUMMARY',json.dumps(out),flush=True)
 json.dump(out,open('causal_partial_actual.json','w'),indent=2,sort_keys=True)
if __name__=='__main__':main()
