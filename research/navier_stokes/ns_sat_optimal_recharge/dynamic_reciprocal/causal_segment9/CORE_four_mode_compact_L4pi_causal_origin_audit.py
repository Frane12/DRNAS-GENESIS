#!/usr/bin/env python3
"""Same frozen L=4π analytic compact curl packet, exact-in-form signed numerical causal origin audit.
Separate sampled physical cutoff components under linear numerical projection, full pressure nonlocal.
No claim finite-grid equals R3, no retune."""
import numpy as np,json,sys,math,gc
from scipy import fft
from fractions import Fraction as F
N=int(sys.argv[1]);half_period=int(sys.argv[2]);out=sys.argv[3]
L=4*np.pi;R=math.sqrt(L);B=half_period*np.pi;V=(2*B)**3;eps=1/(16*(2*L)**3);assert B>L+R
alpha=float(F(133,125));modes=[((1,-1,0),(2*alpha,2*alpha,4*alpha)),((1,-1,1),(-1,3,4)),((1,0,0),(0,-1,-2)),((0,1,0),(1,0,2))]
x=np.linspace(-B,B,N,endpoint=False);f=fft.fftfreq(N,d=2*B/N)*2*np.pi;ks=np.meshgrid(f,f,f,indexing='ij',sparse=True);q=sum(t*t for t in ks);xx=np.meshgrid(x,x,x,indexing='ij',sparse=True)
def ft(v):return fft.fftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
def real(v):return fft.ifftn(v,axes=(-3,-2,-1),norm='forward',workers=1).real
def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(a):return 1j*cross(ks,a)
def integ(v):return float(np.mean(v)*V)
def cut(x):
 z=(abs(x)-L)/R;m=np.zeros_like(z);m[z<=0]=1.;d=np.zeros_like(z);i=(z>0)&(z<1);t=z[i]
 a1=np.exp(-1/(1-t));a2=np.exp(-1/t);m[i]=a1/(a1+a2);d[i]=m[i]*(1-m[i])*(-1/(1-t)**2-1/t**2)*np.sign(x[i])/R
 return m,d
fns=[cut(z) for z in xx];chi=fns[0][0]*fns[1][0]*fns[2][0];dc=np.array([fns[0][1]*fns[1][0]*fns[2][0],fns[0][0]*fns[1][1]*fns[2][0],fns[0][0]*fns[1][0]*fns[2][1]])
u=np.zeros((3,N,N,N));ap=np.zeros_like(u)
for k,a in modes:
 kk=np.array(k);aa=np.array(a);arg=sum(k[j]*xx[j] for j in range(3));pot=-2*np.cross(kk,aa)/np.dot(kk,kk)
 for j in range(3):u[j]+=2*aa[j]*np.cos(arg);ap[j]+=pot[j]*np.sin(arg)
bh=ft(u*chi);del u,chi
ch=ft(cross(dc,ap));del dc,ap;gc.collect()
db=sum(ks[i]*bh[i] for i in range(3));dc=sum(ks[i]*ch[i] for i in range(3));d0=db+dc
raw_total=float(sum(np.sum(abs(bh[i]+ch[i])**2) for i in range(3)));dtotal=float(np.sum(abs(d0)**2)*V)
correction_norm=float(np.sum(np.divide(abs(d0)**2,q,out=np.zeros_like(q),where=q>0)))
div_data=dict(bulk_div_L2=math.sqrt(V*float(np.sum(abs(db)**2))),curl_correction_div_L2=math.sqrt(V*float(np.sum(abs(dc)**2))),total_div_L2=math.sqrt(dtotal),signed_div_cross=2*V*float(np.real(np.sum(np.conj(db)*dc))),relative_total_projection=math.sqrt(correction_norm/raw_total))
for h,d in ((bh,db),(ch,dc)):
 np.divide(d,q,out=d,where=q>0);d[0,0,0]=0.
 for j in range(3):h[j]-=ks[j]*d
 h[:,0,0,0]=0.
del db,dc,d0;gc.collect()
uh=bh+ch
def mom(a,p):return V*sum(float(np.sum(q**p*abs(z)**2)) for z in a)
U,Z,A=[mom(uh,i) for i in range(3)];split={str(p):dict(bulk=mom(bh,p),curl=mom(ch,p),cross=2*V*sum(float(np.real(np.sum(q**p*np.conj(bh[j])*ch[j]))) for j in range(3)),total=mom(uh,p)) for p in range(3)}
edge=(abs(ks[0])>=2/3*np.max(abs(f)))|(abs(ks[1])>=2/3*np.max(abs(f)))|(abs(ks[2])>=2/3*np.max(abs(f)));tail=float(sum(np.sum(q*q*abs(z)**2*edge) for z in uh)/(A/V));del edge
wb=real(curl(bh));wc=real(curl(ch));w=wb+wc
plateau=(abs(xx[0])<=L)&(abs(xx[1])<=L)&(abs(xx[2])<=L);support=(abs(xx[0])<L+R)&(abs(xx[1])<L+R)&(abs(xx[2])<L+R)
masks={'plateau':plateau,'taper':support&~plateau,'outside':~support}
rho=np.sum(w*w,axis=0)/Z;b=np.log1p(rho/eps);Be=integ((rho+eps)*b-rho);C0=integ(rho-eps*b)
def masked(v):return {k:integ(v*a) for k,a in masks.items()}
# q_BB versus all actual boundary-correction contractions. Individual component projection is linear
# and makes the component pressure sources mean-free. Their projected fields need not have compact support separately.
qBB=np.zeros_like(w);qR=np.zeros_like(w)
for i in range(3):
 for j in range(3):
  gb=real(1j*ks[j]*bh[i]);gc0=real(1j*ks[j]*ch[i]);qBB[i]+=wb[j]*gb;qR[i]+=wc[j]*gb+w[j]*gc0;del gb,gc0
del wb,wc
q0=qBB+qR;P=integ(np.sum(w*q0,axis=0));qq=integ(np.sum(q0*q0,axis=0))
prod_parts={k:dict(total=integ(y)/Z,masks={n:s/Z for n,s in masked(y).items()}) for k,y in [('bulk_square',np.sum(qBB*qBB,axis=0)),('signed_cross',2*np.sum(qBB*qR,axis=0)),('curl_remainder_square',np.sum(qR*qR,axis=0)),('full',np.sum(q0*q0,axis=0))]};del qBB,qR;gc.collect()
# Viscous contribution to P′ coefficient independent of ν: individually zero analytically by even parity.
v1_nu=0.;v2_nu=0.
for i in range(3):
 wi=real(-q*curl(uh)[i]);v1_nu+=2*integ(wi*q0[i]);del wi
 for j in range(3):
  g=real(-q*(1j*ks[j]*uh[i]));v2_nu+=integ(w[i]*g*w[j]);del g
rawq=ft(q0);del q0;regen=np.divide(curl(rawq),q,out=np.zeros_like(rawq),where=q>0);del rawq
def pressure(a,b0,factor):
 src=np.zeros_like(rho)
 for i in range(3):
  for j in range(3):
   u1=real(1j*ks[j]*a[i]);u2=real(1j*ks[i]*b0[j]);src+=factor*u1*u2;del u1,u2
 ph=ft(src);del src;mean0=float(abs(ph[0,0,0]));np.divide(ph,q,out=ph,where=q>0);ph[0,0,0]=0.;acc=np.zeros_like(rho)
 for i in range(3):
  for j in range(3):acc-=w[i]*real(-ks[i]*ks[j]*ph)*w[j]/Z
 return dict(mean=integ(acc),weighted=integ((b-C0)*acc)/Be,masks=masked(acc),weighted_masks=masked((b-C0)*acc/Be),poisson_mean=mean0)
Hp=pressure(uh,uh,1.);del uh;gc.collect()
parts={'bulk':pressure(bh,bh,1.),'signed_cross':pressure(bh,ch,2.),'curl_correction':pressure(ch,ch,1.)};del bh,ch;gc.collect()
Hrr=pressure(regen,regen,1.);del regen
err=sum(x['mean'] for x in parts.values())-Hp['mean'];prod_err=sum(prod_parts[k]['total'] for k in ('bulk_square','signed_cross','curl_remainder_square'))-prod_parts['full']['total']
pprime=qq/Z+Hp['mean'];region={k:prod_parts['full']['masks'][k]+Hp['masks'][k] for k in masks}
res=dict(scope='Same frozen L=4π compact analytic curl initial datum, sampled periodic Poisson, both analytic cutoff components linearly projected on numerical box before signed decomposition; not exact R3 or rigorous alias bound. Actual full plateau/taper/outside ownership. No evolution.',N=N,box_half=B,dx=2*B/N,L=L,taper=R,epsilon=eps,U=U,Z=Z,A=A,P=P,Be=Be,C0=C0,divergence=div_data,projected_component_moments=split,H2_edge=tail,production=qq/Z,production_components=prod_parts,production_split_error=prod_err,pressure=Hp,pressure_source_components=parts,pressure_split_error=err,net_pprime=pprime,net_pprime_regions=region,viscous_Pprime_per_nu=dict(two_Deltaomega_q=v1_nu,omega_DeltaA_omega=v2_nu,total=v1_nu+v2_nu,analytic_exact_zero_by_parity=True),Hrr_t2_coefficient=Hrr)
json.dump(res,open(out,'w'),sort_keys=True);print('CORE_COMPACT_L4_CAUSAL_ORIGIN',json.dumps(res),flush=True)
