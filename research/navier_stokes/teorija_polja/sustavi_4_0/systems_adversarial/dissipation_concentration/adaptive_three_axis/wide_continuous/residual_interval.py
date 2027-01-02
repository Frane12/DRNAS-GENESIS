"""Directed rational residual enclosures from exact NTT/CRT convolution output.
Every reported lower/upper integer is exact in Python integers. Display floats do not decide.
"""
import numpy as np,sys,json,math
from fractions import Fraction as F
from pathlib import Path
fname=sys.argv[1];nu=F(sys.argv[2]) if len(sys.argv)>2 else F(1,8);h=F(sys.argv[3]) if len(sys.argv)>3 else F(1,8)
x0=F(sys.argv[4]) if len(sys.argv)>4 else F(0)
y0=F(sys.argv[5]) if len(sys.argv)>5 else F(0)
assert nu>0 and h>0 and x0>=0
with open(fname,'rb') as f:K,T,B,N=map(int,np.fromfile(f,'<i4',4))
L=2*T-1;D=1<<B;d=2*K+1;p=4*K+1
u=np.memmap(fname,dtype='<i8',mode='r',offset=16,shape=(T,d,d,d,3,2))
n=np.memmap(fname,dtype='<u8',mode='r',offset=16+u.nbytes,shape=(L,p,p,p,3,2,2))
assert Path(fname).stat().st_size==16+u.nbytes+n.nbytes
assert not np.any(u[:,K,K,K]), "mean velocity must vanish"
lam=int(sys.argv[6]) if len(sys.argv)>6 else 8
assert lam>=1
qprec=100;scale=1<<qprec
lcm=math.lcm(*range(1,2*L));lcm1=math.lcm(*range(1,L+1))
bounds=[[0,0] for _ in range(8)]
xup=0;h3up=0;wup=0;mean_ok=True;count=0;nonzero_res=0;largest_width=0
# Q outside K: disjoint three-bit mask, each mode belongs to exactly one.
active=np.any(n!=0,axis=(0,4,5,6))
active[K:3*K+1,K:3*K+1,K:3*K+1]|=np.any(u!=0,axis=(0,4,5))
for xyz in np.argwhere(active):
 x,y,z=[int(j)-2*K for j in xyz]
 k=(x,y,z);q=x*x+y*y+z*z;qd=max(1,q)
 mask=sum((1<<j) for j,a in enumerate(k) if abs(a)>K)
 den=D*D*qd*nu.denominator*h.numerator
 # pressure projection: q N - k(k dot N), mean case identity.
 # integer common denominator D² qd nu_den h_num.
 seq=[]
 for l in range(L):
  words=n[l,x+2*K,y+2*K,z+2*K].tolist()
  raw=[[lo+((hi if hi<2**63 else hi-2**64)<<64) for lo,hi in v] for v in words]
  dot=[sum(k[j]*raw[j][s] for j in range(3)) for s in range(2)]
  ul=u[l,x+K,y+K,z+K].astype(object).tolist() if mask==0 and l<T else [[0,0]]*3
  un=u[l+1,x+K,y+K,z+K].astype(object).tolist() if mask==0 and l+1<T else [[0,0]]*3
  nums=[]
  for j in range(3):
   for s in range(2):
    term=-(qd*raw[j][s]-k[j]*dot[s])*nu.denominator*h.numerator
    term+=(l+1)*un[j][s]*h.denominator*D*qd*nu.denominator
    term+=nu.numerator*q*ul[j][s]*D*qd*h.numerator
    nums.append(term)
  seq.append(nums)
 if not any(any(a) for a in seq):continue
 nonzero_res+=1
 if q==0:mean_ok=False
 # ∫||r(k,t)||² dt, exact degree≤12 polynomial integral
 val=0
 for i in range(L):
  val+=sum(v*v for v in seq[i])*(lcm//(2*i+1))
  for j in range(i):
   val+=2*sum(a*b for a,b in zip(seq[i],seq[j]))*(lcm//(i+j+1))
 assert val>=0
 numer=val*h.numerator*scale;dd=den*den*h.denominator*lcm
 fl,rem=divmod(numer,dd);ce=fl+bool(rem)
 bounds[mask][0]+=fl;bounds[mask][1]+=ce;count+=1
 hf,hr=divmod(numer*q**3,dd);h3up+=hf+bool(hr)
 wf,wr=divmod(numer*(q**3+lam**6),dd);wup+=wf+bool(wr)
 if q:
  # Rational bound X^-1: |k|>=1, complex norm <= L1 real/imag; integrate monomial abs.
  qnum=sum(sum(abs(a) for a in seq[l])*(lcm1//(l+1)) for l in range(L))*h.numerator*scale
  qden=den*h.denominator*lcm1*max(map(abs,k))
  fl,rem=divmod(qnum,qden);xup+=fl+bool(rem)
maxabs=int(np.max(np.abs(u)))
assert int(u.size)*maxabs<2**63-1
A=F(int(np.sum(np.abs(u),dtype=np.int64)),D)
R=F(xup,scale)
exponent=4*h*A*A/nu;m=1
while exponent/m>F(1,2) and m<=1024:m*=2
if m>1024 or not mean_ok:status='UNKNOWN';bound=None
else:
 eupper=(1-exponent/m)**(-m)
 bound=eupper*(x0+R);status='CERT_PASS_INTERVAL' if bound<nu/2 else 'UNKNOWN'
def sqrtup(a,bits=60):
 sc=1<<bits;n=(a.numerator*sc*sc+a.denominator-1)//a.denominator
 j=math.isqrt(n);return F(j+(j*j<n),sc)
def expup(z):
 m=1
 while z/m>F(1,2) and m<=1024:m*=2
 return None if m>1024 else (1-z/m)**(-m)
V3=F(0);V4=F(0);Awint=0;ws=1<<20;weights={}
for l in range(T):
 sums=[0,0]
 for xyz in np.argwhere(np.any(u[l]!=0,axis=(3,4))):
  i,j,k=map(int,xyz);q=(i-K)**2+(j-K)**2+(k-K)**2
  v=sum(int(a)**2 for a in u[l,i,j,k].flat)
  sums[0]+=v*q**3;sums[1]+=v*q**4
  if q not in weights:
   pp=sqrtup(F(q));ww=(4*pp+6*pp**2/lam+4*pp**3/lam**2+pp**4/lam**3)*ws
   weights[q]=(ww.numerator+ww.denominator-1)//ww.denominator
  j=math.isqrt(v);Awint+=(j+(j*j<v))*weights[q]
 V3+=sqrtup(F(sums[0],D*D)); V4+=sqrtup(F(sums[1],D*D))
Aw=F(Awint,D*ws)
R3=sqrtup(h*F(h3up,scale));A3=98*V3+24*V4;H3cert=None
if mean_ok:
 for radius in [F(1,1000),F(1,100),F(1,10),F(1),F(10),F(100)]:
  ee=expup(h*(A3+70*radius))
  if ee is None:continue
  bb=ee*(y0+R3)
  if bb<radius:
   H3cert=dict(status='CERT_PASS_INTERVAL_H3',radius=str(radius),bound=str(bb) if len(str(bb))<10000 else 'rational comparison PASS',bound_decimal=float(bb));break
if H3cert is None:H3cert=dict(status='UNKNOWN_H3')
H3cert.update(dict(initial_H3_bound=str(y0),V3_upper=str(V3),V4_upper=str(V4),R3_upper=str(R3),A3_upper=str(A3),H3_residual_sq_upper=str(F(h3up,scale))))

out=dict(weighted=dict(mean_compatible=mean_ok,lambda_=lam,A_upper=str(Aw),R_upper=str(sqrtup(h*F(wup,scale))),initial_bound=str(y0)),H3=H3cert,input=Path(fname).name,K=K,padded_N=N,time_coefficients=T,integer_scale_bits=B,interval_scale_bits=qprec,
 T=str(h),nu=str(nu),original_xminus1_error_bound=str(x0),nonzero_residual_modes=nonzero_res,mean_residual_exact_zero=mean_ok,
 sectors=[dict(bitmask=j,lower_scaled_integer=str(b[0]),upper_scaled_integer=str(b[1]),approx_lower=float(F(b[0],scale)),approx_upper=float(F(b[1],scale))) for j,b in enumerate(bounds)],
 residual_Xminus1_integral_upper=str(R),Amax_upper=str(A),error_bound=str(bound) if bound is not None and len(str(bound))<10000 else None,
 error_bound_comparison='exact rational comparison' if bound is not None else 'not attempted',
 error_bound_decimal=float(bound) if bound is not None and bound<10**100 else None,status=status,
 width_upper=str(F(sum(b[1]-b[0] for b in bounds),scale)),scope='exact arithmetic residual enclosure of reconstructed finite dyadic periodic polynomial, not unknown input')
json.dump(out,open(Path(fname).stem+'_residual.json','w'),indent=2); print(json.dumps({k:v for k,v in out.items() if k not in ['sectors','error_bound']},indent=2))
