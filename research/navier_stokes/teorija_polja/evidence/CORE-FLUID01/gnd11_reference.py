"""GND11-CRITICAL: exact rational full-residual segment certificates, mean-zero periodic NS.
Reference is finite Fourier support, residual includes every convolution output.
Velocity Fourier coefficients i*A[k]/M, A integer; no floating point premise.
"""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
import json,sys
M=10**10; S=10**15; K=2
ZERO=(0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def proj(k,a):return add(a,mul(-Q(dot(k,a),dot(k,k)),k)) if any(k) else a
def put(out,k,v):
 if any(v):out[k]=add(out.get(k,ZERO),v)
def clean(a):return {k:v for k,v in a.items() if any(v)}
def sumfields(*fields):
 out={}
 for f in fields:
  for k,v in f.items():put(out,k,v)
 return clean(out)
def sc(s,a):return clean({k:mul(s,v) for k,v in a.items()})
def up(x,s=S):
 x=Q(x);return Q(-(-x.numerator*s//x.denominator),s)
def sqrtup(x):
 y=Q(x)*S*S; c=-(-y.numerator//y.denominator); r=isqrt(c);return Q(r+(r*r<c),S)
def expup(x):
 # range reduction by 2^n to avoid overly long series; round upward at each square.
 x=Q(x); n=0
 while x>1:x/=2;n+=1
 t=z=Q(1)
 for j in range(1,25):t*=x/j;z+=t
 z=up(z+t*x/25/(1-x/26))
 for _ in range(n):z=up(z*z)
 return z
def conv(a,b,rot=False):
 # raw integer convolution: advection or rotational form, no mode cutoff
 out={}
 for k,v in a.items():
  for l,w in b.items():
   z=cross(v,mul(-1,cross(l,w))) if rot else mul(dot(v,l),w)
   put(out,add(k,l),z)
 return clean(out)
def projected(a):return clean({k:proj(k,v) for k,v in a.items()})
def quant(a):
 # rational potential rounding enforces exact divergence-free and odd symmetry.
 out={}
 for k,v in a.items():
  if any(k) and max(map(abs,k))<=K:
   b=mul(-Q(M,dot(k,k)),cross(k,v)); out[k]=cross(k,tuple(round(x) for x in b))
 return clean(out)
def physical(a):return sc(Q(1,M),a)
def norm(a,j):
 if j=='L2':return sqrtup(sum(dot(v,v) for v in a.values()))
 assert ZERO not in a
 return sum(sqrtup(Q(dot(v,v))*Q(dot(k,k))**j) for k,v in a.items())
def integ_square(c,h):return h*sum(x*y/Q(i+j+1) for i,x in enumerate(c) for j,y in enumerate(c))
def run(nu,amp,h,steps,geometry=1):
 # 3 non-collinear active modes, odd real solenoidal 3D data, rational exact.
 init={}
 for k,v in ([((1,0,1),(1,2,-1)),((0,1,1),(2,1,-1)),((1,1,0),(1,-1,2))] if geometry==1 else [((1,-1,1),(1,2,1)),((1,1,1),(1,-2,1)),((0,1,-1),(2,1,1))]):
  a=mul(amp/2,v);init[k]=a;init[mul(-1,k)]=mul(-1,a)
 a0=quant(init); assert physical(a0)==init
 L=Q(0); X=Q(0); threshold=nu/4; b=nu/2; damping=nu-threshold-b
 total_D=Q(0); total_G=Q(0); total_W=Q(0); rows=[]; reference=[]; good=True
 for step in range(steps):
  aa=[a0]; cache={}
  def B(i,j):
   if (i,j) not in cache:cache[i,j]=sc(Q(1,M*M),projected(conv(aa[i],aa[j])))
   return cache[i,j]
  def D(i):return {k:mul(-nu*dot(k,k)/M,v) for k,v in aa[i].items()}
  for j in range(2):aa.append(quant(sc(h/Q(j+1),sumfields(D(j),*[B(i,j-i) for i in range(j+1)]))))
  for a in aa:
   assert all(dot(k,v)==0 and a.get(mul(-1,k))==mul(-1,v) and any(k) for k,v in a.items())
  # independent rotational check for the degree 0 and 1 nonlinear coefficients
  for j in (0,1):
   alt=sc(Q(1,M*M),projected(sumfields(*[conv(aa[i],aa[j-i],True) for i in range(j+1)])))
   assert alt==sumfields(*[B(i,j-i) for i in range(j+1)])
  res=[]
  for j in range(5):
   terms=[sc(-1,B(i,j-i)) for i in range(max(0,j-2),min(j,2)+1)]
   if j<2:terms.append(sc(Q(j+1,M)/h,aa[j+1]))
   if j<=2:terms.append(sc(-1,D(j)))
   rr=sumfields(*terms);assert ZERO not in rr;res.append(rr)
  etal=h*sum(norm(r,'L2')/Q(j+1) for j,r in enumerate(res)); etax=h*sum(norm(r,-1)/Q(j+1) for j,r in enumerate(res))
  G=h*sum(norm(physical(a),1)/Q(j+1) for j,a in enumerate(aa)); A=integ_square([norm(physical(a),0) for a in aa],h)/b
  L=up(expup(G)*(L+etal)); X=up(expup(A)*(X+etax)); good=good and X<threshold
  total_D+=(A*X+etax)/damping
  total_G+=G; total_W+=h*sum(norm(physical(a),2)/Q(j+1) for j,a in enumerate(aa))
  reference.append([{','.join(map(str,k)):v for k,v in a.items()} for a in aa])
  row=dict(t=float((step+1)*h),L2=float(L),Xminus1=float(X),X_over_nu=float(X/nu),etaL2=float(etal),etaX=float(etax),A=float(A),G=float(G),modes=[len(a) for a in aa],res_modes=[len(r) for r in res],max_res_k=max((max(map(abs,k)) for r in res for k in r),default=0),strict_pass=X<threshold,L2_exact=str(L),X_exact=str(X),margin_exact=str(threshold-X))
  # end is exact sum; next start no reset and no rounding required (common integer denominator).
  a0=sumfields(*aa); rows.append(row)
 z=up(expup(total_G)*sqrtup(h*steps*X*total_D)) if good else None
 qe=up(total_D+total_W*z) if good else None
 result=dict(nu=str(nu),amp=str(amp),h=str(h),steps=steps,geometry=geometry,initial_X=float(norm(init,-1)),threshold=float(threshold),pass_all=good,integrated_error_X1_upper=float(total_D) if good else None,integrated_error_X1_exact=str(total_D) if good else None,material_path_upper=float(z) if good else None,material_path_exact=str(z) if good else None,integrated_material_vorticity_upper=float(qe) if good else None,integrated_material_vorticity_exact=str(qe) if good else None,rows=rows,reference=reference,M=M,initial={','.join(map(str,k)):[str(x) for x in v] for k,v in init.items()},scope='full periodic PDE conditional smooth continuation; no R3 numerical certificate')
 return result
if __name__=='__main__':
 nu=Q(sys.argv[1]) if len(sys.argv)>1 else Q(1,20);amp=Q(sys.argv[2]) if len(sys.argv)>2 else Q(1,20);h=Q(sys.argv[3]) if len(sys.argv)>3 else Q(1,20);n=int(sys.argv[4]) if len(sys.argv)>4 else 4
 result=run(nu,amp,h,n,int(sys.argv[5]) if len(sys.argv)>5 else 1); print(json.dumps(result,indent=2))

