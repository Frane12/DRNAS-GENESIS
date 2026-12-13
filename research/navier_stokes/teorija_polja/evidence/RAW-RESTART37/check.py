"""RAW-RESTART37: exact rational verification of moving quadratic references.
Approximate RK4 only proposes references; all proof decisions use integers/Fraction.
T^3=[0,2pi]^3, normalized spatial mean. Python 3 + NumPy.
Self-contained Schur35 base certificate; pilot.py only proposes the reference.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm, comb, isqrt
from pathlib import Path
import json, argparse, sys
import numpy as np
from pilot import start,conv
K=F(2); H=F(36,5); rho=F(1,16); NU=F(2,125); MU=F(2107,64000); PHI=F(5,3)
ZERO=(0,)*6; GRID=10**11; ROUND=10**32; OUT=10**12

def clip(x):return max(F(0),min(F(1),x))
def r2(k):return sum(x*x for x in k)
def L(k):
 x=F(r2(k),4);return 1-rho-clip((x-1)/3)+rho*clip((4*x-1)/3) if r2(k)>0 else F(0)
def rweight(rr):
 x=F(rr)/4;return (rr-F(19,4))*(clip((x-1)/3)-rho*clip((4*x-1)/3))
def r(k):return rweight(r2(k))

DV=NU-F(11,1000)
def weight(q):
 # Bound shift operator on h/z with at least one high index.
 rr=r2(q); low=max(H-4,H-sqrtup(rr));return sqrtup(F(1)/(rweight(H**2)*rweight(low**2)))/DV

LOW=[k for k in product(range(-3,4),repeat=3) if 0<r2(k)<16]
def sqrtup(q,scale=OUT):
 q=F(q);assert q>=0
 a=isqrt(q.numerator*scale**2//q.denominator)
 if F(a,scale)**2<q:a+=1
 return F(a,scale)
def up(q,scale=OUT):
 q=F(q);return F(-(-q.numerator*scale//q.denominator),scale)
WEIGHTS={k:weight(k) for k in LOW}

def expup(x):
 assert 0<=x<1
 term=F(1);total=term
 for j in range(1,13):term*=x/j;total+=term
 return up(total+term*x/13/(1-x/14))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(n,a):return tuple(n*x for x in a)
def sq(a):return sum(x*x for x in a)
def conj(a):return a[:3]+tuple(-x for x in a[3:])
def support():
 m=start();n=conv(m,m);f={k:n.get(k,0)-.016*r2(k)*m.get(k,0) for k in set(m)|set(n)}
 # Proposal support only. No omitted residual is ignored by verifier.
 s=set(f)|set(conv(m,f))|set(conv(f,m))
 return sorted(s|{tuple(-x for x in k) for k in s})

class Proposal:
 def __init__(self,denominator=None):
  if denominator is not None:
   self.D=int(denominator);assert self.D>0;return
  self.ks=support();self.k=np.array(self.ks,dtype=int);self.r=np.sum(self.k**2,axis=1);self.idx={k:i for i,k in enumerate(self.ks)}
  pairs=[(i,j,self.idx[tuple(p+q)]) for i,p in enumerate(self.k) for j,q in enumerate(self.k) if tuple(p+q) in self.idx]
  self.p,self.q,self.dest=np.array(pairs).T
  self.D=lcm(30,GRID*lcm(*(r2(k) for k in self.ks)),100)
  assert all(r2(k)>0 for k in self.ks)
 def quant(self,u):
  m={};D=self.D
  for k,i in self.idx.items():
   if k<(0,0,0):continue
   rr=r2(k);a=tuple(int(round(x*GRID)) for x in list(u[i].real)+list(u[i].imag));v=[]
   for off in [0,3]:
    z=sum(k[j]*a[off+j] for j in range(3));v.extend((rr*a[off+j]-k[j]*z)*(D//(GRID*rr)) for j in range(3))
   v=tuple(v);m[k]=v;m[tuple(-x for x in k)]=conj(v)
  return {k:v for k,v in m.items() if any(v)}
 def init(self,A):
  m={};D=self.D
  def pair(k,a,sine=False):
   a=[F(x)*D/2 for x in a];assert all(x.denominator==1 for x in a);a=tuple(map(int,a));v=ZERO[:3]+mul(-1,a) if sine else a+ZERO[:3]
   m[k]=v;m[tuple(-x for x in k)]=conj(v)
  pair((1,0,0),(0,F(16,15),0),True);pair((0,1,0),(0,0,F(1,15)),True);pair((0,0,1),(F(1,15),0,0),True)
  pair((5,5,1),(5*A,-5*A,0));pair((6,5,1),(5*A,-6*A,0));return m
 def array(self,m):
  return np.array([[complex(float(F(m.get(k,ZERO)[j],self.D)),float(F(m.get(k,ZERO)[j+3],self.D))) for j in range(3)] for k in self.ks])
 def rhs(self,u):
  raw=np.zeros_like(u); d=-1j*np.einsum('ij,ij->i',u[self.p],self.k[self.q]);np.add.at(raw,self.dest,d[:,None]*u[self.q]);raw-=np.einsum('ij,ij->i',raw,self.k)[:,None]*self.k/self.r[:,None];return raw-float(NU)*self.r[:,None]*u
 def rk(self,u,dt):
  a=self.rhs(u);b=self.rhs(u+dt*a/2);c=self.rhs(u+dt*b/2);d=self.rhs(u+dt*c);return u+dt*(a+2*b+2*c+d)/6

def polynomial(a,mid,end):
 ks=set(a)|set(mid)|set(end);b={};c={}
 for k in ks:
  x=a.get(k,ZERO);y=mid.get(k,ZERO);z=end.get(k,ZERO)
  b[k]=sub(sub(mul(4,y),mul(3,x)),z);c[k]=mul(2,sub(add(x,z),mul(2,y)))
 return [a,{k:v for k,v in b.items() if any(v)},{k:v for k,v in c.items() if any(v)}]

def check_field(m):
 for k,v in m.items():
  assert r2(k)>0 and sum(k[j]*v[j] for j in range(3))==0 and sum(k[j]*v[j+3] for j in range(3))==0
  assert m.get(tuple(-x for x in k),ZERO)==conj(v)

def conv_int(a,b,out):
 for p,v in a.items():
  for q,w in b.items():
   ar=v[0]*q[0]+v[1]*q[1]+v[2]*q[2]; ai=v[3]*q[0]+v[4]*q[1]+v[5]*q[2]
   if not ar and not ai:continue
   k=(p[0]+q[0],p[1]+q[1],p[2]+q[2]);z=out.get(k)
   if z is None:z=[0]*6;out[k]=z
   for j in range(3):z[j]+=ar*w[j+3]+ai*w[j];z[j+3]+=-ar*w[j]+ai*w[j+3]

def residual(v,D,dt):
 raw=[{} for _ in range(5)]
 for i in range(3):
  for j in range(3):conv_int(v[i],v[j],raw[i+j])
 ks=set().union(*(set(d) for d in raw),*(set(d) for d in v));fac=lcm(dt.numerator,NU.denominator);den=12*D*D*fac
 sums=[0]*5;grads=[0]*5
 for k in ks:
  rr=r2(k)
  if rr==0:assert all(not any(d.get(k,ZERO)) for d in raw);continue
  rrden=(den*rr)**2; ps=[]
  for j in range(5):
   p=mul(-fac,raw[j].get(k,ZERO))
   if j<2:p=add(p,mul((j+1)*D*(fac//dt.numerator)*dt.denominator,v[j+1].get(k,ZERO)))
   if j<3:p=add(p,mul(D*(fac//NU.denominator)*NU.numerator*rr,v[j].get(k,ZERO)))
   ps.append(p)
  for i in range(5):
   x=ZERO
   for j in range(i+1):x=add(x,mul(12*comb(i,j)//comb(4,j),ps[j]))
   a=sum(k[j]*x[j] for j in range(3));b=sum(k[j]*x[j+3] for j in range(3));y=tuple(rr*x[j]-k[j]*a for j in range(3))+tuple(rr*x[j+3]-k[j]*b for j in range(3))
   num=sq(y);val=(num*ROUND+rrden-1)//rrden;sums[i]+=val;grads[i]+=rr*val
 return sqrtup(F(max(sums),ROUND)),sqrtup(F(max(grads),ROUND)),len(ks)

def ref_bounds(v,D,initial):
 # Degree-2 Bernstein control vectors a, a+b/2, a+b+c, common denom 2D.
 ks=set().union(*(set(d) for d in v),set(initial));G=B=drift=weighted=F(0)
 for k in ks:
  a,b,c=[d.get(k,ZERO) for d in v]; ctrl=[mul(2,a),add(mul(2,a),b),mul(2,add(add(a,b),c))];rr=r2(k)
  s=max(sq(x) for x in ctrl);G+=sqrtup(F(rr*s,4*D*D));B+=rr*sqrtup(F(s,4*D*D))
  if L(k):
   z=mul(2,initial.get(k,ZERO));sd=max(sq(sub(x,z)) for x in ctrl);drift+=L(k)*sqrtup(F(rr*sd,4*D*D))/2
   base=mul(2,initial.get(k,ZERO)) if k in ((1,0,0),(-1,0,0)) else ZERO
   sbase=max(sq(sub(x,base)) for x in ctrl)
   weighted+=WEIGHTS[k]*L(k)*sqrtup(F(rr*sbase,4*D*D))/2
 return G,B,drift,weighted

def verify_base():
 # Exact Schur35 prior base: scalar chains including outer tail correction.
 nu0=F(11,1000);at=nu0*(1-rho)*(12**2-F(19,4))-F(1,2);pen=F(1,4)/at;n=0
 assert at>0
 for ky,kz in product(range(-11,12),repeat=2):
  prev=None;hi=False
  for kx in range(-11,12):
   k=(kx,ky,kz);rr=r2(k)
   if not ((H-4)**2<=rr<144):prev=None;hi=False;continue
   hh=rr>=H**2;d=nu0*r(k)-(pen if hh and rr>=121 else 0)
   p=d-F(1,16)/prev if prev is not None and (hi or hh) else d
   assert p>0;prev=p;hi=hh;n+=1
 assert n==6976
 rnear=(1-rho)*((H-1)**2-F(19,4));rmin=(1-rho)*((H-4)**2-F(19,4)) if H-4>=4 else ((H-4)**2-F(19,4))*(((H-4)**2/4-1)/3-rho)
 assert min(NU*rmin,(NU-nu0)*rnear-F(1,8))==MU
 return n

def pack(m):return [[list(k),list(v)] for k,v in sorted(m.items())]
def unpack(rows):
 m={tuple(k):tuple(v) for k,v in rows}
 assert len(m)==len(rows) and all(len(k)==3 and len(v)==6 and all(type(x) is int for x in k+v) for k,v in m.items())
 return m

def run(A,dt,steps,p,replay=None):
 initial=p.init(A);a=initial;D=p.D;check_field(a)
 if replay is not None:
  assert F(replay["A"])==A and F(replay["dt"])==dt and int(replay["denominator"])==D
  assert unpack(replay["initial"])==initial
  steps=len(replay["segments"])
 frozen=dict(A=str(A),dt=str(dt),denominator=str(D),initial=pack(initial),segments=[])
 C=sqrtup(sum(F(r2(k))*L(k)**2 for k in LOW))/2
 Cw=sqrtup(sum(F(r2(k))*L(k)**2*WEIGHTS[k]**2 for k in LOW))/2
 delta=y=F(0); rows=[]
 for n in range(steps):
  if replay is None:
   arr=p.array(a);mid=p.quant(p.rk(arr,float(dt)/2));end=p.quant(p.rk(p.array(mid),float(dt)/2))
  else:
   mid=unpack(replay["segments"][n]["mid"]);end=unpack(replay["segments"][n]["end"])
  frozen["segments"].append(dict(mid=pack(mid),end=pack(end)))
  v=polynomial(a,mid,end)
  # The exact reference is continuous across segments; verify its endpoint.
  assert {k:add(add(v[0].get(k,ZERO),v[1].get(k,ZERO)),v[2].get(k,ZERO)) for k in set().union(*(set(d) for d in v)) if any(add(add(v[0].get(k,ZERO),v[1].get(k,ZERO)),v[2].get(k,ZERO)))}==end
  for coeff in v:check_field(coeff)
  r0,r1,count=residual(v,D,dt);G,B,drift,weighted=ref_bounds(v,D,initial)
  if 2*G*dt>=1:break
  dnew=up((delta+dt*r0)*expup(G*dt));ynew=up((y+dt*(B*dnew+r1))*expup(2*G*dt))
  margin0=MU-PHI*(drift+C*dnew); theta=weighted+Cw*dnew; margin1=(1-theta)*DV*rweight((H-4)**2);margin=max(margin0,margin1);ok=ynew<NU/16 and margin>0
  row=dict(step=n+1,t=str(dt*(n+1)),residual_L2=str(r0),residual_H1=str(r1),G=str(G),B=str(B),drift=str(drift),error_L2=str(dnew),error_H1=str(ynew),margin=str(margin),unweighted_margin=str(margin0),weighted_margin=str(margin1),weighted_theta=str(theta),modes_full_residual=count,ok=ok)
  rows.append(row); print(f'A={A} t={float(dt*(n+1)):.7f} modes={count} r0={float(r0):.3g} e={float(dnew):.3g} y={float(ynew):.3g} drift={float(drift):.5g} theta={float(theta):.5g} margin={float(margin):.5g} {ok}',flush=True)
  if not ok:break
  a=end;delta=dnew;y=ynew
 return dict(A=str(A),dt=str(dt),filter_error_constant=str(C),weighted_error_constant=str(Cw),rows=rows),frozen

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--A',default='1');ap.add_argument('--dt',default='1/4000');ap.add_argument('--steps',type=int,default=10);ap.add_argument("--replay",type=Path);args=ap.parse_args()
 assert verify_base()==6976
 replay=json.loads(args.replay.read_text()) if args.replay else None
 p=Proposal(replay["denominator"] if replay else None)
 print("frozen replay" if replay else f"proposal modes {len(p.ks)}","denominator digits",len(str(p.D)),flush=True)
 result,frozen=run(F(args.A),F(args.dt),args.steps,p,replay);tag=args.A.replace("/","_")+"_"+args.dt.replace("/","_")
 path=Path(__file__).with_name("result_"+tag+".json");path.write_text(json.dumps(result,indent=2)+"\n")
 if not args.replay:Path(__file__).with_name("reference_"+tag+".json").write_text(json.dumps(frozen,separators=(",",":"))+"\n")
