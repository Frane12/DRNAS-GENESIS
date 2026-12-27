#!/usr/bin/env python3
"""Independent non-FFT exact-coefficient periodic quadrature with outward arithmetic.
Frozen chi_threshold_00, Euler receives exactly zero viscous terms. The unscaled
viscous components are still audited to expose quadrature. Rounding and analytic
periodic trapezoid tail are separately bounded; no certificate if bounds too wide.
Uses IEEE754 basic operations, each rounded outward; no trig/log library calls.
"""
import argparse,json,math,hashlib,gc,sys
from fractions import Fraction as Q
import numpy as np
sys.set_int_max_str_digits(0)
INF=float('inf')
def dn(x):return np.nextafter(x,-INF)
def up(x):return np.nextafter(x,INF)
def rational(x):
 x=Q(x);f=float(x);g=Q.from_float(f)
 return (float(dn(f)) if g>x else f,float(up(f)) if g<x else f)
class I:
 def __init__(self,l,h=None):self.l=np.asarray(l,dtype=float);self.h=np.asarray(l if h is None else h,dtype=float)
 @staticmethod
 def rat(x):return I(*rational(x))
 @staticmethod
 def use(x):return x if isinstance(x,I) else I.rat(x)
 def __add__(a,b):
  b=I.use(b);return I(dn(a.l+b.l),up(a.h+b.h))
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-I.use(b)
 def __rsub__(a,b):return I.use(b)+-a
 def __mul__(a,b):
  b=I.use(b);xs=np.broadcast_arrays(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);return I(dn(np.minimum.reduce(xs)),up(np.maximum.reduce(xs)))
 __rmul__=__mul__
 def inv(a):
  assert np.all(a.l>0) or np.all(a.h<0)
  return I(dn(1/a.h),up(1/a.l))
 def __truediv__(a,b):return a*I.use(b).inv()
 def __rtruediv__(a,b):return I.use(b)*a.inv()
 def sq(a):
  mn=np.minimum(abs(a.l),abs(a.h));mx=np.maximum(abs(a.l),abs(a.h));mn=np.where((a.l<=0)&(a.h>=0),0,mn)
  return I(np.maximum(0,dn(mn*mn)),up(mx*mx))
 def sum(a):
  # Sequential n-1 addition gamma bound dominates numpy pairwise summation.
  n=a.l.size;assert n<2**32
  def bnd(x):return float(up(up(4*n*n*np.finfo(float).eps)*float(np.max(np.abs(x),initial=0))))
  return I(dn(float(np.sum(a.l))-bnd(a.l)),up(float(np.sum(a.h))+bnd(a.h)))
 def scalar(a):return [float(a.l),float(a.h)]
 def widen(a,e):return a+I.rat(e)*I(-1,1)
def isum(xs):
 z=I(0.)
 for x in xs:z=z+x
 return z
def dot(x,y):return isum(a*b for a,b in zip(x,y))
def sqnorm(x):return isum(a.sq() for a in x)
def log_series(z):
 z2=z.sq();t=z;s=I(0.)
 for k in range(32):
  s=s+t/Q(2*k+1);t=t*z2
 # For m in [1,2], z is <= 1/3; outward endpoints are below 17/50.
 assert np.all(z.l>=-.00000000001) and np.all(z.h<=.34)
 rem=2*Q(17,50)**65/(65*(1-Q(17,50)**2));return (2*s).widen(rem)
LOG2=log_series(I.rat(Q(1,3)))
def log_endpoint(x):
 assert np.all(x>0) and np.all(np.isfinite(x))
 m,e=np.frexp(x);m=I(2*m);z=(m-1)/(m+1);return log_series(z)+I(e.astype(float)-1)*LOG2
def ilog(x):
 l=log_endpoint(x.l);h=log_endpoint(x.h);return I(l.l,h.h)
def atan_bounds(x,n):
 s=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0));t=(-1)**n*x**(2*n+1)/Q(2*n+1)
 return min(s,s+t),max(s,s+t)
a,b=atan_bounds(Q(1,5),55);c,d=atan_bounds(Q(1,239),30);PIL=16*a-4*d;PIH=16*b-4*c
assert Q(314,100)<PIL<PIH<Q(22,7)
def trig_table(N):
 cosl=[];cosh=[];sinl=[];sinh=[];mid=(PIL+PIH)/2
 for j in range(2*N):
  k=j if j<=N else j-2*N;x=Q(k,N)*mid;xe=abs(Q(k,N))*(PIH-PIL)/2
  c=sum(((-1)**l*x**(2*l)/math.factorial(2*l) for l in range(24)),Q(0))
  s=sum(((-1)**l*x**(2*l+1)/math.factorial(2*l+1) for l in range(24)),Q(0))
  ec=abs(x)**47/Q(math.factorial(47))+xe;es=abs(x)**48/Q(math.factorial(48))+xe
  cosl.append(rational(c-ec)[0]);cosh.append(rational(c+ec)[1]);sinl.append(rational(s-es)[0]);sinh.append(rational(s+es)[1])
 return (np.asarray(cosl),np.asarray(cosh),np.asarray(sinl),np.asarray(sinh))
def ca(x,y):return (x[0]+y[0],x[1]+y[1])
def cm(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def ci(x,k):return (-k*x[1],k*x[0])
def cab(x):return abs(x[0])+abs(x[1])
def cabs2(x):return x[0]*x[0]+x[1]*x[1]
def deriv(v,k,alpha):
 y=v
 for j,n in enumerate(alpha):
  for i in range(n):y=ci(y,k[j])
 return y
def key(i,j=None):
 a=[0,0,0];a[i]+=1
 if j is not None:a[j]+=1
 return tuple(a)
zero=(0,0,0);alphas=[zero]+[key(i) for i in range(3)]+list(dict.fromkeys(key(i,j) for i in range(3) for j in range(3)))
def exact_setup(seed):
 exact=seed['exact_modes'];assert hashlib.sha256(json.dumps(exact,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()==seed['field_sha']
 u={tuple(k):[tuple(Q(z) for z in v) for v in vv] for k,vv in exact};w={}
 for k,v in u.items():
  w[k]=[ci(ca(tuple(k[j]*x for x in v[l]),tuple(-k[l]*x for x in v[j])),1) for j,l in [(1,2),(2,0),(0,1)]]
  assert all(sum(k[j]*v[j][a] for j in range(3))==0 for a in range(2))
 U=sum((cabs2(v) for x in u.values() for v in x),Q(0));Z=sum((cabs2(v) for x in w.values() for v in x),Q(0));A=sum((sum(k0*k0 for k0 in k)*sum(cabs2(v) for v in x) for k,x in w.items()),Q(0))
 # P=mean omega_i * ∂j u_i * omega_j, exact closed triads.
 P=(Q(0),Q(0))
 for a,wa in w.items():
  for b,ub in u.items():
   c=tuple(-a[j]-b[j] for j in range(3))
   if c not in w:continue
   for i in range(3):
    for j in range(3):P=ca(P,cm(cm(wa[i],ci(ub[i],b[j])),w[c][j]))
 assert P[1]==0 and U>0 and Z>0;return u,w,U,Z,A,P[0]
def jets(tab,N,shift,u,w,start,stop):
 i=2*np.arange(N)[:,None,None]+shift;j=2*np.arange(N)[None,:,None]+shift;k=2*np.arange(start,stop)[None,None,:]+shift
 shape=(N,N,stop-start)
 val={z:{a:[I(np.zeros(shape)) for i in range(3)] for a in alphas} for z in ('u','w')}
 for kk in u:
  if kk<=tuple(-x for x in kk):continue
  phase=(kk[0]*i+kk[1]*j+kk[2]*k)%(2*N);cs=I(tab[0][phase],tab[1][phase]);sn=I(tab[2][phase],tab[3][phase])
  for z,mp in [('u',u),('w',w)]:
   for a in alphas:
    for l,x in enumerate(mp[kk]):
     re,im=deriv(x,kk,a)
     if re:val[z][a][l]=val[z][a][l]+2*I.rat(re)*cs
     if im:val[z][a][l]=val[z][a][l]-2*I.rat(im)*sn
 return val
def primitive(val,Z,A,p,eps):
 u,w=val['u'],val['w'];om=w[zero];G=[[u[key(j)][i] for j in range(3)] for i in range(3)];dw=[[w[key(j)][i] for j in range(3)] for i in range(3)]
 d2w=[[[w[key(j,l)][i] for l in range(3)] for j in range(3)] for i in range(3)]
 q=[dot(G[i],om) for i in range(3)];vs=[q[i]-I.rat(p)*om[i] for i in range(3)];rho=sqnorm(om)/Z;r=rho+eps;b=ilog(r/eps)
 j=dot(om,q)/Z;dj=j-I.rat(p)*rho;d=isum(dw[i][l].sq() for i in range(3) for l in range(3))/Z
 dr=[2*isum(om[i]*dw[i][l] for i in range(3))/Z for l in range(3)]
 gv=[x/r for x in dr];gd=[2*isum(dw[i][j]*d2w[i][j][l] for i in range(3) for j in range(3))/Z for l in range(3)]
 hv=[[2*(isum(dw[i][j]*dw[i][l]+om[i]*d2w[i][j][l] for i in range(3)))/Z/r-dr[j]*dr[l]/r.sq() for l in range(3)] for j in range(3)]
 homega=isum(d2w[i][j][l].sq() for i in range(3) for j in range(3) for l in range(3))/Z
 divF=[isum(dw[a][l]*u[key(a,l)][i] for a in range(3) for l in range(3)) for i in range(3)]
 dq=[[isum(u[key(j,l)][i]*om[j]+G[i][j]*dw[j][l] for j in range(3)) for l in range(3)] for i in range(3)]
 mix=isum(dw[i][l]*dq[i][l] for i in range(3) for l in range(3))/Z
 strain=isum(dw[i][j]*dw[i][l]*G[l][j] for i in range(3) for j in range(3) for l in range(3))/Z
 fisherstrain=r*isum(gv[i]*G[i][j]*gv[j] for i in range(3) for j in range(3))
 f=dot(om,divF)/Z;vnorm=sqnorm(vs)/Z
 out=dict(B=rho*b,C0=rho-eps*b,V0=vnorm,Vb=b*vnorm,F0=f,Fb=b*f,mix=mix,strain0=strain,strainb=b*strain,Fisher_strain=fisherstrain,H0=homega,Hb=b*homega,
  Fisher_Hessian=-r*isum(hv[j][l].sq() for j in range(3) for l in range(3)),density_gradient_cross=-4*dot(gv,gd),density_gradient_cross_alt=4*d*isum(hv[j][j] for j in range(3)),density_log_gradient=2*d*sqnorm(gv),density_square=-2*d.sq()/r)
 # All ladder directionals computed separately, no cancellation assumed.
 for nu in [Q(1,100),Q(1,10000),Q(1,1000000),Q(1,100000000),Q(0)]:out['directional_'+str(nu)]=2*(dj+nu*I.rat(A/Z)*rho).sq()/r
 return {k:x.sum() for k,x in out.items()}
def combine(a,Z,A,p,c):
 B=a['B'];C0=a['C0'];Be=B-C0
 V=dict(weighted_vorticity_Hessian=-2*(a['Hb']+B*a['H0']),Fisher_Hessian=a['Fisher_Hessian'],density_gradient_cross=a['density_gradient_cross'],density_log_gradient=a['density_log_gradient'],density_square=a['density_square'])
 rows=[]
 for nu in [Q(1,100),Q(1,10000),Q(1,1000000),Q(1,100000000),Q(0)]:
  terms={}
  for name,C,coeff in [('Qsp',C0,2*nu*(B+C0)),('QKsp',B,4*nu*B)]:
   t=dict(centered_stretching_variance=a['Vb']-C*a['V0'],physical_directional=a['directional_'+str(nu)],mixed_div_FJ=-2*nu*(a['Fb']-C*a['F0']),mixed_gradient_q=coeff*a['mix'],weighted_strain=-2*nu*(a['strainb']+B*a['strain0']),Fisher_strain=-nu*a['Fisher_strain'],Fisher_viscous_total=nu*nu*isum(V.values()))
   if not nu:
    for k in ('mixed_div_FJ','mixed_gradient_q','weighted_strain','Fisher_strain','Fisher_viscous_total'):t[k]=I(0.)
   terms[name]=dict(raw_terms={k:v.scalar() for k,v in t.items()},raw_total=isum(t.values()).scalar())
  rows.append(dict(nu=str(nu),terms=terms,V_components={k:(nu*nu*v).scalar() if nu else [0.,0.] for k,v in V.items()}))
 return dict(B=B.scalar(),C0=C0.scalar(),Be=Be.scalar(),unscaled_Fisher={k:v.scalar() for k,v in V.items()},unscaled_cross_alt=a['density_gradient_cross_alt'].scalar(),rows=rows)
# Independent rigorous primitive quadrature tail using analytic strip in each coordinate,
# with rational coefficient L1 envelopes and no floating transcendental bounds.
def analytic(u,w,Z,A,p,eps,N):
 errors={}
 for axis in range(3):
  W0=sum((cab(v) for vv in w.values() for v in vv),Q(0));K=max(abs(k[axis]) for k in w);eta=Q(1,2)
  while True:
   if eta*K>=1:eta/=2;continue
   delta=sum((cab(v)*(eta*abs(k[axis]))/(1-eta*abs(k[axis])) for k,vv in w.items() for v in vv),Q(0))
   if delta*(2*W0+delta)/Z<=eps/2:break
   eta/=2
  def envelope(mp,order):
   return sum((cab(v)*(sum(abs(x) for x in k)**order)/(1-eta*abs(k[axis])) for k,vv in mp.items() for v in vv),Q(0))
  W=envelope(w,0);D1=envelope(w,1);D2=envelope(w,2);G=envelope(u,1);G2=envelope(u,2)
  rho=W*W/Z;R=rho+eps;inv=2/eps;bnd=Q(2);x=R/eps
  while x>1:x/=2;bnd+=1
  d=D1*D1/Z;dr=2*W*D1/Z;ddr=2*(D1*D1+W*D2)/Z;gv=dr*inv;gd=2*D1*D2/Z;hv=ddr*inv+dr*dr*inv*inv;vnorm=(G*W+abs(p)*W)**2/Z
  f=W*D1*G2/Z;mix=D1*(G2*W+G*D1)/Z;strain=D1*D1*G/Z;H=D2*D2/Z
  M=dict(B=rho*bnd,C0=rho+eps*bnd,V0=vnorm,Vb=bnd*vnorm,F0=f,Fb=bnd*f,mix=mix,strain0=strain,strainb=bnd*strain,Fisher_strain=R*gv*gv*G,H0=H,Hb=bnd*H,
   Fisher_Hessian=R*hv*hv,density_gradient_cross=4*gv*gd,density_gradient_cross_alt=4*d*hv,density_log_gradient=2*d*gv*gv,density_square=2*d*d*inv)
  for nu in [Q(1,100),Q(1,10000),Q(1,1000000),Q(1,100000000),Q(0)]:M['directional_'+str(nu)]=2*((W*G*W/Z)+(abs(p)+nu*A/Z)*rho)**2*inv
  # exp(eta*N)>=positive truncated Taylor series. 3D product telescopes one axis at a time.
  expL=sum(((eta*N)**j/math.factorial(j) for j in range(61)),Q(0));assert expL>1
  for k,v in M.items():errors[k]=errors.get(k,Q(0))+2*v/(expL-1)
  print('STRIP_AXIS',axis,str(eta),float(eta*N),flush=True)
 return errors
def main():
 ap=argparse.ArgumentParser();ap.add_argument('fixture');ap.add_argument('out');ap.add_argument('--N',type=int,required=True);a=ap.parse_args();obj=json.load(open(a.fixture));seed=next(x for x in obj['fields'] if x['id']=='chi_threshold_00')
 u,w,U,Z,A,P=exact_setup(seed);assert max(max(abs(x) for x in k) for k in u)<=4
 eps=Q(1,16);p=P/Z;c=Z/U;N=a.N;tab=trig_table(N);errors=analytic(u,w,Z,A,p,eps,N);rows=[]
 for shift in [0,1]:
  accum={}
  for start in range(0,N,4):
   vals=jets(tab,N,shift,u,w,start,min(N,start+4));v=primitive(vals,Z,A,p,eps)
   for k,x in v.items():accum[k]=accum.get(k,I(0.))+x
   del vals;gc.collect()
  accum={k:x/Q(N**3) for k,x in accum.items()};arith=combine(accum,Z,A,p,c)
  broad={k:x.widen(errors[k]) for k,x in accum.items()}
  # No positive entropy lower assumed for wide analytic intervals; raw Euler numerator formula
  # is still valid, no divide by Be. Large bounds are genuine abstentions.
  rigorous=combine(broad,Z,A,p,c)
  row=dict(N=N,shift_half_grid_all_axes=bool(shift),field_sha=seed['field_sha'],physical_exact=dict(U=str(U),Z=str(Z),A=str(A),P=str(P)),arithmetic_primitive={k:x.scalar() for k,x in accum.items()},analytic_primitive_error_exact={k:str(v) for k,v in errors.items()},analytic_primitive_error_float={k:float(v) for k,v in errors.items()},quadrature_arithmetic=arith,continuum_enclosure=rigorous)
  rows.append(row);json.dump(dict(scope='NonFFT exact rational Fourier coefficient trig intervals, outward IEEE arithmetic and exact rational analytic trapezoid primitive tail. Huge valid tails imply abstention, not mathematical failure. Euler viscosity terms exact0.',rows=rows),open(a.out,'w'),sort_keys=True)
  print('NONFFT_SHIFTED_EULER_CERT',json.dumps(dict(N=N,shift=shift,Euler=arith['rows'][-1],unscaled_Fisher=arith['unscaled_Fisher'],cross_alt=arith['unscaled_cross_alt'],Euler_continuum=rigorous['rows'][-1],errors={k:float(v) for k,v in errors.items()})),flush=True)
if __name__=='__main__':main()