import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
import sympy as s
x,y,z,t,nu=s.symbols('x y z t nu',real=True)
u0=s.Matrix([s.sin(y),0,s.sin(x)])
grad=u0.jacobian([x,y,z]); e=(u0.dot(u0))/2
assert s.trace(grad)==0 and s.trace(grad*grad)==0
assert s.simplify(u0.dot(s.Matrix([s.diff(e,q) for q in (x,y,z)]))-s.sin(y)*s.sin(2*x)/2)==0
print('symbolic divergence, pressure source, flux divergence: PASS')
def experiment(N,ng,A=1):
 n=np.arange(-N,N+1); f0=np.zeros(len(n));f0[N]=A
 def rhs(t,f):
  return -(1+n*n)*f-A*np.exp(-t)/2*(np.r_[0,f[:-1]]-np.r_[f[1:],0])
 sol=solve_ivp(rhs,[0,.25],f0,method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True)
 assert sol.success
 h,hw=hermgauss(ng); weights=hw[:,None]*hw[None,:]/np.pi
 q,qw=leggauss(32)
 for r in [.125,.25,.5]:
  T=r*r; mass=np.pi**1.5*r**3
  for xc in [-np.pi/4,np.pi/4]:
   yc=np.pi/2
   def metrics(t):
    a=r*r+4*(T-t); xx=xc+np.sqrt(a)*h[:,None]; yy=yc+np.sqrt(a)*h[None,:]
    phase=np.exp(1j*n[:,None]*yy.ravel()[None,:]); f=sol.sol(t)
    g=f@phase; gy=(1j*n*f)@phase
    w=np.imag(np.exp(1j*xx)*g[None,:]); wx=np.real(np.exp(1j*xx)*g[None,:]); wy=np.imag(np.exp(1j*xx)*gy[None,:]); U=A*np.exp(-t)*np.sin(yy); Uy=A*np.exp(-t)*np.cos(yy)
    e=.5*(U*U+w*w); d=Uy*Uy+wx*wx+wy*wy
    # F = integral e*u.grad(phi); z component integrates out exactly
    F=e*U*(-2*(xx-xc)/a)
    return mass*np.array([np.sum(weights*v) for v in [e,d,F]])
   E0,D0,F0=metrics(0); E1,_,_=metrics(T)
   target=-.5*A**3*mass*np.exp(-5*(r*r+4*T)/4)*np.sin(yc)*np.sin(2*xc)
   assert abs(F0-target)<1e-11
   ints=T/2*sum(w*metrics(T/2*(1+x)) for x,w in zip(q,qw));D,F=ints[1:]
   resid=E1-E0+D-F
   print(f'A={A} N={N:2d} GH={ng:2d} r={r:5.3f} x={xc:+.5f} F0={F0:+.10f} IF={F:+.10f} ID={D:.10f} dE={E1-E0:+.10f} residual={resid:+.2e} D/r={D/r:.8f}')
experiment(12,24)
experiment(20,40)
experiment(16,40,4)
experiment(24,56,4)
