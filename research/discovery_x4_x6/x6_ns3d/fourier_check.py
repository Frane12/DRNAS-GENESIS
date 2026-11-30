"""Independent numerical Fourier checks of the exact compact-support counterexample.
Rectangular cutoff |k_i|<=N, periodic averages; tensor separable quadrature.
"""
import json, math
from itertools import product
from functools import lru_cache
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as s
root=Path(__file__).parent
R=json.loads((root/'results.json').read_text()); x=s.symbols('x'); m=R['bump_degree']
A=[[(float(c),tuple(p),tuple(d)) for c,p,d in f] for f in R['potential']]
def diff(f,i):return [(c,p,tuple(a+int(j==i) for j,a in enumerate(d))) for c,p,d in f]
def neg(f):return [(-c,p,d) for c,p,d in f]
def curl(A):return [diff(A[(i+2)%3],(i+1)%3)+neg(diff(A[(i+1)%3],(i+2)%3)) for i in range(3)]
u=curl(A); w=curl(u)
def eval_balances(integral):
 return dict(E=sum(integral(f,f) for f in u)/2,Z=sum(integral(f,f) for f in w)/2,P=sum(integral(diff(f,j),diff(f,j)) for f in w for j in range(3)),S=sum(integral(w[i],w[j],diff(u[i],j)) for i in range(3) for j in range(3)))
def make_integral(avg):
 def integral(*fields):
  return sum(math.prod(t[0] for t in terms)*math.prod(avg(tuple(sorted((p[j],d[j]) for _,p,d in terms))) for j in range(3)) for terms in product(*fields))
 return integral
# independent Gauss-Legendre integration of expanded one-dimensional factors
xx,ww=leggauss(32)
@lru_cache(None)
def gvals(p,d):return s.lambdify(x,s.diff(x**p*(1-x*x)**m,x,d),'numpy')(xx)
@lru_cache(None)
def gavg(factors):return float(np.dot(ww,np.prod([gvals(p,d) for p,d in factors],axis=0)))
ind=eval_balances(make_integral(gavg))
assert max(abs(ind[k]/R['integrals_float'][k]-1) for k in ind)<1e-9
# A_delta is delta times base potential evaluated at x/delta, so curl has unit amplitude.
# Apply global delta to each integral of fields; derivative scaling supplied via (ik)^d.
xx,ww=leggauss(128)
rows=[]
for scale,N in [(1,8),(1,16),(2,32),(4,64),(8,128),(16,256),(32,512)]:
 delta=1/scale; ks=np.arange(-N,N+1); phase=np.exp(-1j*np.outer(ks,delta*xx)); L=3*N+1
 # no aliasing for products up to 3 factors, L>3N; Fourier series via FFT.
 @lru_cache(None)
 def vals(p,d):
  c=(delta/(2*np.pi))*(phase@(ww*xx**p*(1-xx*xx)**m))*(1j*ks)**d
  arr=np.zeros(L,dtype=complex); arr[ks%L]=c
  z=np.fft.ifft(arr)*L
  assert np.max(abs(z.imag))<1e-8*max(1,np.max(abs(z.real)))
  return z.real
 @lru_cache(None)
 def avg(factors):return float(np.mean(np.prod([vals(p,d) for p,d in factors],axis=0)))
 # include potential factor delta in velocity and derivatives: product 2 or 3 terms.
 int0=make_integral(avg)
 def inte(*fields):return delta**len(fields)*int0(*fields)
 b=eval_balances(inte); assert b['S']>0
 nu=.01; lower=b['S']**2/(16*nu**2*b['E']*b['Z']*b['P']); amp=2*nu*b['P']/b['S']
 sextic=b['P']/(2*b['Z']*(1+(amp*amp*b['E'])**2))
 exact=R['scales'][int(math.log2(scale))]['b_lower_bound']
 rows.append(dict(scale=scale,cutoff=N,grid=L,**b,amp=amp,quartic_lower=lower,sextic_lower_at_same_amp=sextic,ratio_to_exact=lower/exact))
 print(scale,N,lower,lower/exact,sextic)
(root/'fourier_results.json').write_text(json.dumps(dict(independent_gauss=ind,rows=rows,scope='Numerical Fourier truncation lower-bound witnesses; exact divergence proven separately. Full divergence-free rectangular Galerkin cutoff, not a simulation of time evolution.'),indent=2))
