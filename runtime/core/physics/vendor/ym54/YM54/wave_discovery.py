"""Search a finite operator library; infer coefficients from nonrelativistic mechanics.
The phase postulate, complex wavefunction and free dispersion are supplied physics.
No assertion that dimensional analysis alone implies quantum mechanics.
"""
import sympy as s
import numpy as np
import random,json
from pathlib import Path
P=Path(__file__).resolve().parent
D=s.Matrix([[1,1,0,1],[2,0,1,2],[-1,0,-1,-2]]) # hbar,m,c,V
E=s.Matrix([1,2,-2]); names=['hbar','m','c','V']
terms=[]
for r in range(4): # Laplacian powers 0..3
 for v in range(4): # nonnegative powers of V
  x=D[:,:3].inv()*(E+s.Matrix([0,2*r,0])-v*D[:,3]); ex=tuple(map(int,x))+(v,)
  assert all(a==b for a,b in zip(x,ex[:3]))
  assert D*s.Matrix(ex)+s.Matrix([0,-2*r,0])==E
  terms.append((r,ex))
# first-order time term: dimension E*T, require no c or V in coefficient
x=D[:,:2].gauss_jordan_solve(E+s.Matrix([0,0,1]))[0];assert tuple(x)==(1,0)
# Supply physical inputs: p=hbar*k, E=p^2/(2m)+V, phase exp(i(kx-Et/hbar)).
# Complex factor i follows phase convention, not dimensional analysis.
def feature(term,h,m,c,V,k):
 r,ex=term
 return s.prod(a**b for a,b in zip((h,m,c,V),ex))*(-k*k)**r
rng=random.Random(52026)
def sample():
 h,m,c,V,k=[s.Rational(rng.randrange(1,10),rng.randrange(1,6)) for _ in range(5)]
 return h,m,c,V,k
train=[sample() for _ in range(32)];test=[sample() for _ in range(64)]
def target(h,m,c,V,k):return (h*k)**2/(2*m)+V
X=s.Matrix([[feature(t,*row) for t in terms] for row in train]);Y=s.Matrix([target(*row) for row in train]);assert X.rank()==len(terms)
coef=X.gauss_jordan_solve(Y)[0]; assert X*coef==Y
errs=[abs(sum(c*feature(t,*row) for c,t in zip(coef,terms))-target(*row)) for row in test];assert max(errs)==0
# Additional independent analytic control: quantum harmonic oscillator eigenfunctions;
# exact derivative identities, not experimental data.
z=s.symbols('x',real=True);res=[]
for n in range(8):
 psi=s.hermite(n,z)*s.exp(-z*z/2)
 out=0
 for c,(r,ex) in zip(coef,terms):
  if c:out+=c*(z*z/2)**ex[3]*s.diff(psi,z,2*r)
 delta=s.simplify(out-(s.Rational(1,2)+n)*psi);assert delta==0;res.append(str(delta))
# FFT evolution in dimensionless units hbar=m=1, using discovered free operator.
# Compare with known analytic Gaussian spreading, not used in training.
N=2048;L=80.;xx=np.arange(N)*L/N-L/2;dx=L/N;kk=2*np.pi*np.fft.fftfreq(N,d=dx);sig=1.4;k0=2.1
psi=np.exp(-xx**2/(4*sig**2)+1j*k0*xx);psi/=np.sqrt(np.sum(abs(psi)**2)*dx);f=np.fft.fft(psi)
energy=np.zeros(N)
for co,(r,ex) in zip(coef,terms):
 if co and ex[3]==0:energy+=float(co)*(-kk**2)**r
rows=[]
for t in np.linspace(0,8,81):
 w=np.fft.ifft(f*np.exp(-1j*energy*t));p=abs(w)**2;norm=np.sum(p)*dx;mean=np.sum(xx*p)*dx;std=np.sqrt(np.sum((xx-mean)**2*p)*dx)
 rows.append([float(t),float(norm),float(mean),float(std),float(np.sqrt(sig**2+t*t/(4*sig**2)))])
rows=np.array(rows);np.savetxt(P/'wavepacket.csv',rows,delimiter=',',header='time,norm,mean,sigma_numeric,sigma_analytic',comments='')
result={'candidates':len(terms),'rank':X.rank(),'training':len(train),'holdout':len(test),'max_exact_holdout_error':str(max(errs)),'time_coefficient':list(map(str,x)),'terms':[{'laplacian_power':r,'exponents':dict(zip(names,ex)),'coefficient':str(co)} for co,(r,ex) in zip(coef,terms)],'oscillator_symbolic_controls':len(res),'fft_nodes':N,'fft_times':len(rows),'max_norm_error':float(np.max(abs(rows[:,1]-1))),'max_width_error':float(np.max(abs(rows[:,3]-rows[:,4]))),'max_center_error':float(np.max(abs(rows[:,2]-k0*rows[:,0])))}
json.dump(result,open(P/'wave_summary.json','w'),indent=2); print(json.dumps(result,indent=2))
