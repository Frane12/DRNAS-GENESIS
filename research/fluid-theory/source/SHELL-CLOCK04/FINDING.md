# SHELL-CLOCK04 — angular RMS and heat-memory energy restart
2026-12-13. Parent SPECTRAL-CLOCK03 (4f94e1259186f98c0d26427146485d425b42b8e4); main at audit 863d60d1c3b90dff02dde7a26b8b34b129136666 (RESTART-GATE01 read, independent periodic branch). Mathematical bound, not DNS.

## Derivation
Unforced incompressible R³ NS, real smooth solenoidal H¹ data, ν>0. U=||u||₂², G=||curl u||₂², W=UG. Fourier convention forward (2π)^−3. Write angular RMS with normalized sphere measure. P_n=I−nnᵀ. For a real vector v, RMS_n |(v·n)P_nv| = sqrt(2/15)|v|², since average of z²(1−z²) for z uniform on [−1,1] is 2/15 (symbolic integration checked). For each radial frequency ρ, Minkowski in angular L² applied to the physical-space Fourier integral (phase modulus one) gives RMS_n |P_n Fourier[(u⊗u)](ρn)n| ≤ sqrt(2/15) U/(2π)^3. This is NOT a pointwise directional bound or a reduced Fourier convolution coefficient. The heat multiplier is radial. Therefore Duhamel gives
RMS_n |uhat(t,ρn)| ≤ ρ[Cinit(t,ρ)+K M(t,ρ)]
where K=sqrt(2/15)/(2π)^3, M=∫₀ᵗ exp(−νρ²(t−s))U(s)ds, and for the PRODUCT01 three-Gaussian curl datum
Cinit=A/(2π)^(3/2) sqrt[2 exp(−(1+2νt)ρ²)+(3/2)^6 exp(−(9/4+2νt)ρ²)].
The last bound uses orthogonality of the three coordinate vectors prior to cross product contraction and hence is valid for their different phases. Use |A| for signed amplitude.
For shell [x,y], slab [a,b], h=b−a, U≤Ua. Cinit decreases in ρ and t; M(t,ρ)≤M(a,x)+h Ua. M(b,x)≤e^(−νx²h) M(a,x)+Ua ∫₀ʰ e^(−νx²s) ds. If M_a is an upper bound, propagate it with positive coefficients. Integrating the squared angular RMS with Plancherel bounds low energy at cutoff R by L=(2π)^3(4π/5) Σ_shell (y^5−x^5)[Cinit(a,x)+K(M_a(x)+h Ua)]². U'≤−2νR²(U−L); if L<Ua use U_b≤L+(Ua−L)e^(−2νR²h), otherwise monotonicity. Take min across cutoffs. All inequalities are valid on full-space smooth NS; the assumed small product of this datum ensures existence by PRODUCT01/Miller. Units Cinit=L⁵/T, M=L⁵/T, K dimensionless, U=L⁵/T². For arbitrary large data bound is conditional on existence; no universal regularity conclusion.
## Result
A=1/5, ν=2/25; 80 quarter-unit slabs, 30 shells of width 1/20. Restart at t=19/2, U≤430515667549967/10^15. JOINT02 clock implies entry by T=1077160087838909928492352738359001/58582054964428800000000000000000<18.387203. Previous SPECTRAL03 <22.878502. Rational upper bounds only, not measured entry time. 2/15 symbolically verified, exact rational replay byte-identical. No empirical discretization error claimed. No new native Core or DNS; no early t=2.4 certificate; FT31-I/J not audited this turn.
## Reproduction
```python
from fractions import Fraction as F
from math import isqrt, factorial
import json
D=10**15
p,ph,nu,A=F(333,106),F(355,113),F(2,25),F(1,5)
def up(x): return F(-(-x.numerator*D//x.denominator),D)
def sqrtup(x): return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def sqrtlo(x): return F(isqrt(x.numerator*D*D//x.denominator),D)
def expup(z):
    assert z>=0
    return up(1/sum(z**k/F(factorial(k)) for k in range(13)))
def integral_up(z,h): return min(h,up(h*(1-z/2+z*z/6)))
d=F(13,4)
B=2*A*A*F(3,2)**3*(2*ph/d)*sqrtup(2*ph/d)*expup(3/(2*d))/d**2
U0=up(F(7,2)*A*A*ph*sqrtup(ph)+B)
G0=up(F(20,3)*A*A*ph*sqrtup(ph)+(7/d-3/d**2)*B)
assert U0*G0<27648*p**4*nu**4
w=F(999,1000)*(2*nu)**4*(2*p)**2
r=F(7,6)**6
assert r*w/(2916*p**4*nu**4)<F(2,7)**4
K=up(sqrtup(F(2,15))/(2*p)**3)
K0=up(A/((2*p)*sqrtlo(2*p)))
h=F(1,4); U=U0; M=[F(0)]*30
R=[F(j,20) for j in range(31)]
lam=[nu*x*x for x in R[:-1]]
heat=[expup(l*h) for l in lam]
mem=[integral_up(l*h,h) for l in lam]
fac=(2*ph)**3*4*ph/5
bestT=U0**2/(4*nu*w*r); bestrow=0
for i in range(1,81):
    a=(i-1)*h
    L=F(0); best=U
    for j in range(30):
        x=R[j]
        Cinit=up(K0*sqrtup(2*expup((1+2*nu*a)*x*x)+F(3,2)**6*expup((F(9,4)+2*nu*a)*x*x)))
        C=up(Cinit+K*(M[j]+h*U))
        L=up(L+fac*(R[j+1]**5-x**5)*C*C)
        if L<U:
            best=min(best,up(L+(U-L)*expup(2*nu*R[j+1]**2*h)))
    M=[up(heat[j]*M[j]+mem[j]*U) for j in range(30)]
    U=best
    T=i*h+U**2/(4*nu*w*r)
    if T<bestT: bestT,bestrow=T,i
assert bestrow==38
assert bestT==F(1077160087838909928492352738359001,58582054964428800000000000000000)
print(bestrow*h,bestT,float(bestT))
```
exp upper via reciprocal positive Taylor lower of exp(z), integral upper via exp(−z)≤1−z+z²/2. All rounding outward, D=10^15. The 30-shell partition is an analytic integration bound, not a spectral truncation of the PDE.

## Source index / changelog
Local PRODUCT01 and JOINT02 FINDING read; SPECTRAL03 script and result inspected; RESTART-GATE01 read; 25 open PRs listed, including EXIT64–68 and PACKET-MIN paths, no overwrite. New section: angular RMS and shellwise heat memory. Local full reproduction SHA256 script 768b0dfcf811a4b7d74d3584655561b5541d100412a5818e49645ae0b878f764, JSON 9863a911e6de4d1784f1bbd191af8f35fee0e987be94495f7032747acec6e2e1. Selected separate name, radial/time grids and restart search without new explicit constraints; no bibliographic novelty claim. Connector lacks workflow dispatch/list-all-runs, so no claim of current complete run inventory. Historical PDFs unchanged. Universal regularity remains OPEN.
