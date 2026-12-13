# SPECTRAL-CLOCK03 — low-frequency energy restart
2026-12-13. Parent JOINT-CLOCK02 (40b4dcaf668222f5753a5b5966211b5239de74fa). Mathematical supplement, not DNS, no claim of bibliographic novelty.

## Verified derivation
Unforced incompressible NS on R³, real solenoidal H¹ data, ν>0. U=||u||₂², G=||curl u||₂², W=UG. Fourier normalization (2π)^(-3) forward. For the PRODUCT01 three-Gaussian curl datum, orthogonality of e_i and the contraction of k-cross-product give |uhat_0(k)|≤|k| C0 with C0=A sqrt(2+(3/2)^6)/(2π)^(3/2), regardless of Gaussian phases. For k≠0 and n=k/|k|, P_k(u⊗u)n=(u·n)P_k u has norm ≤|u|²/2 pointwise (real u). Thus the projected nonlinear Fourier source has norm ≤ |k| U/(2(2π)^3); Duhamel and heat contraction imply |uhat(t,k)|≤|k|[C0+∫₀ᵗ U(s)ds/(2(2π)^3)]. By Plancherel, actual low-mode energy Ulow≤L=(2π)^3(4π/5)R^5[C0+∫₀ᵗU/(2(2π)^3)]². Energy identity gives U'≤−2νR²(U−Ulow)≤−2νR²(U−L). On a slab [a,b], monotonic U and an upper bound Ua imply integral_U(b)≤integral_U(a)+(b−a)Ua. Freeze the resulting upper L over the slab. If L<Ua, U(b)≤L+(Ua−L)exp(−2νR²(b−a)); otherwise retain Ua. Taking the minimum of rigorous candidates is valid. R may be chosen independently per slab. Units C0=L⁵/T, R=L⁻¹, low-energy L as a variable has units length⁵/time². The pointwise nonlinear estimate includes the full pressure projection, not a linearized or periodic PDE.

## Result
A=1/5, ν=2/25; PRODUCT01 moment formulas and Miller small-product criterion ensure global smoothness for this datum. JOINT02 restart at t=10 is legitimate; if W is already below w, it remains there, else entry occurs by t=10+U(10)^2/(4νwr), w=.999(2ν)^4(2π_lower)^2, r=(7/6)^6. Rational replay: U(10)≤518249740772571/10^15; T≤446756539152976415457029391221723/19527351654809600000000000000000<22.878502<23. Previous JOINT02 bound 32.468111. 40 quarter-unit slabs, 41 candidate cutoffs per slab, no DNS, all arithmetic exact except explicitly outward rational rounding. Does not certify a Picard prefix to 2.4 or establish regularity for arbitrary data. For large W₀, restarting requires survival to the restart and the JOINT02 entry time. Finite energy alone does not ensure survival.

## Reproduction (Python standard library)
```python
from fractions import Fraction as F
from math import isqrt, factorial
D=10**15
p,ph,nu,A=F(333,106),F(355,113),F(2,25),F(1,5)
def up(x): return F(-(-x.numerator*D//x.denominator),D)
def sqrtup(x): return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def sqrtlo(x): return F(isqrt(x.numerator*D*D//x.denominator),D)
def expup(z):
    assert 0<=z<=1
    return sum((-z)**k/F(factorial(k)) for k in range(13))
d=F(13,4)
B=2*A*A*F(3,2)**3*(2*ph/d)*sqrtup(2*ph/d)*expup(3/(2*d))/d**2
U0=up(F(7,2)*A*A*ph*sqrtup(ph)+B)
G0=up(F(20,3)*A*A*ph*sqrtup(ph)+(7/d-3/d**2)*B)
assert U0*G0<27648*p**4*nu**4
w=F(999,1000)*(2*nu)**4*(2*p)**2
r=F(7,6)**6
assert r*w/(2916*p**4*nu**4)<F(2,7)**4
C0=up(A*sqrtup(2+F(3,2)**6)/((2*p)*sqrtlo(2*p)))
h=F(1,4); U=U0; I=F(0)
for i in range(1,41):
    I=up(I+h*U)
    C=up(C0+I/(2*(2*p)**3))
    best=U
    for j in range(20,101,2):
        R=F(j,100); L=up((2*ph)**3*4*ph/5*R**5*C*C)
        if L>=U: continue
        v=up(L+(U-L)*expup(2*nu*R**2*h))
        best=min(best,v)
    U=best
T=40*h+U**2/(4*nu*w*r)
assert U==F(518249740772571,10**15)
assert T==F(446756539152976415457029391221723,19527351654809600000000000000000)
assert T<F(23)
print(U,T,float(T))
```

## Provenance / changelog
Read and replayed JOINT-CLOCK02 local archive (7/7 checksums before and after replay), PRODUCT01 FINDING and rational code. Main read 40b4dcaf; reviewed listing of 25 open PRs, no edits to parallel EXIT or PACKET paths. Reference: Miller, Nonlinearity 33 (2020), global regularity for almost two dimensional initial data; Zhang–Liu arXiv:2612.05338 for 2ν Fourier threshold (preprint; basic 1/2 bound also follows by the physical-space projection estimate above for the low-mode estimate, not by itself a proof of the Fourier convolution norm estimate). New analytic result with exact rational replay, no new native DNS/workflow dispatch, no FT31-I/J audit. Selected slab/cutoff grid and separate supplement without explicit new user specification. No changes to historical PDFs. Universal regularity remains open.
