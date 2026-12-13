# TAIL-GATE07 — grouped dyadic shells and signed continuation gate on R³
2026-12-13. Source: user-supplied DRNAS_Kriterij_nastavka_R3.pdf, 7 pp., SHA256 9322fad301fdec9623979ab2f4a3025f746d62a385c192b3ea8b203ab449b400 (historical private-research label retained). Extends its pp.1–4, GEOMETRY12 and SIGNED-SHELL05 angular identity. Current main audited at 2410ce65da1bb9f753af466dc213311468e4f4a0, FT31-SHARP-TURN01 read; 25 open PRs listed, separate path, no overwrite. New sufficient conditional estimate, no claim of bibliographic novelty.

## TG7.1 Grouped shell bound
Same assumptions as supplied PDF: unforced incompressible R³ NS, ν>0, real solenoidal H^s initial data, s>5/2, strong smooth solution on [0,T), finite T; unitary Fourier transform with radian wavevector and physical Lebesgue norms. F_K=||P_{≥K}u||₂²/2, A_K=sup_{t<T} F_K(t), M=sup_{K≥K0,dyadic} K A_K. Assume M finite. Local strain S=sym∇u, not the global velocity correlation tensor of TENSOR06. For each fixed x and symmetric trace-free B with Frobenius norm 1, use n=ξ/|ξ|, P_n=I−nnᵀ and sphere mean |P_n B n|²=1/5. For a radial band [l,r), the inverse Fourier contribution contracted with B is at most
(1/(sqrt(10)π)) sqrt(E_[l,r) (r⁵−l⁵)/5),
where E_[l,r)=∫_{l≤|ξ|<r}|uhat|² dξ. This follows by Cauchy–Schwarz and angular integration of |ξ|²|P_n B n|². Sum bands before taking the supremum over B (or take triangle bound).
For R≥K0 choose dyadic L≤R<2L, x=R/L. Each full dyadic band [K,2K) has E≤2M/K. Its bound with the common prefactor omitted is sqrt(62M/5) K². For partial band [L,R), E≤2M/L. Summing full bands K<L gives bound sqrt(M)R² f(x), where
f(x)=[sqrt(62/5)/3+sqrt((2/5)(x⁵−1))]/x².
Alternatively group [L/2,L) and [L,R) into one band, using their *shared* energy E≤4M/L, rather than separately bounding their energies. All smaller full bands K<L/2 sum to at most sqrt(62M/5)L²/12. The resulting bound is sqrt(M)R² g(x), where
g(x)=[sqrt(62/5)/12+sqrt((4/5)(x⁵−1/32))]/x².
If L=K0, use the actual intersection with [K0,R), whose energy and radial factor are bounded by those of the displayed enlarged-band estimate; no tail assumption below K0 is required.
The minimum of the two bounds is valid. The rational certificate below verifies min(f,g) < c=247/200 on the entire closed interval [1,2]. Consequently ||P_[K0,R)S||∞≤b R², b=c sqrt(M)/(sqrt(10)π). Use the same low-frequency constant a=(2π)^(-3/2)sqrt(4π K0⁵/5)||u0||₂ as pp.2–3 of the source; ||P_<R S||∞≤a+bR² also for R<K0. Units: M=L⁴/time², b=L²/time, a=1/time.

## TG7.2 Continuation
As in source p.3, (|S|−a−b s)_+≤|P_{≥sqrt(s)}S| pointwise. Square and integrate over space and s≥0. Plancherel + Tonelli yield ∫(|S|−a)_+³≤3b||∇S||₂² for b>0 (b=0 by positive limit). Since z³≤3az²+(z−a)_+³, X=||S||₂², Y=||∇S||₂² satisfy ∫|S|³≤3aX+3bY. Miller's exact unforced strain identity X'+2νY=−4∫det S and trace-free determinant bound |det S|≤|S|³/(3sqrt(6)) yield
X'+2[ν−2b/sqrt(6)]Y≤(4a/sqrt(6))X.
Hence if limsup_{dyadic K→∞} K A_K/ν² < C*=15π²/c²=(600000/61009)π²≈97.0637551944, choose K0 with strict positive dissipation; Gronwall bounds X uniformly, ||∇u||₂²=2X, H¹ local continuation (or L6/Serrin) extends past T. Old sufficient threshold 45π²/7≈63.4474568641; exact relative factor (600000/61009)/(45/7)≈1.52982893. Neither constant is asserted optimal. No new proof of hypothesis for arbitrary data. Source for strain identity: E. Miller, A Regularity Criterion for the Navier–Stokes Equation Involving Only the Middle Eigenvalue of the Strain Tensor, Arch. Rational Mech. Anal. 235 (2020), 99–139, DOI 10.1007/s00205-019-01419-z. The new coefficient is a derivation here, not attributed to Miller.

## TG7.3 Signed feeding memory
For H=P_{≥2K}u, F=F_{2K}, D=||∇H||₂², Π=−⟨H,(u·∇)u⟩, exact full NS balance is F'=Π−νD, pressure cancels. D≥8K²F. Thus F'+8νK²F≤Π, and define
Z_signed(K,T)=sup_{0≤t<T} ∫₀ᵗ exp(−8νK²(t−s))Π(s) ds ≥0.
Then A_{2K}≤F_{2K}(0)+Z_signed. This retains both signs of transfer. Independently, the supplied PDF's Young envelope Z_K (positive-power-square, kernel 4νK²) remains valid. Take min of the two (neither is assumed to dominate for every flow). Since H¹ initial data imply K F_{2K}(0)→0, sufficient condition is limsup K min(Z_signed,Z_K)/ν² < C*/2=(300000/61009)π²≈48.5318775972. By contraposition a finite maximal T requires limsup ≥ C*/2. This does not exclude singularity unless the required uniform bound is derived. Retain source p.7 counterexample: initial empty tail cannot replace time-dependent sup. Relative contraction Z≤q A_K with q<1/2 is another sufficient condition and unchanged. Units Π=L⁵/time³, Z=L⁵/time². Do not equate signed Z with |Π| or Π_+.

## TG7.4 Exact arithmetic certificate
```python
from fractions import Fraction as F
from math import isqrt
D=10**12
N=1000
c=F(247,200)
def sqrt_up(x):
    assert x>=0
    y=F(isqrt(x.numerator*D**2//x.denominator)+1,D)
    assert y*y>=x
    return y
s=sqrt_up(F(62,5))
rows=[]
for i in range(N):
    a=1+F(i,N); b=1+F(i+1,N)
    f=(s/3+sqrt_up(F(2,5)*(b**5-1)))/a**2
    g=(s/12+sqrt_up(F(4,5)*(b**5-F(1,32))))/a**2
    v=min(f,g)
    assert v<c
    rows.append(v)
assert max(rows)==F(8801775233881,7133292000000)
assert c-max(rows)==F(7840386119,7133292000000)
assert 15/c**2==F(600000,61009)
assert 15/c**2>F(45,7)
print(max(rows),15/c**2)
```
For x in [a,b], numerators of f,g are increasing and denominator x²≥a². These interval majorants cover the full continuum; not sampled-point testing. Max upper envelope 1.2339008740818405, strict rational margin 7840386119/7133292000000. 1000/1000 pass. Local script SHA256 92321bd9fe9a14a546d6ea347369c7af7b336d1e4d4048b4f4c39cd98bd6f3cd; JSON 110e8fea78ac3383e0e1d7d3ccbd2fa0e77d9b90cea5d193bcca470b26af171b. Decimal values illustrative, strict threshold expressed exactly.

## Provenance / limitations
Supplied PDF pp.1–7 inspected, including its nine periodic integrations (two data families, ν=.4, grids up to 96³, finite time/finite cutoffs), not independently rerun. They remain empirical evidence, not R³ uniform tail control. No new DNS or native Core in this cycle; no workflow dispatch/list-all-runs capability. Independently selected adjacent-shell grouping, rational c, and 1000 subintervals; no claim of optimality or independent referee review. Current unresolved task: apriori control of the signed high-frequency transfer memory for arbitrary smooth initial data, including all scales and times near T. No universal global regularity claim. Historical source PDF preserved.
