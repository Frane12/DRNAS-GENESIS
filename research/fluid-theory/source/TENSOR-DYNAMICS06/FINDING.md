# TENSOR-DYNAMICS06 — signed pressure–viscosity balance and reference transfer
2026-12-13. Extends SIGNED-SHELL05 (44036eeea08ef63cf427bc651a82ac0de158193a). Main audited at 413dc9c5f72033ccc5e6ddf75f920fc47ab00a47; RESTART-GATE02 read, independent periodic branch. No claim of bibliographic novelty.

## TD6.1 Exact equations
Unforced smooth incompressible Navier–Stokes on R³, sufficient decay/integrability for integrations by parts; also on T³ with normalized spatial average. Define S_ij=∫u_i u_j, D_ij=∫∇u_i·∇u_j, B_ij=∫p(∂_i u_j+∂_j u_i), U=tr S, G=tr D, A=dev S. Multiplying each component equation by the other component and adding, transport integrates to zero, pressure integrates by parts and diffusion gives -2νD. Thus S'=B−2νD, tr B=0, U'=−2νG, A'=B−2ν dev D. For U>0, normalized T=A/U:
T'=(B−2ν dev D+2νG T)/U.
For a²=||T||_F², (a²)'=2 A:(B−2νD)/U²+4νG||A||²/U³. No fixed sign. S,D positive semidefinite; 0≤a²≤2/3. Pressure redistributes component energies but has zero trace. Bound ||B||_F≤2||p||₂||sym∇u||₂=√(2G)||p||₂; Poisson and Plancherel also give ||p||₂≤||u||₄² with zero mean on T³. These are bounds, not decay rates. R³ units S,A,U=L⁵/t²; D,G=L³/t²; B=L⁵/t³; T dimensionless.
For Qρ(t)=∫₀ᵗ exp(−νρ²(t−s)) S(s)ds, exact dev Qρ'=A−νρ² dev Qρ and dev Qρ''+νρ² dev Qρ'=B−2ν dev D. Zero initial Qρ. This is a signed pressure/dissipation-driven memory law; it is not a closed scalar ODE.

## TD6.2 Exact nonmonotonicity counterexample (T³ only)
On [0,2π]³ with normalized integrals take u=(sin y,sin x,sin x+sin y+sin(x+y)). It is smooth, divergence free; pressure p=cos x cos y, since −Δp=div((u·∇)u)=2cos x cos y. Orthogonality gives
S=[[1/2,0,1/2],[0,1/2,1/2],[1/2,1/2,3/2]],
D=[[1/2,0,1/2],[0,1/2,1/2],[1/2,1/2,2]],
B=[[0,0,1/4],[0,0,1/4],[1/4,1/4,0]].
U=5/2, G=3, ||A||²=5/3, a²=4/15. Under u→−u, S,D unchanged, p unchanged, B→−B. The coefficient of ν in (a²)' cancels exactly, pressure contributes ±4/25. Thus no universal monotone relative anisotropy for periodic NS, at any positive ν. This example does not by itself establish the analogous R³ counterexample or contradict global regularity. Reproduction with fractions:
```python
from fractions import Fraction as F
S=[[F(1,2),0,F(1,2)],[0,F(1,2),F(1,2)],[F(1,2),F(1,2),F(3,2)]]
D=[r[:] for r in S]; D[2][2]=F(2)
B=[[0,0,F(1,4)],[0,0,F(1,4)],[F(1,4),F(1,4),0]]
U=sum(S[i][i] for i in range(3)); G=sum(D[i][i] for i in range(3))
A=[[S[i][j]-(U/3 if i==j else 0) for j in range(3)] for i in range(3)]
dot=lambda X,Y:sum(X[i][j]*Y[i][j] for i in range(3) for j in range(3))
assert dot(A,A)/U**2==F(4,15)
assert 2*dot(A,B)/U**2==F(4,25)
assert -4*dot(A,D)/U**2+4*G*dot(A,A)/U**3==0
```

## TD6.3 Certified signed reference transfer on R³
Let v be a smooth solenoidal reference and r=v_t+P(v·∇v)−νΔv its full-space residual in L². For e=u−v the error equation is e_t+P(u·∇e+e·∇v)−νΔe=−r. Energy integration gives D⁺||e||₂≤||sym∇v||_{L∞,op}||e||₂+||r||₂ (upper Dini derivative). Therefore a verified initial error, residual and strain majorant give ε(t)≥||e(t)||₂ by Gronwall on the common existence interval. This estimate alone does not ensure smooth continuation for arbitrary large data.
For any real vectors a,b, ||dev sym(a⊗b)||²=|a|²|b|²/2+(a·b)²/6≤(2/3)|a|²|b|². Since u⊗u−v⊗v=sym((u+v)⊗e), ||dev(S_u−S_v)||_F≤√(2/3)(||u||₂+||v||₂)ε. Combining with SIGNED05 sphere identity, Minkowski and Fourier phase modulus one gives, for every ρ>0, angular RMS of P_n Fourier[u⊗u−v⊗v](ρn)n ≤ √(2/15)(2π)^−3 (||u||₂+||v||₂) ε. Thus the nonlinear Duhamel contribution divided by ρ differs in angular RMS from the signed reference stress integral by at most √(2/15)(2π)^−3 ∫₀ᵗ e^(−νρ²(t−s))(√U(s)+||v(s)||₂)ε(s)ds. This is an all-frequency error transfer, no spatial moment or future isotropization assumption. Need validated signed reference integral and full-space ε; no such new numerical trajectory certified here. Existing EXIT certificates cannot be substituted without checking norm/normalization and adapter.

## TD6.4 Numerical operator checks (local, T³)
18 independent random projected real band-limited fields (|k|²≤9), each tested for ±u: grids N=16,24,32; seeds 1,2,3; ν=.002,.08. Period 2π, normalized averages, initial U=1. FFT evaluation of full advective term, Poisson pressure and diffusion, no time stepping. Product bandwidth ≤6, below N/2, and integrated tensor products have no zero-mode alias on these grids. Max tensor identity defect 5.051514762044462e−15; max energy identity defect 9.658940314238862e−15; max pressure trace 2.6107588313450947e−16; a' range [−.0445366127331238,.05112001596901244]; max ||B||/bound .07811061930180427. Different random fields across N, NOT convergence test; not DNS trajectories, no interval certification of floating point. Local script SHA256 94a2a0213c41fda90e7bc7a3f22b14eb0bf430e4bd8ff57e0f07d5de06385379, JSON 42de2fa5386a6499ffa4c8cdd0b867aa225344e0054e9803a1007a48ad5088f3.

## Source index / changelog
Read SIGNED-SHELL05, latest RESTART-GATE02; listed 25 open PRs including EXIT64–68, FIELD, PACKET. No modifications to parallel paths. New exact tensor equation, periodic falsification and conditional signed R³ reference error transfer. No new clock bound claimed; keep SIGNED05 previous result. No native Core, workflow dispatch, FT31-I/J or full archival audit in this turn. Selected trigonometric example and random seed/grid/ν panel independently. Universal global regularity OPEN.
