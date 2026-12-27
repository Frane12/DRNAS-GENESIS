# Universal joint-gradient cost of growing pressure–strain storage (R³)
24 Dec 2026. **Closed continuum inequality**, not a conjectured sign of the nonlinear source. Smooth decaying incompressible R³ prefixes, ν>0, no fixed spectral cut, arbitrary number of record blocks. Uses the exact B⁰ of the preceding full pressure-production square.

B⁰=K⁰+(S²)⁰, K⁰=ℒ q, q=tr(∇u)², F₀=||B⁰||₂²/2, G_B=||∇B⁰||₂², Z=||ω||₂². Because |q|≤|∇u|², ||q||₁≤Z. The classical homogeneous second Riesz transform ℒ=(∇²−IΔ/3)(−Δ)⁻¹ is weak-(1,1) componentwise, and (S²)⁰ has L¹ norm ≤C Z. Therefore
```
||B⁰||_{L^{1,∞}(R³)} ≤ C Z           (matrix norm, universal C).
```
No assumption K⁰ is strongly L¹: pressure is nonlocal, and weak L¹ is essential.

For any smooth tensor B with weak L¹ coefficient a=sup_{λ>0} λ |{|B|>λ}| and b=||B||₆, layer cake:
```
||B||₂² = 2∫₀∞ λ |{|B|>λ}| dλ
 ≤ 2 a λ₀ + b⁶/(2 λ₀⁴),      λ₀=(b⁶/a)^(1/5).
```
(The zero cases follow by continuity or B=0.) Thus ||B||₂² ≤ C a^(4/5)b^(6/5). Homogeneous Sobolev R³ bounds b≤C ||∇B||₂. Apply to actual B⁰ and rearrange:
```
F₀ ≤ C Z^(4/5) G_B^(3/5),
G_B ≥ c F₀^(5/3)/Z^(4/3),
ν G_B ≥ c ν F₀^(5/3)/Z^(4/3).
```
This is a universal instantaneous **lower cost** of the true joint spatial gradient at fixed enstrophy: growth of the pressure–strain square cannot be gradient-free. It uses no numerical fit or assumed sign of pressure, rotation or forcing. It is not a claim that G_B′≥0, F₀′≤0, or that the nonlinear source is dominated. On the periodic torus a homogeneous bound requires subtraction of the mean of B⁰ (or a corresponding lower-order term); do not apply the R³ inequality to the raw periodic zero mode.

## Exact coupling to the finite energy clock across arbitrary intervals
On any interval I of the actual smooth trajectory, define c_I=ν∫_I Z, physical kinetic energy loss (no forcing), and any measurable nonnegative time weight θ, retained unchanged. Hölder applied to the pointwise estimate gives
```
∫_I θ^(3/7) F₀^(5/7) dt
 ≤ C (∫_I Z dt)^(4/7) (∫_I θ G_B dt)^(3/7).
```
In particular
```
ν∫_I θ G_B dt ≥ c ν^(7/3) (∫_I θ^(3/7)F₀^(5/7)dt)^(7/3) / c_I^(4/3).
```
If c_I=0 on an interval, the smooth finite-energy flow is trivial there and F₀=0; use the trivial zero-cost inequality. This is a genuine cumulative nonlinear lower cost for exposure of the new physical storage, using the existing **one** energy clock. Not a new *upper* dissipation budget.

Take θ=W_t where W_t is the actual primitive of the signed record kernel in JOINT-PRESSURE-STRAIN-HEAT-LEDGER.md. For disjoint whole record blocks I_n put A_n=∫_{I_n} W_t^(3/7)F₀^(5/7)dt, c_n=ν∫_{I_n}Z. Use each actual c_n once; ∑ c_n≤E₀. Then the already-existing ONE heat debit in the exact causal record ledger obeys
```
4ν∫ W_t G_B ≥ c ν^(7/3)∑_n A_n^(7/3)/c_n^(4/3)
             ≥ c ν^(7/3)(∑_n A_n)^(7/3)/E₀^(4/3).
```
The second inequality is Hölder, with endpoints/terminal truncated block optionally included, and does not reset or charge overlapping windows separately. Insert this lower bound into the LEFT side of the **same** causal ledger (weaken its already-retained heat debit, not add another debit). This gives a precise finite-energy vs joint-gradient coercive relation for arbitrarily many complete reactivations. Compare with the already-proved c_n ΔJ_r,n≥ν(log2)²/4, using the SAME actual c_n.

What remains unproved: a quantitative lower bound for A_n in terms of the actual record action, and/or an upper estimate of the signed N_B+M_B term relative to the existing debit. The exponent in this new estimate controls the W_t-weighted concave F₀ exposure, not the linear ∫w_t F₀ itself. No missing estimate is declared closed, no extra dissipation reserve created. Hence the O(1+L²) upper bound and global regularity still remain open. The closed result is the actual compulsory gradient cost, derived independently of numerical observations.

## Independently audited *linear* causal pressure-storage action and actual record cost
There is a stronger link to the original linear pressure-storage action. Let X_n=∫_{I_n} w_t F₀ and
```
B_n=∫_{I_n} (w_t^(5/2)/W_t^(3/2)) Z²,
```
with zero ratio where both weights vanish. Weighted Hölder (5/3,5/2) applied to the pointwise coercivity gives
```
X_n ≤ C (∫_{I_n}W_t G_B)^(3/5) B_n^(2/5),
ν∫_{I_n}W_t G_B ≥ cν X_n^(5/3)/B_n^(2/3).
```
This controls the **linear** exposure X_n (and ∫w_t(P′_p)_+≤4X_n), rather than only the earlier concave exposure. Estimate B_n from the actual record weights, not a prescribed lag or exposure assumption.

The elementary enstrophy inequality H≤Cν^(−3)Z³ (Hölder+Gagliardo–Nirenberg and Young with physical ν||∇ω||²) implies 0≤−w_t′=M′/(2M³)≤A=Cν^(−3) on all smooth records/dips; here this standard estimate is only used to bound the actual weight derivative, not to spend the earlier dissipative allocation a second time. Since w_t(t)=0, its Lipschitz bound gives W_t(s)≥w_t(s)²/(2A) by integrating positive triangular lower bound [w_t(s)−A(r−s)]₊. Where W>0,
```
(w^(3/2)/√W)′=(3/2) w^(1/2) w′/√W +(1/2) w^(5/2) W^(−3/2).
```
Integrate on any block starting a_n. Using W≥w²/(2A),
```
∫_{I_n} w^(5/2)W^(−3/2) ds ≤ 6√(2A w(a_n)).
```
The endpoint at w=0 causes no singular boundary because w^(3/2)/√W≤√(2A w)→0. On block M_n≤M≤2M_n and Z≤2M_n, w(a_n)≤1/(4M_n²). Thus B_n≤Cν^(−3/2)M_n, and the actual existing heat debit has lower cost
```
ν∫_{I_n} W_t G_B ≥ cν² X_n^(5/3)/M_n^(2/3).
```
Furthermore on nonterminal blocks with observation M(t)≥4M_n, w≥c/M_n², so w^(5/2)/W^(3/2)≤(2A)^(3/2)/√w≤Cν^(−9/2)M_n. With actual c_n=ν∫_{I_n}Z, use Z²≤2M_n Z to obtain B_n≤Cν^(−11/2)M_n² c_n and the second lower cost
```
ν∫_{I_n} W_t G_B ≥ cν^(14/3) X_n^(5/3)/(M_n^(4/3)c_n^(2/3)).
```
These are two bounds on the **same** debit. Take their maximum per block (and the earlier concave-exposure bound if stronger), NEVER sum as distinct reserves. Summing over disjoint complete blocks includes arbitrary reactivation overlap within each and does not reset W. Independent derivation checked the weak-L1 hypotheses, exponents, periodic mean caveat and all weight estimates.

The positive record-factor losses M_n in these proven bounds are still exponential in n. They cannot by themselves give O(1+L²) for J_r. The generic signed nonlinear-source upper control is unchanged; in particular X_n is not all of J_r. This is a genuine new precise causal linear exposure cost, not a proof of universal self-braking.
