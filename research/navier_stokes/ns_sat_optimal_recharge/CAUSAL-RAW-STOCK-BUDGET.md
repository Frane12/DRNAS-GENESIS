# Signed raw geometric-pressure stock: whole record block bound and pressure transport
24 Dec 2026. **Exact continuum partial result** on each smooth rapidly decaying unforced R³ prefix, ν>0. All historical 276 algebraic checks, partitioned sectors and reserve allocations are retained. The generic active HF record action remains open. This is not a regularity proof.

## Definitions and no normalizer interpretation

Use Z=||ω||₂², E=||u||₂²/2, H=P−D=Z′/2, E′=−νZ. M=max_{s≤t} Z(s), Z₀>0, L=log(M/Z₀). Let g=|ω|², ξ=ω/|ω| on g>ε, S=sym∇u, α=ξ·Sξ, s=(I−ξξᵀ)Sξ, K=∇²p, K⁰=K−tr(K)I/3. Fix ε,δ>0 and smooth 0≤χ≤1 with χ(g)=0 for g≤ε. The nonnegative physical-space stock is the previous exact geometric-pressure stock
```
rδ = α²/2 + 5|s|²/12 + g/12
        + (5/12)(ξ·K⁰ξ + sqrt(|K⁰|²+δ²)),
S_raw = ∫χ(g)rδ dx.
```
Use its original full signed material evolution, including χ′g′, material pressure, plane strain, axial terms, orientation and mixed viscosity. No term is assumed nonpositive. Raw S′ is not the derivative of S/Z²; in particular a falling normalized stock is not a physical discharge.

## 1. Uniform endpoint size from the existing causal Fourier tail

Reuse ULTRA-HIGH-RECORD-CLOSURE.md without spending a second energy/displacement reserve: the forward full NS mild identity proved Z_tail(r,t)≤C_n M(t)(B(t)/r)^n, B=B₀+ν⁻²M, n fixed, together with Z_tail≤M. Layer cake with n>2 gives
```
||∇²u||₂² = 2∫₀∞ r Z_tail(r,t) dr
          ≤ M B² (1+2 C_n/(n−2)).
```
For A=∇u and q=tr(A²), ||q||₁≤Z≤M, and Sobolev interpolation yields
```
||q||₂² ≤ ||A||₄⁴ ≤ C ||A||₂ ||∇A||₂³ ≤ C M² B³.
```
Pressure Poisson: −Δp=q, K⁰=Tq with T=(∇²−IΔ/3)(−Δ)⁻¹. By the classical weak (1,1) Calderón–Zygmund bound for the traceless second Riesz transforms, and Plancherel, |{|K⁰|>a}|≤C M/a and ||K⁰||₂²≤C M² B³. Here T is the exact full-pressure map, not an independently specified tensor. Restrict to Aε={g>ε}, |Aε|≤M/ε. Layer cake of the distribution bound
```
|Aε ∩ {|K⁰|>a}| ≤ min(M/ε, C M/a, C M² B³/a²)
```
split at ε and b=max(ε,M B³) (constants absorb fixed unit scales), giving
```
∫_{Aε} |K⁰| ≤ C M [1+log(b/ε)] ≤ C_{u₀,ν,ε} M(1+L).
```
Indeed B≤(B₀+ν⁻²Z₀)e^L, so log(b/ε) ≤ C +4L. The strain/vorticity terms cost at most C Z (||S||₂²=Z/2), and the smoothing δ contributes ≤δM/ε. Therefore
```
0 ≤ S_raw(t) ≤ C(u₀,ν,ε,δ) M(t)(1+L(t)).
```
All constants are fixed by initial data, viscosity and fixed stock regularization, no dependence on future record count or resolution. No uniform ε→0 or δ→0 conclusion is asserted.

## 2. Whole signed raw-storage action, even over infinitely many record blocks

On every smooth prefix M,L are locally absolutely continuous. Exact integration by parts on the ENTIRE time interval [a,b] gives
```
∫_a^b S_raw′/M² dt = [S_raw/M²]_a^b + 2∫_a^b S_raw/M² dL.
```
On each complete record block I_n=[t_n,t_(n+1)] where t_n first M=2^n Z₀ (allow last truncated interval), M may remain flat during dips/recharges. With the endpoint bound above, the absolute value of this *signed total* obeys
```
|∫_{I_n} S_raw′/M² dt| ≤ C/Z₀ (n+1)2^(-n).
```
Sum over all such blocks; the geometric series converges. Includes every reactivation/dip within each complete block, not just H>0. This is not a bound for ∫|S′|, ∫(S′)₊, or deletion of intermediate negative subintervals.

The already proven causal record kernel w_t(s)=(M(s)^(-2)−M(t)^(-2))/4 has dw_t=−dμ, dμ=dL/(2M²). The exact one-budget identity
```
∫₀ᵗ w_t S_raw′ ds = −w_t(0)S_raw(0)+∫₀ᵗ S_raw dμ
```
has uniform absolute bound because ∫ S_raw dμ ≤ C/(2Z₀)∫₀∞(1+ℓ)e^(−ℓ)dℓ=C/Z₀. Absolute signed totals over disjoint whole dyadic blocks are likewise summable, since w_t S_raw at each endpoint is O((n+1)2^(-n)). The full raw material derivative (all signed tensor channels and cutoff) thus has a **closed** global record-block ledger, not merely an unproved sign hypothesis. This is a separate exact storage accounting identity, not a second payment for already allocated viscosity. It cannot alone control generic P′ or H₊²/Z³; the missing identification of the generic source with a signed, controlled channel remains open.

## 3. Exact pressure-transport cancellation in the unweighted L² channel

In Fourier space the symbol of T is −kkᵀ/|k|²+I/3, whose Frobenius norm squared is 2/3. Thus T*T=(2/3)I, also for ∇q, and for divergence-free u
```
⟨K⁰, [u·∇,T]q⟩ =
  ∫ u·∇(|K⁰|²/2) − (2/3)∫ q u·∇q = 0.
```
Material q equation from D_t A=−A²−K+νΔA:
```
D_t q=−2tr(A³)−2S:K+νΔq−2νΣ_i tr[(∂_i A)²].
```
Pairing the true material-pressure equation with K⁰ gives
```
(1/2)(||K⁰||₂²)′ + ν||∇K⁰||₂²
 = −(4/3)∫ q [tr(A³)+S:K+νΣ_i tr((∂_i A)²)] dx.
```
The three signed right-hand sources are not inherently negative. The transport commutator cancellation cannot be transferred to χξξ, χK⁰/sqrt(|K⁰|²+δ²) or other moving weights; their commutators/boundaries must remain. This is a structural signed identity, not extra spendable physical dissipation.

## 4. Continuum scaling check against an overstrong energy-only closure

The chosen normalized S_raw/Z² cannot universally pay J_r through (S_raw/Z²)′+J_r′≤C(E₀,ν)Z, even signed cumulatively. A smooth compact solenoidal v with P>0 is obtained by localizing the periodic field U=(sin y,0,cos x−cos(x+y)), whose mean production equals +1/4: ω₁=∂yU₃, ω₂=−∂xU₃, ω₃=−cos y and ω·Sω=−cos y ∂yU₃ ∂xU₃. Write U=curl A_per with bounded periodic vector potential. v_R=curl(χ_R A_per)=χ_RU+O(R⁻¹) has P(v_R)=R³(∫χ³)/4+O(R²)>0 by periodic averaging, normalize to given E₀. Choose χ_R smooth compact, nonnegative, χ_R=χ(x/R).
On short fixed Euler turnover interval [0,τ], positive production persists, and common local smooth existence/inviscid convergence supplies H_{νλ^-1/2}>c>0 for λ≫1. Actual NS scale family at fixed ν and E₀:
```
u_λ(x,t)=λ^(3/2) v^{νλ^(-1/2)}(λx,λ^(5/2)t).
```
Zλ=λ²Zv, Hλ=λ^(9/2)Hv, J_r(τλ^(-5/2))≥cλ^(1/2); L bounded, ∫Zλ dt=O(λ^(-1/2)). Initial raw stock is O(λ²) because each local factor is O(λ⁵) on compact vorticity support of volume O(λ⁻³), with δ fixed; normalized stock at zero O(λ⁻²), final nonnegative. Integration contradicts the energy-only uniform candidate. This is a genuine R³ smooth positive-ν short-interval counterexample family, not a finite-time singularity and not a refutation of C(u₀,ν) or of global regularity. It is the same concentration obstruction underlying earlier energy-only failures, now tested against this explicit new raw stock.

Independent algebraic and analytic audits rederived the identities and layer-cake bounds. No new assumption of eventual discharge, monotonicity, unidirectional cascade or instantaneous compensation is used. **Status:** exact full signed stock block budget closed; generic active HF action not closed.
