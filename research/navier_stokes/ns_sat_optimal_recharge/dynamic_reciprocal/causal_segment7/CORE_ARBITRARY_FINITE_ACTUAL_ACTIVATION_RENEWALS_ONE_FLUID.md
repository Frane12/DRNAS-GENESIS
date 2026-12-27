# CORE: arbitrary many finite physical activation renewals of shifted Splus, one actual fluid per N

**DOKAZANO, separate activation-renewal sector:** for every prescribed finite integer N, one can exhibit a single genuine smooth finite-energy unforced ℝ³ NS history at fixed positive viscosity, with at least N successive strict rises of the shifted augmented storage Splus=ξF from exact zero at preceding inactive times, and falls to zero between them. The data depend on N, no reset or independent trajectory concatenation. After exact NS transformations (with covariantly scaled fixed diagnostic ε) the initial kinetic energy, viscosity, and upper time horizon may all be fixed while positive variation is ≥N. **These renewals involve actual activation off/on and negative matched pressure. They do NOT establish N continuously active positive-pressure renewals, or pressure-only storage refill.** The previous one-cycle continuously active positive-pressure example 3ed6df1d... remains separate. No contradiction to a data-dependent cumulative bound or proof of infinite repeated renewals for one fixed datum. No new J_E/A, ¾D3.

Use exact definitions of original threshold 1, ξ=(1−1/χ)_+ on χ>0 else 0, χ=UY/(νZ²), K=C_p+ν(mB+D_b+I/2), X=K/(νcB), z=Π_b/(2ν²c²B), κ=1/5,
```
Splus=ξ[κ/2 (X+1/κ)^2+κ z_+].
```
All terms actual fluid. Deactivations refer to this actual selector, never reset of field or history.

## 1. One genuine periodic Euler trajectory with N alternating stretching episodes

Take steady horizontal 2D Euler v=(-4 sin y,sin x), streamfunction ψ=cos x+4 cos y, Δψ=−ψ, pressure p=−4 cos x cos y. Embedded 2D3C full Euler u=(v,w), vertical w solves actual passive material advection ∂t w+v·∇w=0. This is exact full unforced Euler, not external pump; horizontal v is an exact steady solution and vertical component has no horizontal feedback in this special geometry. All smooth for all finite times.

At elliptic critical origin, horizontal gradient A_e=[[0,-4],[1,0]]. Covector transported by exact linearized flow obeys g_t=−A_eᵀg. For g0=e1,
```
g_lin(t)=(cos(2t),2 sin(2t)),
P_lin(t)=3 g_x g_y=3 sin(4t).
```
The P formula follows from vertical gradient energy derivative: P=−∫ ∇w·(∇v)ᵀ ∇w, and horizontal-only enstrophy stretching vanishes. Choose a finite time T_N containing N positive sin4t maxima, each preceded and followed (except optional last endpoint) by a negative minimum. For example start first negative at 3π/8, first positive at 5π/8, next negative at 7π/8, etc. T_N is finite for each chosen N.

Choose smooth φ∈C_c∞ small unit disk nonzero. Initial w_{r,n}(x,y)=a_n φ((x,y)/r) sin(n x/r) supported near origin, extended smoothly periodically; subtract global x,y mean if necessary (constant vertical velocity has no derivative or effect on horizontal dynamics, but to maintain mean-zero inverse curl one subtracts mean; its energy O(r^4) and does not change all derivative diagnostics). Let n be a sufficiently large fixed integer such that, after choosing a_n>0 to fix initial gradient mass M=∫|∇w|²>0 (normalized periodic measure), its integrated gradient covariance is as close to M e1 e1ᵀ as desired. This follows by explicit leading n²φ²cos² gradient and O(n) cross, with ∫φ² cos²→(1/2)∫φ² by Riemann-Lebesgue. In two dimensions gradient integration scales exactly r^0, so a_n independent of r. Then r>0 sufficiently small. Throughout arbitrary fixed [0,T_N], horizontal trajectories from support stay within distance C_{T_N}r of origin by Lipschitz flow, and true derivative DΦ_t converges uniformly on shrinking support to e^{A_e t} by continuous ODE dependence. Thus actual passive gradient g(t,Φ_t(x))=DΦ_t(x)^−T g(0,x), incompressible volume preserved. With n first large and r then small, normalized true stretching P(t) uniformly approximates 3M sin4t, including actual Euler trajectory, not a local linear flow substituted as whole dynamics. Strict alternating signs at finite samples survive. Actual vertical gradient masses M_t bounded above/below by positive finite constants (for each N); horizontal enstrophy Z_h=17/2 strictly positive and constant, total Z=Z_h+M_t.

## 2. Positive centered covariance at active samples, actual pressure retained

Fix periodic diagnostic ε=1/16. On packet support true gradients are O(1/r), support area O(r²) uniformly finite T_N; outside it only horizontal vorticity remains (vertical mean correction no gradients). Actual cubic stretching density j=ω·q/Z vanishes outside packet and |j|≤C |∇w|²/Z. Set L_r=2log(1/r). Then uniformly on this finite interval,
```
B=∫ρ log(1+ρ/ε) = (M_t/Z)L_r+O(1),
∫b j=(P/Z)L_r+O(1)
C_p=∫b j−(P/Z)B=(P/Z)(1−M_t/Z)L_r+O(1).
```
For first line split packet/outside: outside b and ρ bounded, inside b−L_r=log(r²+r²ρ/ε), with r²ρ bounded and support area O(r²); function x|log(r²+x/ε)| uniformly bounded for bounded x≥0 (including x near zero), hence remainder ∫ρ|b−L_r|=O(1). The small horizontal ω_z mass on support contributes O(r² L_r). Second line follows same bound with |j|≤Cρ, ∫j=P/Z. All density normalization and centered mean actual. On positive stretching sample P≥cM and 1−M_t/Z=Z_h/Z>0, so for r sufficiently small C_p strictly positive at every chosen positive sample. One fixed r now selected for all N episodes.

Pressure is true horizontal p=−4cos x cos y, Hessian positive definite on sufficiently small neighborhood of elliptic origin, zero z-column/row. Since support of horizontal ω_h=(w_y,−w_x) remains there for all selected T_N if r small, actual Π_b=−∫b ω·Hess p ω/Z strictly negative throughout (gradient packet nonzero). This is an adverse/negative pressure geometry, not falsely calling it positive matched pressure feeding. No prescribed pressure or artificial stress.

## 3. Long finite-time genuine ℝ³ NS transfer without assuming large-support lifespan

We need actual full-space history through potentially long finite T_N, not merely tiny local existence from high norm O(volume). Use slowly modulated exact local Euler scalings, which also give a useful general finite-time transfer lemma.

Let u_per(t) be the actual smooth periodic Euler above, mean zero by vertical mean subtraction, with periodic vector potential a_per(t). Pressure p_per(t) smooth. Fix T=T_N. For finite L take smooth c_L∈[0,1] equal1 on cube Q_L side L, zero outside expanded cube with transition width sqrt(L), derivatives order j O(L^-j/2). Define divergence-free approximate field and comparison pressure
```
ū_L(x,t)=curl_x[c_L(x) a_per(x,c_L(x)t)],
p̃_L(x,t)=c_L(x)^2 p_per(x,c_L(x)t).
```
Frozen c value gives exact Euler scaling c u_per(x,c t), pressure c² p_per(x,c t), since Euler amplitude/time scaling. The full curl includes only additional terms with derivatives of c_L, so difference from frozen-field formula is O(L^-1/2) in any fixed C^{m,α} norm on finite time. This follows direct product/chain rules with periodic smooth derivatives and bounded t≤T. Hence physical residual for NS with any small ν>0,
```
R_L=ū_t+(ū·∇)ū+∇p̃−νΔū,
||R_L||C^{m,α}≤C_T(L^-1/2+ν),
||R_L||₂≤C_T(L^-1/2+ν) V_L^1/2,  V_L=L³.
```
In plateau Euler terms cancel exactly, ν term remains; transition Euler errors small, not order-one cutoff mismatch. Outside all fields zero. Approximate field itself uniformly smooth bounded in C^{m',α} over finite T, H^{m'}=O(V_L^1/2) for every fixed m'. Constants depend on selected periodic data and T, not L,ν.

To control Leray projection of residual in whole-space Hölder (avoid false L∞ Leray boundedness), high Fourier dyadic blocks bounded by order-zero symbol in noninteger C^{m,α}. For low homogeneous blocks j≤0,
```
||Δ_j P R_L||∞≤C min(||R_L||∞,2^{3j/2}||R_L||₂).
```
Summing split at ratio gives ≤C a[1+log L] when both ||R_L||∞≤C a and ||R_L||₂≤C a V^1/2 with a=L^-1/2+ν (if actual norm smaller use the displayed common upper a, not divide by zero). Low-block derivatives/Hölder weights no worse. Thus
```
||P R_L||C^{m,α}≤C_T(L^-1/2+ν)(1+log L).
```
This tends to zero choosing L large and positive ν sufficiently small (e.g. ν≤L^-1/2; can further reduce to meet activation). Use no positive minimum frequency on ℝ³.

Let actual smooth local NS issue from u_L(0)=ū_L(0), compact solenoidal. Difference e=u_L−ū_L solves exact transport-diffusion
```
e_t+u_L·∇e+e·∇ū_L−νΔe+∇(p[u_L]−p[ū_L])=−P R_L,
e(0)=0.
```
Here p[ū_L] is **canonical** Poisson pressure of divergence-free approximate velocity, not comparison p̃. Applying Leray to approximate residual gives exactly this equation. Pressure gradient difference satisfies Lipschitz bound in C^{m,α} on bounded smooth balls, independently of support, by low blocks order-one ∇(-Δ)^−1 ∂i∂j(u_i u_j) and high blocks order-minus-one from tr((∇u)^2) gain derivative; same direct estimate as in 3ed6df1d... . Differentiate transport-diffusion up to m and use scalar Hölder estimate with Lipschitz transport, uniform in ν (maximum principle or common-noise characteristics). Since approximate field has bounded C^{m+1,α}, on bootstrap ||e||C^{m,α}≤1 obtain difference Gronwall with coefficient bounded by C_T and forcing ||P R_L||C^{m,α}. Thus sup_{[0,T]}||e||C^{m,α}→0 as L→∞, ν sufficiently small. Initially local H^m smooth existence, and bootstrap plus H^m energy bound (controlled ∇u∞) extend actual solution through T for each finite L chosen; no assumption of global regularity, no lifespan tied to increasing support. This perturbative argument works on arbitrary chosen finite smooth periodic Euler reference interval, not indefinitely in unbounded time with fixed data.

L² difference energy similarly gives sup||e||₂≤C_T sup||R_L||₂=o(V^1/2). Actual H^{m'}≤C_T√V via bounded Lipschitz velocity and energy estimate (choose high m in previous bootstrap); interpolate to get e H^k=o(√V) as needed. Actual Poisson source difference with p̃ consists of tr gradients difference O(||∇e||₂), and frozen-profile/cutoff defects in transition O(√(transition volume)); even crude bounded transition defect normalized o(√V). Hence actual pressure Hess L² difference with p̃=o(√V), by L² Hessian inverse-Laplacian contraction. This controls actual pressure, not projected approximate alone.

Choose ε_L=(1/16)/V_L fixed on each selected actual history. Plateau approximates periodic reference, transition volume o(V); normalized U_L/V,Z_L/V,A_L/V,P_L/V, B_L,C_p,L and Π_b,L converge uniformly to actual periodic Euler values in joint choice L large and small ν. Same product estimates, scaled positive density denominator and pressure L² as in 3ed6... . Tails outside support controlled by actual e L²/H^k, not discarded. For each fixed N all finite-sample strict signs of actual stretching, covariance, and negative pressure persist. One finite L and one fixed positive ν now selected; no reset at each sample. Can choose small ν such that actual Y=P−νA positive at every positive P sample, negative at negative samples, χ>1 at positives, and positive actual K≥C_p implies X sufficiently large at positives that Splus≥1. This follows since P,C_p strict positive and A,c,B bounded on this selected compact interval with normalized moments, and ν may be reduced with L sufficiently large. At negative times actual χ<0, ξ=0 exactly, hence Splus=0. Actual matched z remains negative on this geometry. The true field evolves across all intermediate inactive and active intervals; no storage or velocity reset.

## 4. Multiple actual renewals and precise uniform-budget scope

For selected N-positive sample times, each preceded by a negative/inactive sample and with intervening negative samples, continuity and local AC of ξF imply positive variation ≥N (sum of N disjoint zero-to-positive increments, each ≥1). There are physical declines between them (positive-to-zero), and actual repeated renewals of thresholded shifted storage, without needing any universal order of pressure reversal. No claim continuous χ>1 across these cycles. Positive pressure store ξz_+ itself is identically zero here, so this is not a substitute for continuously active positive-pressure mechanism.

If desired fix common initial kinetic energy U*, common viscosity ν*>0 across the N-dependent fields using exact transformations \u_tilde(x,t)=a u(x,at),ν_tilde=a ν with a=ν*/ν, then \u_hat(x,t)=λ u_tilde(λx,λ²t),λ=U_tilde(0)/U*. Covariantly scale fixed diagnostic ε_hat=λ³ ε_L. Then χ,ξ,X,z,F,Splus and energy clock s=log(U0/U) invariant; U_hat(0)=U*, ν_hat=ν*. Physical horizon T_hat=T/(a λ²) can be bounded by e.g.1 by choosing initial ν sufficiently small before scaling. Thus original kinetic energy bound and integrated dissipation ∫Z≤U*/(2ν*) uniform over this family, while positive variation of actual Splus can exceed any fixed N. Higher initial norms and diagnostic ε across family are not uniform. This refutes an energy-only bound on **positive variation** of shifted thresholded storage (with invariant diagnostic convention), not an energy-only bound on total signed source from this evidence alone, and not a bound C(u0,ν,T) permitted to depend on each selected datum.

## 5. Genuine unresolved complement

One continuously active positive-pressure decline/refill is proven in 3ed6..., including its signed internal exchange in 9e381... . Extending that deeper mechanism to arbitrary N continuously active positive-pressure renewals remains open. Simple independently combined linear-cell packets face a restricted geometric obstruction: on elliptic A=[[0,-a],[b,0]], a>b>0, maximum negative P' per gradient mass is b(a−b)<ab (=local positive pressure-Hessian magnitude); hyperbolic growing eigenvector with rate λ has P'_h per gradient mass 2λ² and pressure-Hessian negative magnitude λ². Consequently forcing a positive *unweighted* pressure balance by such hyperbolic packet cannot simultaneously guarantee oscillatory P' reversals just from these independent linear contributions. This is not a universal obstruction to full coupled normalized pressure/covariance dynamics, and does not cover log weights or nonlocal interactions.

The full signed net across N off/on episodes can cancel via actual negative input, activation endpoints and other fields. All ξ_s terms retained by exact law; no extra positive variation attributed to new physical dissipation. Cannot identify these N-dependent data as one fixed-data infinite path or deduce arbitrary self-renewal singularity. Required final bound remains uniform **signed** cumulative net for one fixed fluid, including deep active and deactivation cycles. GLOBAL REGULARITY — OPEN.
