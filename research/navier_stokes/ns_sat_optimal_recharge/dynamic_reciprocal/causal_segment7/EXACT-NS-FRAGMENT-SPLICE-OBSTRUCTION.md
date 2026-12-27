# NEMESIS: exact true NS fragments with matched global accounts, impossible splice

25 December 2026. **Adversarial theorem about insufficiency of scalar checkpoint matching, not an NS singularity.** Fix any positive viscosity ν. Use the actual smooth finite-energy R³ nonlinearity. A sequence of genuine local NS evolutions can be scaled to match both E and Z at every transition, with finite cumulative energy loss and finite total time, and Z→∞. Nevertheless these particular fragments cannot form a single unforced trajectory; the mismatch is an explicit solenoidal Fourier packet. Thus it is not enough for every local segment separately to obey full NS and every scalar checkpoint to match. The complete velocity field and full temporal history must be consistent. No assertion that all hypothetical singular evolutions have a splice of this type.

## 1. Find an actual positive record segment with no net change of EZ

Let V be the previously rigorously constructed real divergence-free Schwartz packet seed on R³, P_V>0, from STRONG-TRIAD-CONTINUUM-STRESS.md, commit 76f507dcabdf92514bbe4823830ee21ab528e3b2. All six Fourier packets around ±a=(±1,0,0), ±b=(0,±2,0), ±c where c=(−1,−2,0), use the common sufficiently narrow smooth nonnegative bump and actual Leray projection. The central coefficients are e3,e1,i e3, conjugates at negatives. They have full 3D open support; P_V>0 by exact central signed sum 8 and continuity. Use E=||u||²/2, Z=||ω||², A=||Δu||², H=P−ν A=Z′/2.

Consider the family of true local NS solutions u_α(s) from α V, α>0, at the same fixed ν. For initial time,

E_α=α² E_V, Z_α=α² Z_V, H_α=α³P_V−ν α² A_V.
(EZ)′=2E[ H−νZ²/(2E)].

Define α*=ν(A_V+Z_V²/(2E_V))/P_V>0. At α* the square bracket vanishes but H=ν α*² Z_V²/(2E_V)>0. Choose α_-<α*<α_+ in a sufficiently narrow positive compact interval, so initial H is uniformly strictly positive throughout. The bracket is strictly negative at α_- and strictly positive at α_+. By local smooth existence, continuous dependence and time-continuity uniformly for this compact set of initial conditions, choose a fixed sufficiently short s_*=δ>0 so H_α(s)>0 on [0,δ] for every α in the interval, and (EZ)′ retains the strict signs at the two amplitude endpoints. For fixed δ, the function α ↦ E_α(δ)Z_α(δ)−E_α(0)Z_α(0) is continuous and has negative/positive values at the endpoints. Hence some α0 strictly inside realizes exact equality.

Write u_* for that one genuine NS solution on [0,δ], e0=E_*(0), z0=Z_*(0), e1=E_*(δ), z1=Z_*(δ). Then
e1 z1=e0 z0,   q=z1/z0=e0/e1>1,
since H>0 and E′=−νZ<0. We can make q arbitrarily close to one by taking δ sufficiently small, uniformly over the compact amplitude interval. No numerical root, no assumed monotone continuation after δ: this is an existence argument for an actual short segment. All local terms, pressure, deformation, vortex stretching, generated modes, and dissipative gradients remain in the full NS solution.

## 2. Exact matched scalar accounts, geometrically shrinking durations

The exact NS invariance at fixed ν is u_λ(s,x)=λ u_*(λ²s,λx), p_λ=λ² p_*(λ²s,λx). E_λ=λ⁻¹ E_*, Z_λ=λ Z_*, H_λ=λ³ H_*.

Take λ_n=q^n, n≥0, and let S_n=∑_{j=0}^{n−1} δ/q^{2j}. On the n-th time interval [S_n,S_{n+1}) consider the genuine full NS fragment

u_n(t,x)=q^n u_*(q^{2n}(t−S_n),q^n x).

Each fragment has strictly positive H all along and satisfies the local unforced equations and physical material energy account on its own interval. The scalar end of one equals scalar start of successor exactly:
E_n(end)=q^(-n)e1=q^(-(n+1))e0=E_{n+1}(start),
Z_n(end)=q^n z1=q^(n+1)z0=Z_{n+1}(start).

On the putative concatenation the scalar E is C¹ (since Z continuous, E′=−νZ) and Z is continuous and differentiable on the open fragments, with its exact enstrophy equation a.e. Total budget ∑ c_n = ∑(q^(-n)e0−q^(-(n+1))e0)=e0, and total time S_∞=δ/(1−q^(-2))<∞. Z(S_n)=q^n z0→∞. The record J_r on each fragment is q^n J_base, J_base>0. Thus the cumulative action is geometric, not squared logarithmic. This demonstrates rigorously that even genuine full-equation **fragments** with matching energy/enstrophy and a finite time budget do not give an upper record-action bound if arbitrary state resets between fragments are allowed.

## 3. Exact nonzero state mismatch: full NS forbids the splice

Let q0=a−b=(1,−2,0), using packet-center vectors a,b above (different from scalar q). Choose a fixed small Fourier ball B around q0 separated by positive distance from the six original packet supports, and from their sufficiently small dilations q K. In the initial nonlinear output near q0 the only contributing ordered pairs are (a,−b) and (−b,a); at their centers the two advection coefficients without common i are 0 and e3. Projection onto q0⊥ leaves e3 unchanged. By continuity and the convolution of the positive bump, the solenoidal nonlinear term has strictly positive L² norm restricted to B. The initial V and ΔV vanish there. Therefore, writing Π_B for the orthogonal spectral projection to B,

Π_B ∂_s u_α(0)=−α² Π_B Leray(V·∇V) ≠0,

with norm uniformly bounded below for α∈[α_-,α_+]. In sufficiently high Sobolev regularity, the true local solution has a uniform time Taylor expansion in L², ensuring Π_B u_α(δ)=−δ α²Π_B Leray(V·∇V)+o(δ) uniformly over the compact amplitude interval. As δ is chosen small, its norm is strictly positive even for the implicit matching amplitude α0 found in section 1. But Π_B[q u_*(0,q·)]=0: scaled original packet supports are disjoint from B because q→1 uniformly as δ→0. Hence

**u_*(δ,·) ≠ q u_*(0,q·)**

in L². The same strict mismatch survives every subsequent exact scaling. Joining the fragments would cause a jump of the actual solenoidal velocity field at each S_{n+1}. The distributional time derivative would then contain Dirac time impulses with nonzero solenoidal coefficient, not canceled by smooth bounded local-in-time nonlinear/viscous terms or by pressure gradients. Equivalently a classical NS solution is continuous in the relevant Sobolev norm and cannot have such a jump. No unforced solution realizes this constructed history.

This is an exact rejection under the full dynamics of a whole family of scalar-matched geometric recharge chains, stronger than the artificial fixed-profile test which did not solve NS even within one interval. It does NOT show that a genuinely smooth trajectory, with continuously evolving full mode support and no resets, cannot have unbounded enstrophy. The remaining universal cumulative bound for such a single trajectory is unresolved. The correct research target is the cost of achieving the next favorable state **from the actual previous state**, without an unphysical reset. Neither a favorable instantaneous field nor a collection of distinct local solutions is a singularity counterexample.
