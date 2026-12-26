# Complete physical regularity loop: source ownership, exact internal jumps, and continuation
26 December 2026. Unforced 3D incompressible NS on R³, ν>0, smooth H^s (s≥3, or smooth rapidly decaying) solenoidal datum. All identities on a pre-singular smooth prefix [0,t], t<T*. No assumption of existence at T*, no mandatory reversal, no use of eventual decay. Fix u0 and finite T*. The 3/4 D3 reserve is untouched. This audit is not a solution of global regularity.

## 1. DOKAZANO: one physical energy and one weighted record clock
Use the convention E=||u||₂²/2, Z=||∇u||₂²=||ω||₂², A=||Δu||₂², M(t)=max_{s≤t} Z(s), Z0>0 (zero flow trivial). The full pressure solves −Δp=tr((∇u)²); projection is the full Leray projection. Energy E+ν∫Z=E0 follows by divergence-free transport and pressure cancellation. Thus ∫Z≤E0/ν.

Set a=A/M². The enstrophy law Z′=2P−2νA, P=−⟨u·∇u,−Δu⟩ with the sign chosen so that this law holds (equivalently P=⟨u·∇u,Δu⟩), yields |P|≤C Z^{3/4} A^{3/4} by Hölder and Sobolev. Hence |P|/M²≤C Z^{1/4}a^{3/4} ≤ (ν/2)a+Cν^{−3}Z. The exact record Stieltjes law
 ∫₀ᵗ Z′/M² = Z(t)/M(t)²−1/Z0 +2∫₀ᵗ Z M^{−3}dM ≥ −1/Z0
 gives ν∫a≤1/Z0+Cν^{−3}∫Z. No bound on M needed; constants independent of reactivation count (M is absolutely continuous on compact smooth strips). These are upper bounds for integrals of specified quantities, not two independent accounts of critical dissipation. Taking powers of the same physical gradient does not create new credit.

## 2. DOKAZANO: full cubic energy and geometric/memory storage
h(u)=|u|u, Y=∫|u|³/3, D3=ν∫ |u|(|∇u|²+|∇|u||²). Then Y′+D3=−∫h·∇p. Use a smooth regularization at zero speed and limit on smooth strips.
At endpoints U,V use d=U−V, H=δh, J=H·d, q=n·d, ρ=|x−y|, n=(x−y)/ρ. Distinguish M_Z above from actual pair memory M_p=(min_{s≤t}ρ(s))^{−3}. K0=ρ^{−3}(3nnᵀ+κI), κ=1/4, c0=3/(8π). Use fixed radial χ and dyadic χ_j forming χ. With Bp=M_p−ρ^{−3}≥0, exact kernel decomposition Ktilde=K0+(1+κ)Bp I. From full-h chord inequality in COUPLED-RESIDUAL-HISTORY-TELESCOPE-CURRENT-LEDGER.md, HᵀK0d≥ρ^{−3}w|d|²/8, w=(|U|+|V|)/2.
 Original S=Y+F0+Fhist, F0=(c0/3)∫χ HᵀK0d, Fhist=(c0/3)(1+κ)∫χ Bp J.
 Original actual monotone microscopic history selector ψ_j and γ_j=1−ψ_j have D₂γ_j≥0.
 G_hist=(c0/3)(1+κ)Σ∫χ_jγ_j Bp J.
 Exact exchange R_hist,γ=G_hist′−I_transfer−c0(1+κ)Σ∫χ_jγ_j qJ/ρ⁴, I_transfer=(c0/3)(1+κ)Σ∫χ_j D₂γ_j Bp J≥0.
 S_net=S−G_hist=Y+F0+(c0/3)(1+κ)Σ∫χ_jψ_j Bp J≥Y.
 This is a signed endpoint transfer of existing memory, not new dissipation. The coercive current stock F0 persists on ALL spatial ownership sectors.
 Full radial Hessian identity F_H=−Y+C_R, |C_R|≤C R0^{−3/2} E0^{3/2}. Thus the corresponding full pressure+viscosity+cutoff source is C_R′+D3−W_far, not a bounded signed primitive independent of D3. Cannot delete it and keep 3/4 D3. See b9126f9… and independent new CORE audit.
 
## 3. DOKAZANO as algebra: complete exclusive source partition, including unresolved owner
Represent each original physical source on its own domain (pair-space shell, full pressure projection, receiving-mode operator, or original global term). Use a tagged disjoint union if domains or densities differ. Do not equate different source types because the same geometric mask appears in them. Start from full source coefficient θ0=1 on each domain, or from the actual original coefficient factored out. For ordered masks m_i∈[0,1] define λ_i=θ_{i−1}m_i, θ_i=θ_{i−1}(1−m_i). Then Σ_{i=1}^n λ_i+θ_n=1 pointwise, all nonnegative; for infinitely many allocations θ∞=lim θ_n, monotone and same equality. For any signed density f, Σλ_i f+θ∞f=f BEFORE estimating. On each compact smooth strip where f is integrable the countable identity follows by domination with |f|, not uniform smoothness up to T*. At a finite shell truncation include all nonrepresented inner/outer shells as a separate uncovered tail, never assign them zero. Assign actual spent fractional components first, and keep their reserved positive fractions OFF further owner recursions. This is a constructive exhaustive partition of *coefficients* with residual explicitly present, not proof of coverage by controlled masks.

### Matching original full-h viscosity share
Use ordered actual analytic manifest 13d08d8…, updated 82afe313, a9389d41, 41fd67a7. All m_i are selectors on the preceding fresh owner, not independently added masks:
1. history/current microscopic pre-square allocations; near ring (choose ONE quarter alternative).
2. weak velocity (old Dc/4), cone full square, fractional relative cap with its actual original Qstar.
3. high speed inside R_pair, full adaptive Rν, outer Wcrit, low relative chord T_j, log chord Tlog, relative gradient.
4. own/partner favorable sign, far partner Rfar, direct low speed L1/L2, partner low speed Lp (24d11f73/c545fdda one allocation), reciprocal window.
5. original spectral orientation gate N≤P/2+τ_j g.
6. optional groupwise full-P fresh test N_J≤P_J+B_J FIRST on disjoint complete groups. If taken, those weights removed before local tests. Remaining local gate P/2+τ_j g<N≤P on fresh only.
7. new full one-endpoint low selector min(|U|,|V|)≤Lp_j (a9389d41 alternative replaces earlier ratio gate, not stacked); high tail max≥T_hi,j (41fd67a7).
8. exact θ_final = untouched middle-amplitude owner after all applicable old exclusions. No inferred emptiness if Lp<T_hi. Old partial component shares that no longer have matching full Q+Hnet belong to DIFFERENT tagged domains, stay explicit.
On fresh matched block G=Q/2+P_H−N_H. Already spent Q/P reserves excluded from steps 6–8. Complement of the full old orientation gate strictly has P_H/2−N_H<−τ_jg; grouping this same half-margin cannot pay it. New actual grouped target P_H−N_H can be favorable and does not recycle previous half-P. Endpoints of the actual min/max masks and total counts are not independently charged.
 STATUS: exact recursive partition is rigorous; cited sufficient bounds retain their stated hypotheses and are referenced, not independently re-proved in full here. Source-only treatment is used only for receipts already proved that way. Any receipt whose proof differentiates its own stock retains that real endpoint and interface. A fully instantiated *numerical* master with all original profile constants, historical masks and fractional coefficients has not been recovered on archived periodic fields; coverage by known bounds is not complete.

### Other physical domains
Scalar comparable receiving operator T_mid,j from JOINT-HELICAL-VISCOUS-STORAGE-MASTER-LEDGER.md: actual J_mid=Σ⟨Dh(u)T_j u+T_j h, Leray(u×ω)⟩. Keep signed entire P_old subtraction, radial mismatch and moving cutoff debit once. Split actual trilinear configurations into proven same-helicity narrow self radial shares and other actually audited disjoint refinements, with final complement J_other. Never attach a pair-space selector to an operator projection unless the exact commutator is included. For unmatched pressure/geometry/variable-center and old component fractions, keep original coefficients and the residual U_actual_unmatched. These are tagged original terms, not substitutes for the full Poisson law. There is no unique common position-frequency probability space required to add unrelated densities; each original integral carries its own actual coefficient.

## 4. DOKAZANO: exact internal boundary identity, including diffusion
Let D₂=∂t+U·∇x+V·∇y, ∂X=∂x+∂y, L₂=D₂−νΔ_X. On finite annuli and smooth weights with sufficient decay, joint transport is divergence-free on (x,y). Hence for common kernel k and partitions λ_i with Σλ_i=1,
 d/dt ∫ k Σλ_i f_i
 = ∫ k Σλ_i L₂ f_i + ∫ (D₂k+νΔ_X k)Σλ_i f_i + ∫ Σ f_i A_i,
 A_i=k(D₂λ_i+νΔ_Xλ_i)+2ν∇_Xk·∇_Xλ_i.
 All material motion, moving radial cutoffs, X-dependent ownership and diffusive interface terms included. Since ΣA_i=0, the last integrand equals
 Σ_{i<j}(f_i−f_j)(λ_j A_i−λ_i A_j).
Proof: expand the pair sum, then use Σλ=1 and ΣA=0. No inequality or sign imposed.
If every f_i is the SAME density, this block vanishes identically; same radial kernel has ∇_Xk=0 and remains a shared physical flux. If density differs, only this actual signed jump remains. Include external true boundaries and endpoint terms. Where the source is sharp, use source-only masks: multiplication is measurable, no derivative is ever taken; if an individual sharp stock is differentiated, distributional fluxes must be justified by a smooth approximation and convergence of the combined expression, not of independent formal products. No uniform bound on arbitrary density jumps follows from Σλ=1. The identity also applies to time-dependent smooth fractional ownership. A spatial Fourier operator P has Σ[P,λ_i]=0 on identical input, but Σ[P,λ_i]f_i need not vanish for different inputs. No exchange of nonlinear projection and mask assumed.

**Preferred representation:** keep the entire original S_net from §2 throughout. Apply all new ownership masks in §3 ONLY to the source integrals after exact stock differentiation (as in the prior analytic sector notes); no artificial λ′ or Δλ is then introduced. This eliminates the extra stock partition boundary cost for all such source-only selections, independent of how fast masks switch. It does NOT remove actual historical I_transfer, moving receiving operator B_move, or true outer/internal fluxes already present in the original differentiation. If taking the alternative scalar telescope, its viscosity and terminal stock must be transferred once with the actual signs. S_net−bF_lo≥Y is unproved; do not assume.

## 5. DOKAZANO: exact W production, and precise mismatch
Distinguish relative gradient T=δG from 6×6 Hessian matrix T_H in the viscosity block. F=−δ(G²+∇²p), L₂T=F, Γ=T:T/2, W=ν|∇_XT|²/2. Then
 L₂Γ=T:F−2W, Vd=νΔ_XΓ−2W.
 J_i=(∂_{Xi}U·∇x+∂_{Xi}V·∇y)T, 
 L₂W=νΣ_i T_i:(∂_iF−J_i)−ν²|∇²_XT|².
 ∂_iF=−{Gbar,T_i}−{∂_iGbar,T}−δ∂_i∇²p, trace-free T_i kills scalar pressure; skew Gbar anticommutator cancels in T_i:{Gbar,T_i}. The mixed rotation terms remain. Common-X integration of T:δK on *full relative radial* shells vanishes by ∂Xi Tij=0; actual θ adds the exact pressure interface ∫k (∂Xiθ)Tij∂Xjδp. Similarly W pressure term adds the differentiated interface. The full signed Hessian law uses R=Σ_i z_i z_iᵀ, z=(relative gradient, common gradient); P_H−N_H=tr(T_H R), L₂tr(T_H R)=tr((L₂T_H)R+T_H L₂R−2ν∇T_H:∇R). Spectral curvature of positive/negative split cancels for full net exactly, not half-P. These are different observables; the common gradient and the mixed blocks cannot be inferred from W and Γ.
 Exact W integrated owner formula is d/dt∫kθW=∫kθ L₂W+∫(D₂(kθ)+νΔ_X(kθ))W; diffusion Vd weighted ∫kθVd=ν∫ΓΔ_X(kθ)−2∫kθW. Boundary formula §4 accounts for common stock exchanges. Lower necessary W record cost cνE0^{−1/4}(M^{3/4}−M0^{3/4}) on complete adaptive annuli is not an upper bound or an unspent D3 debit. The actual owner lacks full-shell positivity and interface control.
 Exact record unweighting: for j(t)=∫₀ᵗ f/M², ∫₀ᵗ f=M(t)²j(t)−∫j d(M²). Need true signed correlation or upper endpoint control; bounded j alone does not close it. W is a diagnostic of physical gradient response, not a new account. No new charge of W or recovered squares.

## 6. Signed master and allocation table
Retain the original preferred inequality from 4f1238… and JOINT-HELICAL-VISCOUS-STORAGE-MASTER-LEDGER.md:
 S_net′+3/4 D3+Q_unused+I_transfer ≤ C0 S_net+B_known+b J_other+V_mixed,fresh+U_actual_unmatched.
 V_mixed,fresh=−(ν c0/3)Σ_j ∫θ_final χ_j ρ^{−3}(P_H−N_H).
 Values of b and C0 follow the original proof. On tagged domains use the original exact unmatched coefficients and signed expressions, not absolute values. All closed source bounds and signed bounded primitives enter B_known with a uniform upper primitive. Source-only partition eliminates artificial interface terms, not U_actual_unmatched. 
- Energy: E+ν∫Z=E0; physical kinetic loss only, no added D3. DOKAZANO.
- Record a: finite ∫a from §1; normalized, not unweighted. DOKAZANO.
- Critical viscosity D3=Dc+Dg (original decomposition): at most Dc/4+Dg/4 allocated in the current-radius version. 3/4 remains unspent. Alternative old weak memory-gradient debit cannot be added to new weak compression. DOKAZANO conditional on exact original chosen allocation; no new use here.
- Microscopic full force and far/low work: use proved signed bounds without taking their square again. DOKAZANO on stated sectors.
- History: exact eligible G_hist endpoint; I_transfer retained nonnegative. DOKAZANO.
- Full scalar stock: high bounded endpoint, lower L^p exposure p<4/3; no uniform endpoint for F_lo. DOKAZANO stated estimates; unweighted lower-stock transfer OTVORENO.
- Mixed matched viscosity: original Q/2 and previous positive reservations retained once; fresh full-P group, low and high disjoint paid bounds. Final middle amplitude net remains OTVORENO. No new Q or P reserve.
- All W/Γ identities and lower costs: DOKAZANO; actual diagnostic-to-original critical signed upper bridge OTVORENO.
- NEMESIS: separate sampled controls, full-field and pair hash check; 12 W, 6 fresh-P, archived partial owners. NUMERIČKI POTVRĐENO only there; full original numerical mask reconstruction and history remain OTVORENO.
- P4 periodic path: separate finite-time validated stability problem, not an R³ universal regularity proof. No restart from numerical zero error.

## 7. UVJETNO: explicit standard smooth continuation
The exact outstanding target on a fixed smooth history is
 sup_{0≤t<T*} ∫₀ᵗ [b J_other+V_mixed,fresh+U_actual_unmatched] ds <∞,
 with *all* unmatched contributions included at their actual coefficients and no dependence on t or shell/spectral cutoff. This is the original unresolved target, not a new lemma or accomplished result. A negative signed primitive need not have finite total variation; upper prefix suffices. If proved, integrate the master on any prefix, use B_known upper primitive and nonnegative left terms. S_net(t)≤C_T+C0∫₀ᵗ S_net; Gronwall gives uniform S_net bound, then from SAME inequality (3/4)∫D3≤C'_T (drop S_net,Q,I≥0). Hence ∫₀ᵀ*||u||₉³=∫|| |u|^{3/2}||₆² ≤ Cν^{−1}∫D3<∞ by Sobolev since |∇|u|^{3/2}|²=(9/4)|u||∇|u||². 
 Hölder 9,18/7,2 and interpolation ∇u between L² and L⁶ with exponent 1/3 give |P|≤C||u||₉ Z^{1/3} A^{2/3}. Young with actual νA yields Z′+νA≤Cν^{−2}||u||₉³ Z. Gronwall + energy imply uniform H¹ norm on [0,T*). Standard subcritical H¹ local strong existence and uniqueness on R³ with lifespan bounded below in terms of ν and H¹ bound then extends past T*: start at a smooth t<T* less than that lifespan away. No need for pre-existing smooth solution at T*. Higher regularity by positive-time smoothing, same old unique trajectory.
 Thus this conditional bridge is rigorous; proving the displayed signed upper prefix remains the actual gap. No universal brake or global regularity claimed.

## 8. Independence and reproducibility
Companion exact integer checks: ownership partition and signed internal-difference identity over 4096 varied finite cases. This tests algebra only; no finite test proves continuum estimates. Prior actual CORE counterexamples to pointwise W generation and half-Hessian budget are preserved. Independent audits and NEMESIS results linked separately. Preserve all old finite budgets and only use estimates at their original scope.