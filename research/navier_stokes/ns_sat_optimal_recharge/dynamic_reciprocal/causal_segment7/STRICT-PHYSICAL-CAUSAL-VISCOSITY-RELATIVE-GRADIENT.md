# Strict physical causal viscosity: relative-gradient network and exact shared-stock response

25 Dec 2026. **Exact common-gradient strain/pressure equation, skew cancellation, finite normalized gradient action on the entire record-dependent outer band, causal signed loss allocation of actual gradient and critical complement densities.** These are new bookkeeping and uniform weighted results, NOT an unweighted critical-production bound. Same smooth unforced solution, 3/4 D3 remains untouched.

## 1. One fluid, exact kinetic → gradient chain

Use previous conventions E=||u||₂²/2, Z=||ω||₂², E'=-νZ, A2=||Δu||₂², M=max_{s≤t}Z(s), Q=M/Z0, L=log Q. Pair U,V with X,y,ρ,n,d,q,m,b from earlier. D=∂t+m·∇X+d·∇y, div_(X,y)(m,d)=0; ∇X translates both endpoints. Let G_U=∇u at U position, G_V similarly, T=δG, \bar G=(G_U+G_V)/2, \bar S=sym \bar G, \bar Ω=skew \bar G. Full p satisfies −Δp=tr G²; K_p=∇²p, pressure Hessian exactly determined, no independently assigned endpoint forcing.

For kinetic relative stock e_d=|d|²/2 and gradient stock Γ=|T|_F²/2, the exact equations are
(D−νΔ_X)e_d = −d·δ∇p−2ν Γ,
(D−νΔ_X)T=−δ(G²)−δK_p,
**(D−νΔ_X)Γ = N_Γ−V_Γ, V_Γ=ν|∇_X T|²,
N_Γ=−\bar S:(TTᵀ+TᵀT)−T:δK_p.**
The second follows from the full material gradient law D_tG=−G²−K_p+νΔG. Indeed δ(G²)=\bar G T+T\bar G; Frobenius T:δ(G²)=\bar G:(TTᵀ+TᵀT), so the skew part of the mean rotation cancels exactly in the scalar production. It still rotates all tensors in their matrix evolution. For each fixed separation, ∫_X T:δK_p=0 by integration by parts and solenoidality, just as ∫_X d·δ∇p=0. Locally these pressure terms can have either sign and drive gradients' geometry; they are not zero on arbitrary material subsets. The identities retain actual angle, compression and transport through d and the pair material derivative. One can write Dρ=−ρb, Dn=d⊥/ρ, Db=b²−(|d⊥|²/ρ²+n·δa/ρ), D_tω=Sω+νΔω; these are the same actual coupled equations. The actual kinetic loss 2νΓ is not the time derivative of Γ and is not a second store of physical E. V_Γ is a further gradient-stock loss, not an additional kinetic energy debit.

## 2. Uniform full outer normalized gradient action (no new D3)

Existing uniform clocks: ∫Z≤E0/ν, ∫A2/M²=P*<∞ on every smooth prefix; ||G||∞≤C_G Q² (previous local smoothing bound, constants depending on initial field and ν, not a uniform gradient assumption). Norms here Frobenius. Full Poisson Hessian ||K_p||₂=||tr G²||₂≤C_G Q²√Z by Fourier norm exactly 1. ||T||₂≤2√Z, ||∇_X T||₂≤2√A2. Thus ∫_X |N_Γ| ≤12 C_G Q² Z, using the complete signed expression above; the pointwise pressure contribution carries its actual sign before this bound. For radial whole-shell integration pressure cancels exactly, so the upper absolute bound of the joined source is conservative.

Use original fixed annulus χ_j, R_j=R0 2^-j, support R_j/4≤ρ≤R_j, ||χ'_j||∞≤Cχ/R_j. Set C_s=4π log4. Use actual outer selector ζ_j(t) for near radius max(R_joint,r_c/Q); ζ_j monotone nondecreasing (outer region grows as cutoff decreases). As in prior ledger, ζ_j>0 requires R_j Q>8r_c (up to the fixed radius convention), hence number of active j is ≤C_N(1+L) with C_N=2+max(0,log₂(R0/(8r_c)))+1/log 2. On ζ'_j nonzero also 1/Q≤R_j/(8r_c). Choose the explicit normalization μ=Q^-2/(1+L), and density v_j=μ ζ_j χ_j ρ^-3 Γ. This logarithmic weight is only a clock; it is not physical damping.

Exact
(D−νΔ_X)v_j = μ ζχρ^-3 N_Γ − μ ζχρ^-3 V_Γ + 3b v_j − [2+1/(1+L)]L' v_j
+ μ ρ^-3 (ζχ'_j q+ζ'_j χ) Γ.
The two cutoff contributions and all signs are retained. Current-shell drift expansion/compression is 3b v, not viscosity. If using smooth radial continuous cutoff rather than these shell weights, the corresponding actual radial derivative replaces χ'_j q.

Uniform prefix checks:
* ∑∫v_j≤2 C_s C_N Z0/Q.
* ∫∑ μ ζ χρ^-3 |N_Γ| ≤12 C_s C_N C_G E0/ν.
* ∫∑ μ ζχρ^-3 V_Γ ≤4 C_s C_N ν Z0² P*. This is the actual normalized relative-gradient viscous action, from already known weighted palinstrophy, not new physical E or D3.
* |q|/ρ≤||G||∞≤C_G Q², so ∫∑|3b v_j|≤6 C_s C_N C_G E0/ν; fixed radial cutoff flux ≤2 Cχ C_s C_N C_G E0/ν (use the whole support annulus for derivative). This includes both signs, no presumed direction of transfer.
* Normalization loss separately ∫∑[2+1/(1+L)] L' v_j≤6 C_s C_N Z0∫L'/Q≤6 C_s C_N Z0.
* ∫∑ μρ^-3 |ζ'_j|χΓ≤2 C_s Z0∑(R_j/(8r_c)) Var ζ_j≤C_s Z0 R0/(2r_c) for Var≤1. This is the actual movement of the record threshold; every fixed shell enters only once.
All constants uniform up to a potential singular time; finite partial sums and limits by these nonnegative absolute bounds. No D3 assumption. This is a new bounded **two-point normalized pressure/deformation and true viscous gradient action** summed over the growing full outer band without imposing arbitrary fixed shell summability (the 1/(1+L) factor exactly compensates the count). An alternate fixed summable scale family over all j is obtained directly by replacing μ with η_j Q^-2 and ∑η_j<∞; this does not assert an unweighted near-band sum.

The norm of the actual gradient response can decrease while A and H increase. A numerical or exact decrease of v includes the explicitly recorded normalization; the unnormalized Γ equation is the physical test. The uniform μ-weighted clock does NOT pay the unnormalized critical outer source. In particular removing μ or inserting a factor growing like critical A is not justified by this result.

## 3. Exact causal response allocation in material pair variables (not an independent source model)

The actual critical excess stock from the preceding proof is s_g=ρ^-3 g_j(B)≥0, B=δh_eᵀ K_n d, g=B−f with f=K_j B/(K_j+B). Write Q_i, L_i, Γ_i for the complete square, correction and curvature of the earlier common-translation velocity Hessian (do not confuse Γ_i with the gradient stock Γ above). Before estimating the remaining outer source, the exact complementary equation is
(D−νΔ_X)s_g =
ρ^-3 g'(B)[B_p+B_ang+B_W+ν∑(L_i−Γ_i)]
+3b s_g − D_g,pair,
D_g,pair=νρ^-3[g'(B)∑Q_i+g''(B)|∇_X B|²]≥0.
Here the name D_g,pair is a local pair square, **not the original D_g part of D3**. Same actual trajectory, no new viscosity. On B=0, g′=0 and ∇B=0 a.e. since B≥0; the complementary loss vanishes there by the unsplit or regularized limiting identity. All actual scale-boundary terms are added by multiplying by ζχ, exactly as before. Complementary square uses the same original full square, not an independent sink. Previous clip equation contains the opposite extra curvature, so these cancel when full B is reassembled. In particular for moving positive K allowed, f_BK=2KB/(K+B)^3, f_KK=−2B²/(K+B)^3 and the full Hessian is −2(K,−B)⊗(K,−B)/(K+B)^3. Extra clipped diffusion is +2ν|K∇_X B−B∇_X K|²/(K+B)^3, with opposite in g. The actual cap transfer f_K DK and g counterpart cancel; moving K not needed for the closed amplitude prices.

Here is an exact way to retain the whole time history, including overlapping episodes without forcing each to end. On a fixed smooth prefix and a finite shell sum, a nonnegative actual density v (e.g. v_j or ζχ s_g) has
(D−νΔ_X)v=F_v−d_v−n_v,
d_v≥0 physical loss, n_v≥0 separate normalization when present; F_v includes actual signed pressure/deformation/angular/recharge and BOTH boundary fluxes. No assumed sign of F_v. Set λ_d^m=min(m,d_v/v), λ_n^m=min(m,n_v/v) where v>0, zero at v=0. For the gradient square, differentiable T=0 implies ∇T=0 almost everywhere on that zero set; thus physical loss is zero there a.e. The same holds for the complementary critical stock as above. These rates are defined from the actual history, not chosen as a brake. The exact equation is
(D−νΔ_X+λ_d^m+λ_n^m)v=F_v−r_m,
r_m=d_v+n_v−(λ_d^m+λ_n^m)v≥0.
On each finite smooth prefix with integrable stocks/forces (or first use finite shell and integrable localized data with their boundary fluxes), r_m→0 in L¹ by monotone domination, not by assuming uniform near-singular gradient bounds.

The positive time-dependent advection/common-X-diffusion evolution U_m(t,s) with the actual divergence-free pair drift and bounded nonnegative killing λ_d^m+λ_n^m is mass-contracting. For each integrable nonnegative input w at time s, integration of its equation gives exact
∫ U_m(t,s)w + ∫_s^t∫ λ_d^m(τ) U_m(τ,s)w + ∫_s^t∫ λ_n^m(τ) U_m(τ,s)w = ∫ w.
This is the material-space counterpart of earlier modal K+V+B=1: survival, actual square-loss contribution, separate normalization. Can justify by bounded-rate splitting of advection/diffusion with loss, or common Brownian translation with drift, then integration over volume; no need to change any physical trajectory. Full actual solution has exact Duhamel
v(t)=U_m(t,0)v(0)+∫₀ᵗ U_m(t,s)[F_v(s)−r_m(s)]ds.
The signed source is assigned only AFTER all coupled tensor terms are assembled; by linearity overlapping signs are retained, and finite-prefix error bounded by ∫r_m→0. Adjacent spatial-shell boundary fluxes appear in F_v with actual opposite signs where the underlying stock has the same radial weight. Distinct f_j/g_j thresholds require their exact complementary transfers; no cancellation of unequal weights is assumed. The total kinetic E account is not spent again. This is an exact chronological allocation of actual produced gradient/critical stock between current stock and actual eventual losses. It does NOT supply a uniform lower bound on fraction of a signed input lost before an arbitrarily short subsequent recharge, or a uniform upper bound on the unweighted total positive F_v. These quantities remain dependent on actual coupled pressure and geometry. No future transition is assumed, and the proof is not a regularity argument by stochastic representation.

## 4. CORE actual signed counterexamples (strict finite fields, not just algebraic donor)

Native CORE dedicated archive https://github.com/Frane12/DRNAS-GENESIS/commit/78f338e72a600ab63023d05261bab3e27708170e, 14/14 audited no CDCL. In 3696 full Fourier configurations, 1230 simultaneous H,b′,A′ positive, of these 927 B′>0 and 303 B′<0, including 54 both speeds and true forces declining. The latter have B′<0 and A increases entirely through spatial weighting. In the exact canonical axial 462-row simultaneous-positive panel, ζ=|δG|² decreases in384, weighted |δ∇g|² decreases in396, both in348. Of54 force-opposition rows,24 both decrease. Exact field abc=(1,−1,1,−1), h=1,ν=1/27375,W=1 has G_U=diag(−2,1,1), G_V=diag(−1,1/2,1/2), ζ=3/2; self-deformation +9/2, full pressure Hessian −467/20, viscosity −3/9125, ζ′=−688037/36500. Weighted gradient derivative 1718332/16425−(333949/8760)√18≈−57.1212. Actual immediate gradient weakening is pressure redistribution, not merely a record-normalization artifact. Strict signs persist for a local smooth interval but do not describe arbitrary future time.

The exact shear u=(2+cos y−(3/10)sin2y,0,0) solves unforced periodic heat NS, p=0. At y_U=π/2,y_V=0,W=0, B=5/4, B_X=−3/4, B_t^ν=−11ν/4, diffusion-corrected material source −3ν/10. K=1 clip source after common diffusion +16ν/405; direct f_t=−44ν/81. Exact opposite clip/complement curvature, strict signs also for small W>0. This falsifies instantaneous sign of isolated clip visc residual, not the original summed dissipation or entire cumulative bound. Native finite clip panel: 100 positive corrected clip visc sources with negative direct and base; zero split violations. No claim that these local shear examples have positive global H.

CORE also shows α=0 endpoint estimates with ONLY E0 uniform can fail for distinct solenoidal fixed-energy initial data: compact curl of a cutoff vector potential with interior high-frequency shear and fixed plateau amplitude. On O(log k) annuli of a fixed exterior, opposite endpoint phases provide B≥c>0 on positive fractions of pair labels, hence ∫ρ^-3 f(B)≥c log k for full/fixed-cap B. This does not refute data-dependent constants, actual adaptive cap or one-fluid cumulative bounds. Fixed-energy concentration u_ℓ=α u*(x/ℓ), α~ℓ^-3/2, local advective time ℓ/α, actual ν_eff=ν/(αℓ)→0 gives distinct smooth NS fields with strict Euler-limit positive-H/A/b production on a fixed rescaled short interval, and positive localized ∫A b action scaling α³ℓ⁴ ~ℓ^-1/2. Signed whole-domain cancellation and one-fluid long history are not contradicted. These results rule out uniform E-only positive localized action shortcuts without the actual coupled telescope.

## 5. Relation to main continuation inequality

Retain previous proved direct compression amplitude split, exact raw clipped telescope with explicit old square/projection caveats, all near/memory/known sectors and single 3/4 D3 reserve. The new normalized full outer gradient clocks and exact causal signed allocation above are valid, but cannot be inserted as a bound of the residual **unweighted** critical pressure/mixed/strong compression. The net inequality remains Ψ′+3/4 D3+Q_ext+I_transfer≤C0 S_net+C_known+C_geom+R_rem with R_rem itemized in the amplitude note. The shared causal representation gives actual physical loss bookkeeping within R_rem; it is not a new unproved sufficient hypothesis presented as closure. No uniform bound of its whole signed prefix established. No global proof.

Companion JS validates 512 rational exact full relative-gradient/rotation cancellation, cap Hessian and differentiated completed-square identities. NEMESIS trajectory data and independent spatial/temporal controls reported separately as actual results, not in this analytic proof.

## 6. Unnormalized delayed signed action in actual time, arbitrary disjoint causal episodes

There is also a time-weighted bound with NO record normalization in the gradient equation. For each fixed shell write W_j(t)=ζ_j∫χ_j ρ^-3 Γ. Its exact full signed production U_j=W_j′ is the sum of actual strain-pressure source, gradient viscosity −V_Γ, real compression/transport of kernel and selector (Section 2 with μ identically 1; include ζ′). For disjoint intervals I=[a,b] selected in the actual history of this shell, let w_I(t)=min(τ_I,b−t), with any τ_I>0, or any nonnegative AC nonincreasing causal weight w satisfying w(b)=0 and 0≤−w′≤1. Exact
∫_I w_I U_j = −w_I(a) W_j(a)+∫_I(−w_I′) W_j.
This is the actual physical time clock, not a rescaling by peak magnitude. In particular [∫_I w_I U_j]_+≤∫_I W_j. Sum even over infinitely many disjoint episodes per shell:
**∑_{j,I}[∫_I w_I U_j]_+ ≤ ∫∑W_j ≤ 2 C_s C_N (1+L(T)) E0/ν.**
For any fixed summable scale family this bound is uniform without the last record factor. For the unweighted active exterior it grows at most linearly in log record. The right side is precisely the relative kinetic action of common-gradient loss, since 2νΓ occurs in the exact relative kinetic equation, not an extra dissipation. Bound also covers incomplete cycles ending at the considered prefix; the weight vanishes at the endpoint, not the actual stock, which is not assumed to vanish.

Likewise the actual full raw current critical stock F_j=∫χ_j ρ^-3 B (full or excess with proper signed cap transfer) has exact derivative including all angular/pressure/viscosity/cutoff contributions. On the fixed shell alone, ∫F_j≤4π C1√E0 √R_j E0/ν from amplitude note; thus the sum of positive **signed time-weighted** actions of that *combined* raw critical source over arbitrary disjoint shell-time episodes is finite by the very same integration by parts. Moving exterior selector contributes its actual derivative and is included in U_j. No phase clipping or artificial reset. This applies to shell-time intervals common to pair labels; label-dependent time masks would require their actual spatial diffusion terms, not covered here. It is not a bound of the positive variation or of an unweighted terminal impulse. Arbitrarily short bursts can have tiny remaining-time weight. The missing unweighted R_rem in the net continuation inequality remains missing; no inference from the bounded delayed action to its unweighted total is made.

## 7. Exact separation of true pressure anisotropy from reversible strain/rotation exchange

Write X_s=δS, X_o=δΩ with S=sym G, Ω=skew G; Γ_S=|X_s|²/2, Γ_Ω=|X_o|²/2, Γ=Γ_S+Γ_Ω. The actual scalar Hessian pressure trace cannot drive relative gradient energy: tr X_s=0 and X_o:K_p=0, so T:δK_p=X_s:δK_p^0, K_p^0=K_p−(Δp/3)I. Thus actual pressure in the Γ equation specifically acts on relative strain anisotropy, not directly on the relative rotation norm. Pressure still alters future vorticity through the shared deformation.

At each pair the exact tensor equations give
(D−νΔ_X)X_s=−(\bar S X_s+X_s\bar S)−(\bar Ω X_o+X_o\bar Ω)−δK_p,
(D−νΔ_X)X_o=−(\bar S X_o+X_o\bar S)−(X_s\bar Ω+\bar Ω X_s).
Set exchange ℛ_so=tr[X_s(\bar Ω X_o+X_o\bar Ω)]. Then the two actual energy equations are
(D−νΔ_X)Γ_S=−2tr(\bar S X_s²)−ℛ_so−X_s:δK_p^0−ν|∇_X X_s|²,
(D−νΔ_X)Γ_Ω=+2tr(\bar S X_o²)+ℛ_so−ν|∇_X X_o|².
The full exchange cancels **exactly, locally**, irrespective of sign, leaving the Section 1 production. Because ∫_X Γ_S=∫_X Γ_Ω for each y by solenoidality, and the same equality for their common gradient losses, fixed radial shell integration of their difference has exact compensating combined source/transport relation; it includes the actual flux (χ'_j q)(Γ_S−Γ_Ω), not an assumption of separate balance pointwise. Formula is for velocity-gradient pair density, not the original physical D3. The extended JS verifies the cancellation on 512 rational tensor pairs. 

On the actual positive-H NEMESIS seed and early trace, full common-gradient stock Γ is observed to grow from12.25 at0 to13.61827 at.3 then fall to13.44998 at.3775 while S and global H still rise. Actual Γ′ switches +.381663→−5.020817; nonlinear deformation source +45.5715→+48.9546, pressure −45.0469→−53.7882, actual νδG:δΔG −.14296→−.18723. True common loss .0152557→.0191944; direct viscosity also includes νΔ_XΓ, not interchangeable with loss. This is measured in the full replay from initial conditions with verified previous native checkpoints and separate spatial/dt checks; full archive to be added when finished. It shows a pressure-driven gradient-stock turn BEFORE a whole critical-stock turn. No monotone gradient assumption and no proof of subsequent or universal brake.
