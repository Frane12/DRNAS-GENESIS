# DRNAS YOYO — coupled energy redistribution and storage recharge

Continuation of complementary-sector commit 66670c06ce15d38f8bf680ab2dd0e4aff0f14b7f. Scope: one unforced smooth 3D NS branch up to any smooth endpoint on R³ or mean-free periodic box, same inner-product normalization as earlier. Fixed-time identities and genuine cumulative partial bounds; no claim of complete high-stock or global-regularity closure. No new unrelated trajectory. Present N256 continuation 51536744375 remains pinned to exact eligible N192 t=2.8 anchor.

## 1. Kinetic-energy redistribution and delayed heat comparison

Let E=||u||²/2, Z=||ω||²/2, D=ν||∇ω||², H=P-D, E'=-2νZ and Z'=H. L=u×ω, Lσ=Leray(L); u_t=νΔu+Lσ, <Lσ,u>=0. Denote spectral kinetic energy by e_k (or density in R³) and signed nonlinear transfer by T_k=Re(u_hat*·Lσ_hat), with exact Parseval weights:

    e_k'=T_k−2ν|k|²e_k, ΣT_k=0, Σ|k|²T_k=P.

This exact exchange does not assume a one-way cascade. Pressure is absent as a direct global spectral work source because of incompressibility, but affects the evolving velocity, vorticity geometry and local fluxes.

For τ>0 define the NONNEGATIVE physically specified spectral stock

    Rτ(t)=Σ(1−exp(−2ντ|k|²))e_k(t)
         = E(t)−E(exp(ντΔ)u(t)).

This is the kinetic energy that the present spectrum would lose to pure viscosity over a lag τ, not a second actual loss. D_fast=2νΣ |k|²(1−exp(−2ντ|k|²))e_k, D_slow=2νZ−D_fast, Tτ=Σ(1−exp(−2ντ|k|²))T_k. Exactly:

    ∂tRτ = Tτ−D_fast,
    D_slow ≤ E/(e τ), ∂τRτ=D_slow.

The bound uses x exp(−x)≤1/e. ΣT_k=0 implies Tτ=−<exp(2ντΔ)u,Lσ>. Taking the divergence form of nonlinearity and using heat L²→L³ gradient smoothing and Sobolev,

    |Tτ|≤ ||∇exp(2ντΔ)u||₃ ||u||₃²
         ≤ C(ντ)^−1/4 E^(1/2) Z.

This is a full nonlinear estimate, including all frequencies, for the TOTAL signed smooth spectral transfer; not a bound for the sum of absolute transfers per Fourier mode. Therefore

    ∫₀ᵀ |Tτ|dt ≤ C(ντ)^−1/4 E0^(3/2)/(2ν)
    ∫₀ᵀ |Rτ'|dt ≤ C(ντ)^−1/4 E0^(3/2)/(2ν)+E0.

Independent of T, Z maximum and number of renewals. A sequence of disjoint increases of fixed size δ in this stock is bounded by TV/δ. An infinite sequence with shrinking increments isn't excluded; no assertion that a large local S_B renewal requires an increase δ in Rτ.

For positive absolutely continuous nonincreasing adaptive τ(t)≤τ0 (e.g. record lag), exact chain rule adds τ' D_slow, nonpositive. Bound using the same single kinetic energy law:

    ∫ τ^(1/4) |dR_{τ(t)}/dt| dt
       ≤ C E0^(3/2)/(2ν^(5/4)) + τ0^(1/4) E0
                          + (4/e) E0 τ0^(1/4).

Proof: transfer estimate times τ^1/4, D_fast≤2νZ, and
∫ τ^1/4 (−τ')D_slow≤(E0/e)∫ (−τ')τ^−3/4≤4E0τ0^1/4/e. For τ∼M^−4/7 this closes the weighted M^−1/7 net moving stock variation. The vanishing weight cannot be dropped. This is not a second independent physical energy budget; it is an estimate on a bounded diagnostic of the same ledger.

For actual endpoints s<t, lag ℓ=t−s, Duhamel gives a=exp(νℓΔ)u(s), b=u(t)−a=∫_s^t exp(ν(t−σ)Δ)Lσ(σ)dσ. Signed *extra* kinetic loss relative to the identical initial state's heat evolution,

    N(s,t)=E(s)−E(t)−Rℓ(s)
          = −<a,b>−||b||²/2
          = ∫_s^t Σ[1−exp(−2ν|k|²(t−σ))]T_k(σ)dσ.

This exact causal relation is stronger than comparing only instantaneous normalized G. Additional loss occurs only if negative cross interference exceeds the positive recent energy square. The same endpoint expansion with derivatives explains later enstrophy and D; signs may differ.

For fixed anchor s and a evolving by heat, b(s)=0,
    d(||b||²/2)/dt+ν||∇b||² = −<a,Lσ>,
    N(s,t)=ν∫_s^t (||∇b||²+2<∇a,∇b>)dσ.

The newly generated gradients give a nonnegative difference term but its cross term has no fixed sign. Never count them both and actual dissipation again.

### Uniform signed causal loss clock at shrinking lag
Reuse the exact nonincreasing normalized-history Fubini estimate in commit 379bd31760078d40067967bde5f128619afc7407. Let h(t)>0 nonincreasing, h≤h0, s(t)=max(0,t−h(t)); use elapsed ℓ=t−s(t), denominator h(t) even for early short windows. Since both actual loss and heat forecast are nonnegative:
    N(s,t)_+/h(t) ≤ 2ν A_h Z(t),
    (−N(s,t))_+/h(t) ≤ 2ν Z(s(t)).
Thus
    ∫ N_+/h dt ≤ E0,
    ∫ (−N)_+/h dt ≤ E0+2ν h0 Z0.
The second uses the earlier endpoint pushforward lemma; early s=0 lasts ≤h0. This applies through arbitrarily many overlapping record windows, including adaptive lag. Both estimates merely bound opposite parts of the SAME actual-minus-heat discrepancy; no extra reserve is granted. Neither pays raw J_B unless an appropriate independent coupling inequality is proved.

## 2. Composite spectral/geometric stock on high enstrophy

Retain S_B=Z⁻²∫(|L|²−λZ|ω|²)_+, w=(-Δ−Z/E)u, h_Bdens=L·w−ν|w|², H_B=∫_B h_Bdens. Its exact earlier square implies

    A_B=(H_B)_+²/Z³ ≤ Z(S_B+2λ)²/(16ν²)
                     ≤ Z S_B²/(8ν²)+λ² Z/(2ν²).

One can actually absorb the weighted spectral-transfer term at sufficiently fixed long τ: choose τ with C(ντ)^−1/4 E0^1/2≤ν/4, and set L*=E0/(eντ). For Z≥L*, D_fast≥ν Z, so D_fast−Tτ≥3νZ/4, without assuming monotonicity of the evolution. The nonnegative independent product

    Fτ=Rτ S_B²/(6ν³)

then satisfies on this set

    Fτ' + A_B ≤ (Rτ S_B/(3ν³)) S_B' + λ² Z/(2ν²).

This proves a precise signed spectral absorption of the weighted transfer, not the desired inequality Fτ'+A_B≤CZ. The geometric recharge term Rτ S_B S_B' remains unbounded in total. Large-lag constants can be poor; τ=.4 in numerical readout is diagnostic, not asserted to satisfy the analytic absorption choice. Do not equate the above with the previous F_B=E S_B²/(16ν³) as separate payments or add both sinks without a partition. This is an alternative composite ledger and an exact demonstration of which recharge still needs control.

## 3. Recent impulse — link with actual geometry; signed interference cannot be discarded

On actual B at endpoint t, write L=L_a+L_b=a×ω+b×ω with SAME actual ω (the heat reference is not independently assigned vorticity). Then

    S_B = Z⁻²∫_B [|L_a|²−λZr²] + Z⁻²∫_B|L_b|²
            + 2Z⁻²∫_B L_a·L_b,
    H_B = ∫_B L_a·w + ∫_B L_b·w − ν∫_B |w|².

Threshold allocated once. First and cross terms signed. Material T=D_t−νΔ:
    T a = u·∇a, T b=−∇p−u·∇a  (fixed heat anchor).
For moving anchor s(t), these respectively gain +s' exp(ν(t−s)Δ)Lσ(s) and its negative, by differentiating the actual mild solution with h'=1−s'. Thus T L_a=(T a)×ω+a×Sω−2ν∑∂a×∂ω and analogous T L_b. The signed cross satisfies T(2L_a·L_b)=2L_b·T L_a+2L_a·T L_b−4ν∇L_a:∇L_b. Summing these three stock components recovers the prior Qχ exactly: anchor and relative-advection transfers cancel, and moving B terms telescope because χ vanishes at its boundary. No artificial independent source due to recreating the historical/recent partition.

## 4. Two rigorously bounded time sectors inside high S_B

Classical full-space Sobolev interpolation yields
    ∫|u×ω|² ≤ ||u||₆² ||ω||₃² ≤ C Z^(3/2)(D/ν)^(1/2),
hence A_B≤C D/ν³ and P≤D/2+Cν^−3 Z³ by Young.
For ANY fixed L0>0, apply the latter to the truncated enstrophy min(Z,L0), not to a presumed single connected interval:
    1/2∫_{Z≤L0} D dt ≤ min(Z0,L0)+Cν^−3 L0²∫Z.
The chain rule holds a.e. including plateau Z=L0. Therefore raw B action on {Z≤L0} is uniformly finite regardless of how often the solution leaves and returns. This requires neither S_B nor q small.

For fixed lag h0 (or monotone adaptive lag on the high-record set where the same heat bound holds), heat smoothing gives ||a||∞²≤C E0/(ν h0)^(3/2) for elapsed h0; during the initial short window ||a||∞≤||u0||∞. At all Z above a data-dependent fixed L1 with 2||a||∞²≤λ Z,
    S_B≤2||b×ω||²/Z² ≤ C Z_b √(D/ν)/Z^(3/2),
where Z_b=||curl b||²/2. First inequality follows from |u×ω|²≤2|a×ω|²+2|b×ω|², so it bounds the ENTIRE historical and interference contribution without another dissipation payment. Thus high S_B requires actual recent vortical response. For fixed h0 or monotone adaptive lag, Z_b≤2Z(t)+2Z(s(t)) and the earlier window bound gives ∫Z_b≤4∫Z+2h0Z0.

If the actual independently measurable spectral-recent product W_b=Z_b D/(ν Z²)≤K1, then on that time set
    ∫ A_B ≤ Cν^−2 K1∫Z_b + λ²/(2ν²)∫Z,
uniform for arbitrarily many reactivations. This is a genuine bounded subregion of S_B>K, not an assumption that all high-stock times have bounded W_b. The remaining large-W_b contribution is open; the numerical sample W_b increases from 49.21 to 103.78, and the simple historical sup-amplitude threshold is NOT satisfied at these N192 endpoints. Use exact signed split on those, not the sufficient cutoff. Prior record-weighted palinstrophy controls ∫ D/Z² on records, not ∫ Z_b² D/Z², so it doesn't itself close the remaining product.

## 5. Spectral normalized variance and physical local point energy

Set μ=Z/E, normalized spectral mean, σ²=D/(2νE)−μ². Exact μ'=P/E−2νσ². High spectral variance stock X=Σ (|k|²−μ)_+² e_k/E satisfies
    X' = Σ (|k|²−μ)_+² T_k/E
         − 2ν Σ (|k|²−μ)_+³ e_k/E
         − 2μ' Σ (|k|²−μ)_+ e_k/E.
No moving-boundary mass creation since the squared multiplier is zero at cutoff. Viscous term is nonpositive, drift favorable when μ grows. This shows explicit generation and paid higher-gradient feedback; source is weighted, unbounded-frequency, and not controlled by fixed-lag transfer alone. At N192 X and T still increase while S_B begins discharging; do not identify spectral stock with geometric stock.

Physical point energy e=|u|²/2 obeys
    ∂t e+∇·[(e+p)u−ν∇e]=−ν|∇u|².
For moving material region pressure work and diffusion across its boundary are the only transport besides true local loss. For present q-sector B with regular interface:
    d/dt ∫_B e = −ν∫_B|∇u|² + ∫_∂B (ν∂_n e−p u·n)
                                 + ∫_∂B e D_tχ/|∇χ|.
The last is selector reclassification, not energy created physically. For a smoothed selector W(q), same exact law is ∂t∫We=∫W(−u·∇p+νΔe−ν|∇u|²)+∫e W' D_tq. Telescoping between A/B restores original E' identically.

One independent bounded local kinetic-energy storage is Lθ=∫(e−θZ)_+≤E, 0<θ<λ/2; E_B≤(1−2θ/λ)^−1 Lθ because B implies e>λ Z/2. In smooth chain-rule form
    Lθ' = −ν∫_{e>θZ}|∇u|² −∫_{e>θZ}u·∇p
           −θ H |{e>θZ}| −ν∫_{e=θZ}|∇e|.
This is a local energy account, not point-energy evaluated at one stationary grid point. Threshold movement is favorable on rising enstrophy; pressure flux has no a priori sign. Through degenerate levels use convex truncation distributional defect. By clipped-speed Sobolev, on B,
    ||1_B u||₆² ≤ C||∇(|u|−√(λZ)/2)_+||₂²
in R³ (mean-free periodic: add the clip L²² term, itself controlled by total Z through Poincaré). The clipping gradient is charged only on the high-kinetic-energy tail, and its time integral is bounded by original energy. This gives another precise physical bound S_B≤ C ||∇clip||² √(D/ν)/Z^(3/2) (same periodic addition). Large local-gradient/palinstrophy product remains the obstacle; simply knowing finite total energy does not bound it.

## 6. Honest obstructions and scope

A high local S_B does not by itself force spectral energy renewal. Exact unforced periodic shear u=A0 exp(−νt)sin(x2)e1 has q=4sin²(x2), for λ=1 S_B constant positive, yet w=0 and L is a gradient, no intermode transfer, H_B=0. This is not a counterexample to regularity or to a joint positive-renewal statement. Reversing all velocity signs at an admissible initial field leaves instantaneous energy spectrum and S_B unchanged but flips nonlinear energy-transfer signs; viscosity is unchanged. This demonstrates that spectra alone omit phase information, not that time evolution can be reversed at positive ν.

Fixed-energy concentration families u_a(x)=a^(3/2)u(ax) on R³ have E fixed, Z_a=a² Z, q_a=a q, S_B,a/a→||L||²/Z². For an admissible rapidly decaying datum with P>0 as in earlier concentration work, ∫_{q>λ/a}L·w→P (q=0 gives L=0), so H_B,a=a^(9/2)(P+o(1))−O(νa^4), A_B,a/Z_a grows like a. But |Tτ|/Z_a is bounded for every fixed τ, and Rτ≤E0. Thus a universal instantaneous payoff of high-stock action by bounded fixed-lag spectral transfer and E0 alone cannot hold for these families. It does not rule out a cumulative bound depending on the complete fixed initial datum or the same-flow phase evolution. These are admissible initial fields, not independent invented tensors, not a singularity candidate.

## 7. Native N192 evidence (no new simulation)
 
Use three SHA-verified existing native anchors t=2.0,2.4,2.8. heat_audit.py computes exact Fourier moments and T_k on the old K=63 spectrum (N=192>3K, so the quadratic product has no alias into active cubic pairing), plus actual endpoint vs heat reference and signed Duhamel norm expansion. stock_split.py samples actual endpoint mask on padded ≥254 grids. All float64, not continuum error certificates. No new time integration, no estimate beyond the eligible gate.

Heat-delay windows:
- 2→2.4: actual energy loss .0064527961, heat .0055366752, extra .0009161209 (+16.5464%).
- 2.4→2.8: actual .0081495962, heat .0068563825, extra .0012932136 (+18.8615%).
- 2→2.8: actual .0146023923, heat .0107533644, extra .0038490279 (+35.7937%). At endpoint actual palinstrophy-dissipation D=2.21624797, heat D=.28218883, ratio 7.854; cross for D −.41926442, recent square +2.35332356. At same endpoint energy cross −.11224797 and impulse square +.10839894, yielding the *small signed difference*, not an independent extra energy reserve.

At τ=.4, Rτ increases .00553668→.00685638→.00839652; Tτ .00377436→.00546381→.00693803, D_fast .00096874→.00175997→.00307592, so Rτ' positive throughout the three full tangent snapshots. High variance X=197.11→379.79→782.07; its viscosity debit increases 505.61→972.80→3002.62; its signed source also rises 819.79→1695.83→4297.50. Energy in |k|≥16 is ~0.043% of E at t2 and ~0.190% at t2.8, while those modes contribute ~40.3% and ~59.5% of enstrophy dissipation D. These are physical redistributions within one finite trajectory; no proof of eventual dominance or monotonicity.

Signed B endpoint split from equal lag .4 (pad254):
| end t | S_B | historical excess | recent square | interference | H_B historical | H_B recent | H_B viscosity |
|---:|---:|---:|---:|---:|---:|---:|---:|
|2.4|.0168302|+.0075168|+.0091262|+.0001871|+.553581|−.135247|−.097419|
|2.8|.0243097|−.0022568|+.0115484|+.0150182|+.354236|+.103472|−.205606|

Pad288 on same 2.4→2.8 endpoints gives S_B=.02430827, historical −.00227756, recent square +.01154734, interference +.01503848; H historical .354519, recent +.104342, viscosity −.205467. Thus recent response that earlier *reduced* signed B production is now *feeding* it, even while the viscous debit doubles and the separately calculated S_B' is negative at 2.8. A significant part of stock is signed interference, not energy of recent velocity alone. The impulse spectral product W_b (unconditional calculation, not satisfying the historical sufficiency cutoff on these states) rises 49.2124→103.7843; exact source/cross mechanism still needs a uniform cumulative estimate.

All archived source checkpoint hashes in heat_audit.json. The two independent calculations reproduce original E,Z,P,D, and exact endpoint cross identities to FP residual order 1e−15. Spatially resolved *DNS* beyond t2.8 is still pending N256, and comparing numerical fields to their exact heat evolution is not a separate simulation or proof of arbitrary-data feedback.

## 8. Open obligation (no renamed theorem)
 
We have actual closed kinetic-energy/transfer clocks, signed causal extra-loss clock, exact high-enstrophy weighted spectral absorption in the composite, bounded time regions inside B, and exact phase-sensitive stock split. There is NO derived universal upper bound for raw B action on all high-stock/high-recent-product times. Need prove that the *joint signed* recent/old interference, pressure geometry and viscous gradient generation bound the positive cumulative weighted recharge; the reflected finite-window heat loss alone, energy spectrum alone, or point-energy snapshots cannot do that. Keep every paid dissipation reserve only once. No global regularity claim. 

### Native local-energy follow-up (same B subset, no new trajectory)

Local_energy.py independently reconstructs pressure gradient via the full Bernoulli projection ∇(p+e) and subtracts ∇e, plus ∇u and q material terms. At pad254, the sharp sampled B region has:

| t | B volume fraction | E_B | mean e in B | local physical viscous dissipation ν∫_B|∇u|² |
|---:|---:|---:|---:|---:|
|2.0|.01046234|.02682650|2.564|.000577442|
|2.4|.00923375|.02744720|2.972|.000800109|
|2.8|.00689410|.02291567|3.324|.000991083|

E_B itself falls after t2.4 but its *density* rises because the gate volume shrinks; per-volume physical kinetic loss increases. This is exactly why one must distinguish magnitude in points, moving volume, and budget. On the common ε=.05 smoothed q boundary, material energy derivative splits as:

| t | pressure work | viscous diffusion | true dissipation (subtract) | moving-gate reclassification | dE_B/dt |
|---:|---:|---:|---:|---:|---:|
|2.0|+.00424174|−.00017192|.00054873|+.00490769|+.00842878|
|2.4|+.00084256|−.00059860|.00075300|−.00596330|−.00647234|
|2.8|−.00018906|−.00075005|.00093729|−.01568655|−.01756295|

Sign of the **energy** boundary term is negative at t2.8 while the earlier signed *h-ledger* boundary term was positive. That is not contradictory: they are different densities on the same selector. Global pressure and viscous diffusion integrates vanish at FP tolerance; global dissipation equals 2νZ. No independent negative reserve added. Numerical boundary terms are smoothed spatial quadrature on stored states, not proof of sharp-interface or future sign.

At t2.8 pad288 sharp E_B=.02290086, physical diss_B=.000991496, whole energy defect 5.6e−17. ε=.05 gives pressure work −.00015325, diffusive flux −.00075028, dissipation .00093617, gate reclassification −.01947685, derivative −.02131655. All four smoothed widths give negative total derivative at pad288, but the pressure-work sign alone is width-sensitive (positive at ε=.2). Thus the signed net energy discharge is more stable than any isolated pressure sign. This is a quadrature check of the same field, not independent spatial DNS refinement.
