# Unified weighted energy-centered record closure — one joint mask and explicit constants
26 Dec 2026. **Closed actual common weighted source and normalized gradient cost on one shared all-record gate.** Unweighted G_A/A and full regularity remain OPEN. Continue 789463c… and ca4887b…; no new use of ¾D3. Full unforced smooth 3D R³ NS on compact smooth prefixes of ONE fixed history. ν>0, smooth sufficiently Sobolev regular solenoidal datum. E=||u||²/2, Z=||∇u||², A=||Δu||², B=||∇Δu||², M=max_{s≤t}Z(s), M0=Z0, a=A/M². Use nonzero flow; if zero, trivial. All constants independent of t, recurrence count, or resolution. E>0,Z>0,A>0 on the nonzero part of the actual solution. 

## 1. DOKAZANO: one exact joint invariant logarithmic law from original NS
L=−Δ, N=−𝓟(u·∇u)=𝓟(u×ω), P=⟨Lu,N⟩, G_A=⟨L²u,N⟩. Full Leray, not approximate pressure. Smooth global integrations by parts give
 E′=−νZ, Z′=2P−2νA, A′=2G_A−2νB.
 c=Z/(2E), m=A/Z, Δ=m−c≥0 by Z²≤2EA. V=B/A−m≥0 by A²≤ZB. Actual signed contrast C_N=G_A/A−P/Z; D=C_N−νV, m′=2mD. Exact c′/(2c)=P/Z−νΔ. 
 Previous Q_rec=2E0 A/(M Z)≥Z/M. Put c0=Z0/(2E0), X=M/M0 and define the ONE joint variable
 **Q_J=Q_rec·c/c0=2E0²A/(M E Z0)**.
Both full NS similarities u'(t',x')=αu(αβt',βx'), ν'=αν/β preserve Q_J and X (E scale α²β⁻³, A α²β, M,Z0 α²β⁻¹). On Z=M (all active records), Q_rec≥1 and c/c0≥M/M0≥1, so Q_J≥1. Stronger Q_J≥X at record; no assumption on off-record excursions. 
 Differentiate exact log:
 **(log Q_J)′=A′/A−E′/E−M′/M
 =2G_A/A−2ν(B/A−c)−M′/M
 =2(C_N+P/Z)−2ν(V+Δ)−M′/M.**
All signs and coefficients sourced from exact original energy/moment laws. The same shared P/Z appears once in C_N and cancels in joint input, leaving G_A/A (not new arbitrary source). (B/A−c=V+Δ) nonnegative. It is not identical to actual J_E/A below. No separate critical dissipation is used.

## 2. DOKAZANO: actual energy-centered cost and exact slack
q_E=(L−c)u, r_E=∇q_E, r=∇(Lu−m u), w=∇u. Then r_E=r+Δw, ⟨r,w⟩=0, ||r||²=AV and ||w||²=Z. Thus the original actual gradient cost
 J_E=||r_E||²=AV+ZΔ², J_E/A=V+Δ²/m.
Because 0≤Δ≤m (c≥0), **J_E/A≤B/A−c** and the exact nonnegative difference
 (B/A−c)−J_E/A=Δ−Δ²/m=cΔ/m≥0.
For nonzero finite-energy R³ field strictness follows from c>0 and strict Cauchy excluding one Fourier sphere; no uniform gap asserted. Hence
 ν(B/A−c)=ν J_E/A +ν cΔ/m.
This is exact decomposition of ONE normalized joint cost; keep both physical cost and slack in same ledger. If bounding whole expression, do not claim two independent reserves or add slack again. No change to unnormalized original cubic D3 allocation. Previous true J_E′ equation and adverse counterexamples unchanged.

## 3. DOKAZANO: same single mask all record visits, exact weighted endpoints
Fix 0<κ<1 dimensionless, Ω_J={Q_J>κ}, Φ=log_+(Q_J/κ). M is nondecreasing locally AC on smooth strips, dM supported on actual records Z=M. Since records have Q_J≥1>κ, ALL dlog M supported in interior Ω_J, independent of how often the solution leaves/reenters. E,Z,A positive smooth on nonzero strips; Φ AC and derivative 1_{Q_J>κ}(log Q_J)′ a.e. Equality level handled by AC scalar derivative zero a.e; no spurious discontinuous mask stock differentiation.
 Thus exact for every smooth prefix (true signed G_A/A retained):
 Φ(t)+2ν∫₀ᵗ1_ΩJ(V+Δ) ds+log X(t)=Φ(0)+2∫₀ᵗ1_ΩJ G_A/A ds.
 Integrate ONCE for all visits, not individual episode absolute values. All entrances/exits at fixed threshold contribute only chain-rule endpoint; incomplete first/last interval retained by Φ. μ record plateau allowed and carries dM=0.
 
 Multiply the differential identity by actual positive 1/X and integrate with product rule:
 **Φ(t)/X(t)+∫₀ᵗ Φ dX/X²+(1−1/X(t))
       +2ν∫ΩJ(V+Δ)/X = Φ(0)+2∫ΩJ G_A/(A X).**
Here X(0)=1 and ∫dlog X/X=1−1/X(t) exact. Every left term nonnegative; all genuine moving record terms retained. This is the single joint gate, not intersection of two independent variance/mean gates and not a sum of two different dissipation accounts. Replacing V+Δ by J_E/A+cΔ/m gives exactly same identity with 2ν∫ actual J_E/(AX) and slack included. No bound on number of episodes or M assumed.

## 4. DOKAZANO: explicit uniform weighted signed AND absolute source closure 
Use established elementary R³ C6≤2/√3, K=C6^{3/2}. Previous exact covariance with full centered n=∇N,r=∇q yields (6fea347b… and ca4887b…):
 x=Z/M∈(0,1], H=ν⁴ A/(M²Z), v=BZ/A²−1, W=Hv, dτ=M²ν^-3 dt,
 |C_N|/(dτ/dt)≤K H^{3/4}√x√v[1+(1+v)^{1/4}]
 ≤ ε W+(2K²/ε) H^{1/2} x+(27K⁴/(32ε³))x²   (any ε>0).
This follows from actual covariance C_N=⟨n,r⟩/A and L² Leray contraction, not assuming angle decay. Keep actual signs in §3 and apply this upper only on its common mask (pointwise valid everywhere).
 Energy cancellation gives P=⟨N,q_E⟩ and ||q_E||²=ZΔ, ||N||≤K Z^{3/4}A^{1/4}. Therefore 
 |P/Z| ≤ K (ZA)^{1/4}√Δ ≤ ε νΔ+(K²/(4εν))√(ZA)
 = ε νΔ+(K²/(4ε))(dτ/dt) x√H.
Combine EXACT shared nonlinear source G_A/A=C_N+P/Z and pointwise bounds once:
 |G_A/A| ≤ ε ν(V+Δ)+(dτ/dt)[(9K²/(4ε)) x√H+(27K⁴/(32ε³))x²].
No prior integral of a signed-only primitive restricted to a new mask; these are global instantaneous estimates, actual joint source in §3 unchanged. 
 Invariant finite clock from 6fea347b, valid for one fixed datum:
 C_E=(ν/E0)∫Z≤1,
 C_a=ν M0∫a≤1+(4/9)ℰ0, ℰ0=E0Z0/ν⁴.
 Define `D_clk(t)=∫₀ᵗ X^-1 x(1+H)dτ = (Z0/ν³)∫(Z+ν⁴a)dt`.
 Hence **D_clk≤D_*=1+(13/9)ℰ0**. Since √H≤(1+H)/2 and x≤1, integrate the actual joint upper bound on same ΩJ:
 ∫ΩJ |G_A/A|/X≤ε L_J+R_ε,
 L_J=ν∫ΩJ (V+Δ)/X,
 R_ε=[9K²/(8ε)+27K⁴/(32ε³)] D_*.
 Substitution into signed weighted identity (not replacing signed source beforehand) gives
 Φ(t)/X+∫Φ dX/X²+(1−1/X)+2(1−ε)L_J≤Φ0+2R_ε.
 In particular L_J≤(Φ0/2+R_ε)/(1−ε) and
 **∫ΩJ |G_A/A|/X ≤ (R_ε+εΦ0/2)/(1−ε).**
 Choose ε=1/2 and K²=C6³≤8/(3√3), K⁴≤64/27. Then R_1/2≤(16+2√3)D_*. This yields concrete upper on every smooth prefix:
 **ν∫ΩJ J_E/(A X) ≤ L_J ≤ Φ0+2(16+2√3) D_*,
 ∫ΩJ |G_A/A|/X ≤ Φ0/2+2(16+2√3) D_*.**
 Includes all growing record episodes and possible extra common-gate time. Constants dimensionless, invariant under both similarities, only fixed E0,Z0,ν,A(0) (through Φ0), κ. This is uniform genuine weighted upper on actual COMMON nonlinear input and physical normalized two-channel gradient cost, without assuming bounded palinstrophy A or bounded number of episodes. V,Δ used together ONCE in exact joint balance and then bounded together, not spent as independent portions of ¾D3. Both actual J_E/A and true slack cΔ/m included. 
 
## 5. Scope, adversarial audit and unweighted gap
This weighted theorem has no counterexample within stated smooth-prefix NS assumptions because it follows exact identities and analytic bounds. Independent CORE audit a8f186422f10b412db8b2d60219f7c7fa9e97191 checks every clamp/upper coefficient and derives a second explicit absolute upper with Cauchy; no counterexample under theorem premises. It did NOT rerun the previous false positivity/monotonicity gate. 
 A growing unbounded X can coexist with bounded 1−1/X and Φ/X. Explicit compatible scalar moment model (NOT NS trajectory) Z=M=z=(T−t)^−α,1/2<α<1, A=h0 z³,B=(1+δ)A²/Z,E′=−νz,E>0 with small h0, both scalar moment laws by defining P,G_A from derivatives, strict variance. G_A/A=ν(1+δ)h0 z²+(3/2)z′/z. Dividing by X=z/M0 gives ν(1+δ)h0M0 z+(3/2)M0 z′/z², both integrable. Unweighted divergent. Q_J~const z² so Φ_J/X→0 and ∫Φ_J dX/X² finite. Known clocks and covariance upper can hold in this model after small H and terminal strip. This is not a genuine full nonlinear singular field. Previous actual R³ finite-history adverse family independently rules out uniform **unweighted energy/ν/time-only** constant over all initial data, but data-dependent bound for fixed history remains open. Neither finding contradicts the present weighted theorem.
 If actual selected signed ∫ΩJ G_A/A without X^-1 uniformly bounded, unweighted exact law directly gives bounded log M and H¹ continuation across finite T*. No such upper follows by dropping X^-1; that would be circular. Do not equate this weighted closure with global regularity. Original R_rem/U_actual_unmatched and ¾D3 preserved. 
 Numeric instructions: NEMESIS use actual E0,Z0 and actual continuous record if available (or explicit accepted discrete maximum lower bound, no anchor reset). Common Q_J mask with true source G_A/A=C_N+P/Z and cost B/A−c, compare actual inequality gap cΔ/m and signed integral with endpoint; numerical discrete vs continuum and quadrature differences labeled. Pending N384/N448 compact continuation 51944809417, no duplicated solver. Actual verified original extreme E0=50.005008, Z0=1348.250064 from initial four conjugate-mode pairs and two independent lineage traces (N96_from_N64_t012.json and N64_same_t012_half.json). A0=19306.250256 by exact original mode energies, Q_J0=2E0A0/Z0²≈1.06218589, κ=.5 gives Φ0≈.753476128. With ν=1e−8, explicit dimensionless estimate is large (≤3.791e38), not a precise predictor. On actual N224 .07305 Q_J≈7.586736 with sampled M, G_A/A=32.65392457,B/A−c=243.2080553,J_E/A=220.3416778, exact gap22.8663774. N384 .08595 Q_J≈13.478447 sampled, G_A/A=33.85101659,B/A−c=471.4912852,J_E/A=437.1870783,gap34.30420693. Historical complete accepted-step M not recovered through all older stages; sampled M lower yields Q_J upper, not guaranteed true Ω_J at arbitrary anchor. Numerical rates remain adverse positive and sample inequality holds; no cumulative claim from two anchors. Exact mathematical result independent of simulations.
 
## 6. Reproducibility
Companion exact rational checks cover algebra and coefficient factors; independent CORE audit verified joint gate and absolute upper. Standard Sobolev elementary proof, covariance bound and invariant clock derivations in 6fea347b…. No finite test proves continuum regularity. This is the unified weighted closure requested, with explicit open unweighted requirement and no added D3.