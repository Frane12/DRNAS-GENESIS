# Final common ledger: slack allocation, genuine unweighted near-energy sector and rigorous record brackets
26 Dec 2026. **No new physical stock.** Preserve existing Q_J, Ω_J, Φ_J and 3/4 D3. New results: rigorously allocated slack on a structural sector, unweighted source upper on a particular actual near-energy sector, and exact continuum-record bracketing theorems with explicit limitations. Full unweighted joint regularity criterion remains OPEN. All in original continuum R³ smooth NS setting of e71cf4f… with fixed datum and viscosity, unless numerical periodic branch specified.

## 1. DOKAZANO: exhaust the same exact common source balance and slack
E=||u||²/2,Z=||∇u||²,A=||Δu||²,B=||∇Δu||²,M running max Z,X=M/Z0,m=A/Z,c=Z/(2E),Δ=m−c≥0,V=B/A−m≥0. C_N=G_A/A−P/Z,D=C_N−νV, P=⟨Lu,N⟩, G_A=⟨L²u,N⟩, N=−𝓟(u·∇u). Existing one shared cost:
 B/A−c=V+Δ=J_E/A+S_sl,
 J_E=AV+ZΔ², S_sl=cΔ/m≥0.
 Original gate Q_J=2E0²A/(MEZ0) captures ALL active records, Φ_J=log_+(Q_J/κ), Ω_J={Q_J>κ}, 0<κ<1. Exact signed unweighted law
 Φ_J(t)+log X(t)+2ν∫Ω_J [J_E/A+S_sl]=Φ_J0+2∫Ω_J G_A/A.
 Weighted 1/X version established in e71cf4f…, including all Stieltjes endpoints. There is NO extra D3 debit. 
 The actual common net rate can also be written
 G_A/A−ν(B/A−c)=D+P/Z−νΔ =D+Z′/(2Z)+νc.
 If active growing record and D≥0 this rate strictly positive. In particular S_sl=m γ(1−γ)≤m/4 where γ=c/m∈(0,1]; active record P/Z≥ν m, so slack alone cannot automatically pay entire positive P term, much less both positive sources. Even whole existing common viscous ledger leaves positive rate when D and Z′ positive. This is exact local limitation, not assertion about signed future compensation. On active record times ∫Z′/Z=dlog M; complete gate has off-record phases and exact clipped endpoints, don't declare all time positive. Also νS_sl≤νc=−E′/(2E); its unweighted time integral is bounded by half log(E0/E(t)), not controlled uniformly by ∫Z unless E bounded below (not assumed). 

### Structural new slack-only allocation on actual source sector
Let γ=c/m, v=V/m, S_sl=mγ(1−γ). Consider fresh **source-only** time selector inside Ω_J where γ≥β>0 fixed and V≤b S_sl for fixed b>0. Then Δ≤S_sl/β and v≤bγ(1−γ)≤b/4. Use prior real covariance bound |C_N|≤K(ZA)^1/4 √V [1+(1+v)^1/4] and actual P/Z bound ≤K(ZA)^1/4√Δ, K=C6^{3/2}. Thus
 |G_A/A|≤K_{β,b}(ZA)^1/4√S_sl
 ≤εν S_sl + K_{β,b}²/(4εν)√(ZA),
 K_{β,b}=K[√b(1+(1+b/4)^1/4)+β^−1/2], 0<ε<1.
weighted √(ZA)/X=M0√(Za), integrable by existing ν/E0∫Z and νM0∫a. Therefore on this actual time sector the nonlinear source can use only ε of actual slack and a finite weighted remainder, retaining FULL νJ_E/A and (1−ε)νS_sl. On complement use original joint upper proof only ONCE, not overlapping both estimates. No new stock or artificial mask derivative. Without demonstrated sector membership no source payment asserted, and unweighted √ZA not known integrable. 
 Explicit actual source-only alternative on any gate G_A/A≤θνS_sl covers it with original full J_E/A, but no universal coverage; structural gate above makes this non-tautological. Preserve signed original residual on uncovered complement.

## 2. NEW DOKAZANO: selective UNWEIGHTED upper of exact joint source, no new functional
Use prior invariants z=Z/M∈(0,1], H=ν⁴A/(M²Z), v=BZ/A²−1=V/m, δ=Δ/m=1−c/m, τ′=M²/ν³. Actual global moment estimates from full NS:
 |C_N|/τ′ ≤ K H^{3/4}√z √v[1+(1+v)^1/4],
 |P/Z|/τ′ ≤ K H^{3/4}√z√δ.
Second follows |P/Z|≤K(ZA)^1/4√Δ from original energy cancellation; actual H,z as defined. Both include generation of all full modes, no forced loss of χ.
 
Fix positive data-dependent constants z_*>0,L_H,L_v,L_δ finite. On actual measurable source-only submask of Ω_J satisfying
 z≥z_*, H≤L_H/X, v≤L_v/√X, δ≤L_δ/√X,
 the joint exact source G_A/A=C_N+P/Z has
 |G_A/A| ≤ τ′ K L_H^{3/4}[√L_v(1+(1+L_v)^1/4)+√L_δ] √z/X
 ≤ τ′ C(L,z_*) z/X.
 The last coefficient uses √z≤z/√z_* and X≥1. Existing invariant clock Dclk=∫ X^-1 z(1+H)dτ≤1+(13/9)E0Z0/ν⁴. Hence **unweighted absolute ∫ |G_A/A| dt on this actual sector uniformly finite**, not merely 1/X weighted. Full J_E/A and slack retained here. On all active growing records z=1; this is a genuine sufficient near-energy/spectral-width regime. Alternative on z=1: H≤L/X,v≤L/√X and actual |P/Z|≤Lνm also suffices without δ upper. Do not double-pay overlapping sectors.
 
This is a new bounded source share from actual dimensionless variables already present. Remaining signed term is G_A/A on Ω_J outside that selector, not renamed. No theorem that arbitrary history eventually enters it or all large records lie there. In particular active records have H≥ν⁴/(2E0 M)=H_low0/X. Lower δ≥√H/K² on record (previous exact source). If H≤L_H/X and v≤L_v/√X and γ≥β, then V≤const S_sl by lower δ, but upper δ≤L_δ/√X is separate, not implied. On records H upper even yields γ=c/m≥ν⁴/(2 E0 L_H M0), so β can be chosen data-dependent if nonempty. 
 Physical energy inverse moment gap η=m Eπ[1/λ]−1≥0 (enstrophy probability π=λ|û|²/Z, finite E), exact η=Eπ[(λ−m)²/(mλ)], δ=η/(1+η). Positive variance v=Eπ[(λ−m)²]/m² does not bound η universally: small spectral tail near λ=0 may dominate inverse moment. Thus cannot infer upper δ from v without actual low-frequency control. In a spectrum supported λ≥αm, η≤v/α, but unrestricted R³ arbitrary low modes, no such support assumed. No open relation promoted to proof.
 
 The full original exact Q_J identity from §1, with only proven share removed to known bounded source and all still-fresh signed source retained, remains the intended path. CORE actual finite-time counterfamilies (dd457dde..., cead072...) can also make unweighted ∫Ω_J G_A/A arbitrarily large under fixed E0,ν,T horizon across DIFFERENT initial fields: Q_J0≈1, log M diverges across the family, exact identity requires growing contrast; dimensionless E0Z0/ν⁴ varies, so no contradiction to data-dependent bounds or weighted theorem. No fixed-data infinite path established.

## 3. DOKAZANO continuum record envelope, all genuine intersample peaks (conditional on certified inputs)
For true smooth R³ NS, exact Z′=2P−2νA and previous explicit |P|≤C_P Z^.75 A^.75, C_P⁴≤64/243. Maximize over A≥0: setting A^.25=3C_P Z^.75/(4ν), 
 Z′≤(27 C_P⁴/(128ν³)) Z³≤ Z³/(18ν³).
 On interval [t_i,t_{i+1}], with *certified* continuum sample upper Z_i^+ and duration d,
 Z(s)^{-2}≥Z_i^+^{-2}−(s−t_i)/(9ν³).
 If denominator positive on full interval, max ≤[Z_i^+^{-2}−d/(9ν³)]^{-1/2}. If nonpositive, rule gives NO finite upper peak, not proof of such peak. Never assume maxima at endpoints.
 Also derivative (1/Z)′≥−Z/(18ν³); exact E′=−νZ gives
 1/Z(s)≥1/Z_i^+−(E_i^+−E_{i+1}^-)/(18ν⁴),
 with certified continuum energy enclosures. If RHS positive, its reciprocal bounds every intermediate point. Again absent or nonpositive endpoint certificate means unavailable. 
 If rigorous actual A(t) enclosure yields ∫_I A≤L_A, use ((Z^{1/4})′≤(C_P/2)A^{3/4}) and Hölder:
 max_I Z≤[(Z_i^+)^{1/4}+(C_P/2)d^{1/4} L_A^{3/4}]^4.
 No inferred uniform accumulated A. 
 If |Z′|≤L_I certified on entire interval, two-sided cone gives max ≤(Z_i^++Z_{i+1}^++L_I d)/2 when endpoint-compatible (safe loose upper also holds by averaging cones). If |Z″|≤K_I certified, max ≤max(Z_i^+,Z_{i+1}^+)+K_I d²/8 by linear interpolation error. These are exact continuous envelopes, not numerical interpolated values; use best positive valid upper. Their constants require actual continuum interval verification (a posteriori strong existence and derivative enclosures for this solution), not sampled max derivative.
 
 Extreme normalized periodic numerical path ν=10^-8,Z≈4590 at latest anchor: even plugging these indicative values into R³ time bound gives allowable d<9ν³/Z²≈4.27e−31, while accepted numerical step O(10^-5). This illustrates why crude continuum estimate cannot certify this extreme interval. Periodic domain also needs its own correct Sobolev constant; do not apply R³ inequality as a torus certificate. 
 Exact finite-band continuous Galerkin ODE (periodic normalized volume): if spectrum |k|≤Kmax and n modes, E≤E0, then ||∇u||∞≤(2E0 Σ_{|k|≤Kmax}|k|²)^1/2=:L_K, Z≤2E0 Kmax², |Z′|≤2(L_K+ν Kmax²)Z. Thus from exact or rigorously enclosed Galerkin sample endpoint values, intermediate peaks bounded by min forward/backward exponential cones and 2E0Kmax². Finite Galerkin ODE is not RK4 samples and not R³ continuum, bounds depend on Kmax and no uniform convergence claimed. When mesh is adaptively refined, exact common-field embedding must be verified; genuine jumps/errors accounted, not reset. No current whole historical rigorous Galerkin step error certificate for extreme native path. 
 
## 4. Certified masks and discrete record distinction
- Exact accepted-step maximum of a **numerically computed trajectory** is a discrete record. Archived sparse native records may omit accepted steps; if original solver tracked complete accepted-step M_segment before archived handoff, that metadata establishes its own numerical discrete record, NOT true continuum M. A replay whose terminal field agrees within roundoff but hashes differ does not make missing interior data byte-identical.
- Even complete floating point discrete series is not automatically lower bound of the exact continuum M; certified sample lower/upper errors are required. If true samples are enclosed, max sampled lower values M_low is valid lower bound, max of all valid interval peak envelopes M_high is upper bound. Without valid continuum interval bound M_high may be infinite/unknown. 
- If E∈[E_l,E_u],A∈[A_l,A_u],M∈[M_low,M_high] with positive denominators, Q_J∈[2E0² A_l/(Z0 E_u M_high),2E0² A_u/(Z0 E_l M_low)]. Gate definitely active if lower>κ, definitely inactive if upper≤κ, ELSE undecided. In particular using numerical sampled M lower only gives conditional Q upper at the actual numerical states, not true gate certification. 
- In exact continuum Q_J clamp all record Stieltjes support active, so coefficient 1+Φ exact. In sampled procedure use 1_Ω+Φ and verify each record jump condition; segment initial Φ(a)/X(a), not 0 unless t=0. For certified interval bounds of actual Φ and X endpoints, nonnegative Stieltjes ∫_I Φ dX/X² lies between infΦ_I and supΦ_I times 1/X(a)−1/X(b), sign preserved; use conservative endpoint brackets for this monotone increment. No need know intermediate order or number of visits. Uncertain gate source integrals must use enclosure including zero and all possible signed values. No invented linear interpolants, no assertion dt/2 validates actual time peaks. 
- Full continuum signed integral requires verified interval source and field estimates plus quadrature; record envelope alone is not certification of pressure or J_E. The analytic weighted theorem is independent of such computation.

## 5. NEMESIS actual missing history (numerical)
Original extreme initial E0=50.005008,Z0=1348.250064 from verified Fourier source, initial A0=19306.250256. Actual raw lineage 75 unique saved Z rows through .06765, 1062 accepted steps. Critical missing .0384→.045 original step624→677, 53 accepted steps, 52 interior missing. Replay run51947862891 SUCCESS: same original N96 .0384 input zero-padded to N128, original step/CFL profile, final step677 at .045. H¹ coefficient diff9.5334e−15, homogeneous H² relative4.2764e−16, original Z2043.28377343118 vs replay2043.2837734311797, replay discrete M=terminal Z. Byte hash differs, missing interior reliable numerical replay, not recovered native bit identity. Later five exact primary artifacts 51947980171 5/5 success with each actual splice hash and per-segment numerical discrete M metadata. Combined chosen source route 1647 accepted steps to .08595, 174 unique actual saved Z rows; past missing interval remains conditional in strict original discrete history. Actual new independent dt/2 and dt/4 from same .0384 admitted 51948345977 (explicit .000075/.0000375 max dt controls, same original CFL and gates, compare .045 actual H² and max time), protocol f4a656e3f032393f0e858b21f713d041be634daf. Archived full known native lineage e03a742f29528a502820a866b00f755f0c8aacfa. Selected 174 saved Z strictly increasing, E0=50.005008→E(.08595)=50.005006031615416 loss1.96838458e−6, relative3.93637e−8; sparse ν∫Z gap2.54e−10 not validated quadrature, five exact solver accumulated energy clock discrepancies max1.89e−14. No repeat baseline, no claim of true continuum maximum. Dense unrelated axial witness 51944571079 primary 2247 rows/2246 steps to .5615, |H¹| coeff mismatch≤1.57e−15; integrated C_N .52087802852079, νV .00200168064801, net .518876347872779 vs exact endpoint .518876350808865, gap−2.93609e−9. This is ~42100× smaller gap than 17-field sparse trapezoid, separate history not extreme. dt/2 lane pending. Extreme latest controls 51944809417 still running; no claims until actual outcome.
 
CORE audit 90471f19… and structural slack addendum bfc94a86… verify envelope and source gates. No new stock, same Q_J law, genuine selectively unweighted sector proved; full unweighted common source and original R_rem remain OPEN. ¾D3 untouched.