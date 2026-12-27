# Joint energy-centered viscous feedback: exact two-channel law, weighted cost and adverse 3D witness
26 Dec 2026. **Exact signed cancellations and actual adverse smooth NS configurations. Unweighted cumulative regularity closure remains OPEN.** Same unforced 3D R³ NS trajectory, smooth solenoidal sufficiently regular datum, ν>0. All moment calculus on smooth prefixes; finite energy and known invariant weighted clocks from previous notes. Original ¾D3 untouched. Distinguish true physical quadratic gradient costs, normalized spectral moments, and actual cubic D3. No new spendable independent dissipation.

## 1. DOKAZANO: centered spectral orthogonal cancellation
Let L=−Δ, E=||u||²/2, Z=||∇u||², A=||Δu||², B=||∇Δu||², N=−𝓟(u·∇u), n=∇N, w=∇u, m=A/Z, q=Lu−m u, r=∇q. P=⟨w,n⟩, C_N=⟨r,n⟩/A, V=||r||²/A=B/A−A/Z, D=C_N−νV, m′=2mD. A′/A=2D+Z′/Z. ⟨r,w⟩=0. 
 Let dπ(k)=|k|²|û(k)|² dk/Z be the true normalized enstrophy spectral measure. λ=|k|², m=Eπλ, σ²=Eπ(λ−m)², κ_j=Eπ(λ−m)^j, σ²=mV. On nondegenerate r define k_skew=κ3/σ²=m_r−m, m_r=⟨r,Lr⟩/||r||². Orthogonal Gram decomposition
 s=(L−m)r−σ²w−k_skew r,
 ⟨s,w⟩=⟨s,r⟩=0, ||s||²=Z(κ4−σ⁴−κ3²/σ²)≥0.
Indeed (L−m)r=(L−m)^2w, its w component σ², r component κ3/σ². Thus actual shifted production
 U=⟨r,(L−m)n⟩/A = V P/Z + k_skew C_N + ⟨s,n⟩/A.
Insert prior exact V′=2U−2νm_r V−(A′/A)V. All common P/Z terms cancel because A′/A=2C_N+2P/Z−2ν(m+V). Exact result
 **V′=2(k_skew−V)D+2⟨s,n⟩/A**.
This is shared joint nonlinear/viscous law, not monotonicity. Equivalent σ²′=2m k_skew D+2m⟨s,n⟩/A = k_skew m′+2⟨s,n⟩/Z. If r=0, use undivided variance law G²′=2⟨r,(L−m)n⟩−2ν||∇r||² instead of dividing by σ². 
 Further signed orthogonal remainder n_perp=n−(P/Z)w−(⟨r,n⟩/||r||²)r, gives
 ⟨s,n⟩=⟨s,n_perp⟩, ||n_perp||²=||n||²(1−χ²)−P²/Z ≥0.
 Hence **χ²≤1−P²/(Z||n||²)** and |⟨s,n⟩|≤||s||√[||n||²(1−χ²)−P²/Z]. This keeps actual spectral shape and energy-production direction; not a new random-angle estimate. On active record P≥νA, prior ||n||²≤2 C6³ Z^{1/2}A^{3/2}[1+√(1+v)], v=BZ/A²−1, implies χ²≤1−√H_inv/[2 C6³(1+√(1+v))]. Genuine conditional gap at record, may vanish when H small or v large; no compulsory angle loss.
 If spectrum has exactly two radii λ1,λ2 at a time, s=0 and variance σ²=(m−λ1)(λ2−m), k_skew−V=λ1λ2/m−m. Thus D>0 feeds or diminishes V according to whether m is below or above √(λ1 λ2). Actual NS generates new modes, so cannot impose continued two-shell support. For fixed spectral shape gate k_skew−V≠0, direct integration D=V′/[2(k_skew−V)]−⟨s,n⟩/[A(k_skew−V)] requires exact varying coefficient/endpoint terms and actual transitions; neither sign nor uniform upper known. 

## 2. DOKAZANO: energy-centered variance, mean separation and exact full two-channel law
Define c=Z/(2E), Δ=m−c≥0 (spectral Cauchy Z²≤2EA), q_E=(L−c)u. Orthogonality ⟨q_E,u⟩=0 and true nonlinear energy cancellation ⟨N,u⟩=0 give
 W_E=||q_E||²=A−Z²/(2E)=ZΔ, P=⟨N,q_E⟩.
 c′=c(Z′/Z+2νc)=2c(P/Z−νΔ), Δ′=2mD−c′. The true energy-centered velocity gradient r_E=∇q_E=r+Δw. Orthogonality yields
 **J_E=||r_E||²=A V+ZΔ².**
Actual q_E equation q_{E,t}=(L−c)(N−νLu)−c′u. Hence
 W_E′=2⟨N,(L−c)q_E⟩−2νJ_E
 because center term vanishes by ⟨q_E,u⟩=0. Joint source is exactly ⟨N,(L−c)q_E⟩=G_A−2cP=A C_N+(m−2c)P, where G_A=⟨L²u,N⟩. So W_E′=2AD+2(m−2c)P−2νZΔ². This is an exact signed energy-centered *quadratic* variance equation, not an additional D3 debit. 
 The derivative of the TOTAL GRADIENT cost J_E does not have the same normalization cancellation: 
 r_{E,t}=(L−c)n−νLr_E−c′w,
 **J_E′=2⟨r_E,(L−c)n⟩−2ν||∇r_E||²−2c′ ZΔ**,
 since ⟨r_E,w⟩=ZΔ. 
 Equivalently letting C4=||L²u||² and G_B=⟨L³u,N⟩, J_E=B−2cA+c²Z:
 J_E′=B′−2cA′+c²Z′−2c′(A−cZ)
      =2(G_B−2cG_A+c²P)−2ν(C4−2cB+c²A)−2c′ ZΔ.
 G_B uses full N Leray pressure projection, B′=2G_B−2νC4.
 
### Exact requested joint cancellation
Compute from separate channels without estimates:
 (AV)′=A′V+A V′=2⟨r,(L−m)n⟩−2ν||∇r||² from raw centered variance (common normalizer cancels). Also
 (ZΔ²)′=Z′Δ²+2ZΔ(m′−c′)=Z′Δ²+4AΔD−2ZΔ c′.
 In the direct J_E derivative use r_E=r+Δw, (L−c)n=(L−m)n+Δn:
 ⟨r_E,(L−c)n⟩=⟨r,(L−m)n⟩+2Δ⟨r,n⟩+Δ²P
 since ⟨w,(L−m)n⟩=⟨r,n⟩.
 ||∇r_E||²=||∇r||²+2Δ⟨r,Lw⟩+Δ²||∇w||²
 =||∇r||²+2Δ A V+Δ²A.
 Hence direct shared cross-production 4Δ A C_N and shared cross-viscosity −4νΔ A V combine EXACTLY into 4AΔ D. Remaining Δ² nonlinear/viscous pair gives Δ² Z′. Therefore 
 **J_E′=(AV)′+4AΔD+Z′Δ²−2ZΔ c′
       =(AV)′+4AΔD+Z′Δ(m−3c)−4ν ZΔ c².**
No term vanished due to ignoring the center; same exact dynamics. For D>0, 4AΔD positive (mean separation creation); however at growing records if m<3c, the signed Z′Δ(m−3c) negative and −4νZΔ c² also negative. Other first-channel terms signed. This directly permits compensation OR simultaneous weakening. The cross contribution had not been an independently available positive/negative debit; it belongs to true total gradient cost. 
 Optional normalized joint law J_E/A=V+Δ²/m:
 (J_E/A)′=2(k_skew−V+m−c²/m)D+2⟨s,n⟩/A−2(Δ/m)c′
 where nondegenerate skew from §1; undecidable sign. Likewise W_E/A=1−c/m, exact derivative (c/m)[2D−Z′/Z−2νc]. These normalized derivatives cannot be treated as true physical viscosity squared without corresponding source/center terms.

## 3. DOKAZANO: necessary record cost and NEW finite weighted energy-mean separation closure
At active record Z=M, P≥νA. Sobolev and interpolation ||N||≤K6 Z^{3/4}A^{1/4}, K6=C6^{3/2}, explicit C6≤2/√3. P=⟨N,q_E⟩ and ||q_E||²=ZΔ imply
 Δ/m ≥ ν²√A/(K6² Z^{3/2})=√H_inv/K6².
Thus νJ_E/A=ν[V+Δ²/m]≥νV+ (M²/ν³)H_inv²/K6⁴ at active record. With dτ=M²ν^-3 dt and dlog M≤2C_P H_inv^{3/4}dτ on records, on any fixed H_inv≥δ>0 band the cumulative normalized mean-separation cost is at least δ^{5/4}/(2 C_P K6⁴) times log-record growth there. Exact lower cost across arbitrary count of record intervals, no mandatory upper H exit, and no new ¾D3 debit. It can diverge under compatible scalar clocks; it's a necessary lower price not a finite upper price.
 
Let X=M/M0, fixed 0<κ<1, c0=Z0/(2E0), Ω_c={c>κ c0}, Φ_c=log_+(c/(κ c0)). Every active record belongs to Ω_c because c≥M0/(2E0)=c0. Exact clamp on c′/(2c)=P/Z−νΔ:
 Φ_c′+2ν1_{Ω_c}Δ=2 1_{Ω_c}P/Z.
Weight by 1/X and integrate including actual endpoints:
 Φ_c(t)/X(t)+∫Φ_c dX/X² +2ν∫Ω_c Δ/X=Φ_c(0)+2∫Ω_c (P/Z)/X.
Use exact energy cancellation and q_E above, 
 |P/Z|≤K6(ZA)^{1/4}√Δ≤ε νΔ+K6²/(4εν)√(ZA), 0<ε<1.
 Since ∫√(ZA)/X=M0∫√(Za)≤M0√(∫Z∫a)<∞ by established clocks, this gives 
 Φ_c(t)/X+∫Φ_c dX/X²+2(1−ε)ν∫Ω_c Δ/X≤Φ_c0+(K6² M0/(2εν))√(∫Z ∫a).
No sign requirements on c′ or P. Uniform over any number of visits through the same actual history; endpoints nonnegative. This is a genuine weighted upper bound on the mean-separation normalized cost, broader than record-only. Combine with previous all-record Ω={Q_rec>κ} weighted ∫Ω νV/X (ca4887b…) and Δ²/m≤Δ:
 **sup_t ∫_{Ω∩Ω_c} ν J_E/(A X) dt<∞.**
In particular all growing record times covered, regardless of reactivations. This is the upper estimate of actual single J_E via its two orthogonal components, not two independent physical debit accounts; ¾D3 unchanged. No claim cost over entire complement or unweighted price. Extra 1/X on log record remains noncoercive. The exact physical D3 master and unweighted selected C_N upper still OPEN. 

## 4. CORE exact adverse actual NS field with both channels falling and D increasing
Periodic solenoidal full 3D 2D3C u=(0,sin x,sin y−ε sin x cos y), ε=2, ν=1/100. Use volume means for this numerical-periodic convention; both pressure projection and generated modes exact. 
 E=1,Z=3,A=5,B=9,C4=17,m=5/3,c=3/2,Δ=1/6,V=2/15,C_N=2/15,D=33/250=.132.
 P=1/2,G_A=3/2,G_B=7/2. Then Z′=9/10, A′=141/50, B′=2G_B−2νC4=333/50, m′=11/25,c′=99/200,Δ′=−11/200, V′=−77/625. Therefore
 **(AV)′=−6/25, (ZΔ²)′=−3/100, J_E′=−27/100** while active record Z′>0 and net D>0.
 Stronger requested sign D′>0: exact nonlinear jets from periodic passive scalar. At t0 u_y=sin x, u_y′=−ν sin x, w=sin y−ε sin x cos y. w_t=a0 sin y+a1 sin x cos y+a2 cos2x sin y, a0=−ν−ε/2,a1=−1+2νε,a2=ε/2. w_tt has coefficients on original two scalar modes b0=−1/2+ν²+2νε, b1=4ν+3ε/4−4ν²ε; all other generated modes orthogonal to w in moment second derivatives, NOT dropped from ||w_t||². From exact derivatives, Z″=2259/2500, A″=21867/2500, D′=(1/2)[A″/A−(A′/A)²−Z″/Z+(Z′/Z)²]=38127/62500=.610032>0. CORE independently got same from exact P′=12/25,G_A′=111/25,C_N′=761/1250. Thus **both actual physical gradient channels decline while Z, D and D′ are positive**; normalized channels also decline. 
 The initial enstrophy measure masses 1/3 at λ1=1 and 2/3 at λ2=2, σ²=2/9, κ3=−2/27; k_skew=−1/3, k−V=−7/15. At exactly two shells s=0, V′=2(k−V)D=−77/625. Later N generates new modes, so no claimed invariant 2-shell dynamics. Strict signs persist for some interval in same actual smooth periodic NS history. Prior rigorous solenoidal compact R³ localization controls moments and true time derivatives including N_t, preserving strict signs on a short actual finite-energy R³ interval (CORE 5542f0fe…). No claim they persist indefinitely or actual singularity. This is actual counterexample to a universal sign/instantaneous compensatory requirement, not proof against delayed cumulative compensation. 

## 5. NEMESIS actual extreme pair of channel signs and source scope
Current verified extreme N384 common anchor .08595 (paired H² discrepancy1.3960694e−14, tail≈3.16875e−8; artifact17910836917), full compact rotational χ check 51945648024 success. Archive 94eae2f76c4d58f0b178871c57441991550d6d78. N224 reference full f² agreement tensor-divergence/rotational to roundoff. At N384 .08595 full χ=.55759555484, C_N=22.37886977, νV=3.3568406e−6, D=22.37886641, V=335.6840566, V′=16640.95007, m_r=1177.57469, skew995.869719, shifted U19683.72382. Energy-centered c45.89773975, Δ135.80722865, c′1053.091094, Δ′7079.611333; AV=2.799834083e8, ZΔ²=8.466044609e7, J_E=3.646438544e8. Both derivatives positive (AV)′=3.283513094e10, gap′=1.076914763e10, total J_E′=4.360427857e10. N224 earlier both positive (7.21853e9 and2.10557e9), J_E=.7778353e8. ν J_E grows .777835→3.646439, but net still positive. Algebraically reconstructed direct moment derivative agrees to ~2e−6 abs on 4.36e10, not an independent direct P3/D4 since reconstructed from shifted U/rLr. This is a sampled numerical trajectory, no universal conclusion; contrast with actual adverse exact family above. 
 Actual next common control 51944809417 on same checkpoint N384 dt/2 vs N384 primary and N448 independent spatial, all running; monitor both channels separately and jointly without calling changing resolution physical turn. 
 CORE independent audits 4d36b8ae… and 5542f0fe… verified skew, orthogonal cancellation, energy-centered law, weighted cost, actual adverse signs with D′>0. Companion exact rational checks reproduce these finite quantities, no continuum regularity inference. 
Final status: exact joint two-channel evolution, necessary lower record cost, and weighted upper energy-centered cost on an actual record-covering mask are proved. Unweighted signed cumulative net of one fixed NS trajectory still not controlled by existing finite-energy clocks; both improving and weakening instantaneous channels physically possible. Original ¾D3 unchanged. No mandatory delayed compensation or global regularity claim.