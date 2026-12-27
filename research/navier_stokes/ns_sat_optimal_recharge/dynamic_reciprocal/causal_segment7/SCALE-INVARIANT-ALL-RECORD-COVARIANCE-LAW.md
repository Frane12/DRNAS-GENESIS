# Scale-invariant cumulative record law and one-sided all-record storage
26 Dec 2026. **Exact invariant identities, explicit moment constants, and an unconditional record lower-cost identity. Global smoothness remains OPEN.** Same unforced 3D incompressible R³ NS trajectory, ν>0, smooth solenoidal H^s datum (sufficient regularity, e.g. smooth rapidly decaying), one fixed history. Original ¾D3 is not used in any new argument. Distinguish E=||u||₂²/2, Z=||ω||₂²=||∇u||₂², A=||Δu||₂², B=||∇Δu||₂², M=max previously attained Z, a=A/M². Original S=S_net≥Y=∫|u|³/3. Nonzero flow on smooth prefixes; zero solution trivial. All constants/limits are on smooth prefixes t<T*, no assumed extension. 

## 1. DOKAZANO: dimensional and exact scale invariance
With length L and time T units, u L/T, ν L²/T, E L⁵/T², Z and M L³/T², A L/T², B L^-1/T². Thus H_inv=ν⁴A/(M²Z)=ν⁴ a/Z is dimensionless.
Unify the two exact full NS similarities by α,β>0:
 u'(t',x')=α u(αβ t',β x'), p'=α²p(αβ t',βx'), ν'=αν/β.
All three NS terms scale α²β and full Poisson −Δ'p'=tr((∇'u')²) exact; div u'=0. Time correspondence t=αβ t', x=βx'. Both amplitude-time (α=λ,β=1,ν'=λν) and standard fixed-ν spatial-time (α=β=λ) are special cases. Changing data or ν is not a physical restart of one fluid.
Scaling at corresponding times:
|quantity|factor|
|---|---|
|E,E0|α²β⁻³|
|Z,M,Z0|α²β⁻¹|
|A|α²β|
|B|α²β³|
|P=⟨u·∇u,Δu⟩|α³|
|G_A=−⟨Δu,Δ(u·∇u)⟩|α³β²|
|a=A/M²|α⁻²β³|
|ν⁴a|α²β⁻¹|
|H_inv=ν⁴ a/Z|1|
|S,Y,current pair and covariantly pulled-back memory stocks|α³β⁻³|
|D3 and actual source rates for S|α⁴β⁻²|
|C_N=G_A/A−P/Z, νV (V=B/A−A/Z), M′/M|αβ|
Consequently H_inv invariant under both; E0 M/ν⁴, Z/M, M/M0, BZ/A²−1 also invariant. Integrals ∫C_N dt, ∫νVdt, ∫dlog M, with identical dimensionless selectors on corresponding histories, all invariant. The original h=a/Z alone is not invariant under amplitude-time scaling; fractional gate coefficients matter too.

## 2. DOKAZANO: elementary explicit record bounds and invariant finite clocks
A self-contained sufficient (nonsharp) Sobolev constant C6=2/√3 on R³, ||f||₆≤C6||∇f||₂, scalar/vector/tensor. For smooth compact scalar g≥0, g(x)≤(1/2)∫_R |∂_i g| across each axis (total variation from and back to 0). Multiplying these three inequalities to power 1/2 and integrating, the product of functions on complementary coordinate planes is bounded by the product of their L² norms via repeated Cauchy–Schwarz. This gives
 ∫ |g|^{3/2} ≤ 2^{-3/2} ∏_i ||∂_i g||₁^{1/2},
 ||g||_{3/2} ≤ (1/2)∏||∂_i g||₁^{1/3}.
Use g=|f|⁴, ||∂_i g||₁≤4||f||₆³||∂_i f||₂; cancel ||f||₆³ and use geometric-arithmetic mean on squared norms to obtain C6. Extend by density; tensor |f| chain derivative not larger than Frobenius derivative. Sharp classical Sobolev constant is smaller, but none needed.
Vortex stretching P=∫ωᵀ S_strain ω, S_strain=sym∇u trace free. Largest eigenvalue in absolute value ≤√(2/3)|S_strain| by zero trace and Cauchy in remaining eigenvalues. ||S_strain||₂²=Z/2 by div u integration by parts. Interpolate ||ω||₄²≤||ω||₂^{1/2}||ω||₆^{3/2}≤C6^{3/2} Z^{1/4} A^{3/4}. Thus
 |P|≤ C_P Z^{3/4} A^{3/4}, C_P=C6^{3/2}/√3, C_P⁴≤64/243.
 Z′=2P−2νA. On active records M′>0 and Z=M, P≥νA. Hence ν⁴ A/Z³≤C_P⁴. Fourier Cauchy Z²≤2EA gives H_inv≥ν⁴ Z/(2EM²). Combined on active growing records:
 **ν⁴/(2E0 M) ≤ H_inv ≤64/243.**
No upper H_inv for nonrecord times inferred. If using the sharp C6=2^{2/3}/(√3π^{2/3}), the upper improves to 16/(243π⁴), not required here.
 Exact kinetic energy E′=−νZ gives invariant finite clock C_E(t)=(ν/E0)∫₀ᵗ Z≤1. For a=A/M²,
 ∫Z′/M²=Z(t)/M(t)²−1/Z0+2∫ Z M^−3 dM ≥−1/Z0,
 |P|/M²≤C_P Z^{1/4} a^{3/4}.
Young (3/4 ε a + 1/4 C_P⁴ ε^-3 Z) with ε=2ν/3 yields
 C_a(t)=ν Z0∫₀ᵗ a≤1+(27C_P⁴/16)(Z0/ν³)∫Z ≤1+(4/9)(E0 Z0/ν⁴).
Both C_E,C_a are invariant under BOTH similarities, as is dimensionless E0 Z0/ν⁴. No assertion unweighted ∫A or ∫M finite. Actual physical kinetic loss is E0 C_E, scaling like E, not invariant in joules; its fraction is. W/D3 are not newly spent physical dissipation.

## 3. DOKAZANO: one-sided invariant logarithmic record telescope capturing ALL records
Exact moment laws Z′=2P−2νA, A′=2G_A−2νB from full NS. In global A law pressure inner product zero by solenoidal Δu, transport u·∇Δu term cancels, other signed contractions remain. Fourier Cauchy A²≤ZB implies V=B/A−A/Z≥0. M locally AC nondecreasing. Exact
 (log H_inv)′=2C_N−2νV−2M′/M, C_N=G_A/A−P/Z.
The fixed band and clipped identity from 0ecb4795… now in invariant H_inv: for fixed 0<c<C, F(ℓ)=clamp(ℓ,log c,log C), ℓ=log H_inv,
 ∫_{c<H_inv<C} C_N =ν∫band V+∫band dlog M+(F(ℓ(t))−F(ℓ0))/2.
All entries/exits and self-reactivations included; endpoint ≤log(C/c)/2. A one-sided upper clamp at log(C_P⁴), with true growing record support H_inv≤C_P⁴, captures every dlog M but its lower endpoint may tend to −∞; on record endpoints Cauchy recovers at least half the log-record cost. We can do better without restricting endpoints:
Define **Q_rec=(2E0 M/ν⁴)H_inv=2E0 A/(M Z)**. It is invariant and Q_rec≥(E0/E)Z/M≥Z/M. On EVERY growing record Z=M, Q_rec≥1. For any fixed 0<κ<1 define Ω_κ={Q_rec>κ}, Φ=log_+(Q_rec/κ). The strict gap κ<1 means all of dlog M supported in Ω_κ regardless of equality elsewhere. Exact (log Q_rec)′=2C_N−2νV−M′/M. Use AC clamp chain rule including level-set derivative zero a.e.:
 **Φ(t)+2ν∫₀ᵗ 1_Ω V ds+log(M(t)/M0)
   =Φ(0)+2∫₀ᵗ 1_Ω C_N ds.**
This is an exact one-sided global record law on every smooth prefix (not just endpoints Z=M), invariant under both similarities and independent of count or elapsed length of episodes. Ω is a scalar measurable selector on the actual field, no artificial reset, no differentiation of an unrelated mask; all record growth explicitly included. If sup upper signed ∫Ω C_N finite from available physical budgets, then log M and M bounded directly, E controls L², standard H¹ local lifespan and unique continuation extend across any finite T*. No need to consume ¾D3 or substitute any unrelated critical remainder; this offers an exact alternate criterion. A possible singularity necessarily has divergent selected signed contrast. Necessary lower price alone does NOT prove that infinite growth actually cannot occur. 
 Exact one-sided lower bound ∫Ω C_N≥(1/2)log(M/M0)+ν∫Ω V−Φ(0)/2; invariance of all terms shown above. Conservative lower price is NOT an extra lower physical D3 budget.

## 4. DOKAZANO: exact common nonlinear covariance; partial invariant upper estimate
Keep full Leray nonlinearity N=−𝓟(u·∇u), no independent pressure approximation. P=⟨−Δu,N⟩ and G_A=⟨Δ²u,N⟩ using solenoidality and integration by parts. For q=−Δu−(A/Z)u, exact
 C_N=(1/A)⟨∇N,∇q⟩,
 ||∇q||₂²=B−A²/Z=A V.
This retains the shared signed nonlinear moment before taking absolute values. In particular vanishes when variance is zero; on nonzero R³ L² flow exact zero variance would require Fourier support on measure-zero sphere, no quantitative gap implied. A large P or G_A alone determines neither sign of C_N. 
 L² Leray contraction commutes with ∇, and product rule in full equations gives
 ||∇N||₂≤||∇u||₄²+||u||₆||D²u||₃
 ≤C6^{3/2}( Z^{1/4}A^{3/4}+Z^{1/2} A^{1/4} B^{1/4}).
Plancherel exact equality of full tensor Hessian/Laplacian norms and third derivative/∇Δu in L², tensor Sobolev and interpolation. Therefore
 |C_N|≤C6^{3/2}(ZA)^{1/4}[1+(BZ/A²)^{1/4}]√V.
This improves the structural representation over unrelated absolute bounds on G_A/A and P/Z. It directly ties nonlinear contrast to variance of the SAME common spectrum; does not force adverse contrast to vanish or be negative when variance is large.

Use dimensionless variables x=Z/M∈(0,1], H=H_inv, v=BZ/A²−1≥0, W=Hv and invariant time measure dτ=(M²/ν³)dt. Then νVdt=W dτ and exact projection estimate
 |ν³ C_N/M²| ≤ C6^{3/2} H^{3/4} √x √v [1+(1+v)^{1/4}].
Write C=C6^{3/2}, (1+v)^{1/4}≤1+v^{1/4}. With W=Hv this ≤ 2C H^{1/4}√x √W+C√x W^{3/4}.
For any ε>0, Young gives ≤ ε W+(2C²/ε) H^{1/2}x+(27C⁴/(32ε³))x². Absorb ε within the very same normalized variance in the one-sided record identity (no D3). For 0<ε<1,
 Φ(t)+log(M/M0)+2(1−ε)∫Ω W dτ
 ≤ Φ(0)+ (4C²/ε)∫Ω H^{1/2}x dτ + (27C⁴/(16ε³))∫Ω x² dτ.
This is a genuine partial upper estimate from actual equations and covariance; remaining dimensionless exposure terms are **NOT** known finite. The known dimensionless clock controls ∫ (M0/M)x(1+H)dτ (see §5), not these exposures. At active records x=1; bounded H alone cannot control ∫dτ. Thus no claim that this upper proves the needed uniform signed contrast or creates a new physical damping debit.

## 5. DOKAZANO: covariant normalization for Osgood gate and mask accounting
The raw numerical expressions Z+a and L√h/(1+h) from fixed chosen units were not dimensionally covariant under both similarities with the same bare coefficients. Correct way: use data/viscosity units
 length ℓ0=ν²/Z0, speed U0=Z0/ν, time t0=ν³/Z0², energy unit ν⁴/Z0, stock unit S_unit=ν³.
These transform respectively β^-1, α, (αβ)^-1, α²β^-3, α³β^-3. Dimensionless hats:
 t̂=t/t0, x̂=x/ℓ0,û=u/U0, ν̂=1,
 Ê=E Z0/ν⁴, Ẑ=Z/Z0, M̂=M/Z0, Â=ν⁴ A/Z0³, â=ν⁴ a/Z0, Ŝ=S/ν³.
Then H_inv=â/Ẑ; Ê0 and all hats invariant, full normalized NS exact. Finite invariant clock
 ∫(Ẑ+â)d t̂ = (Z0/ν³)∫(Z+ν⁴ a)dt 
 = (E0 Z0/ν⁴) C_E+C_a
 =∫ (Z0/M) x(1+H)dτ.
Set actual physical Osgood coefficient g_cov=(Z0/ν³)(Z+ν⁴ a). Its time integral is invariant, g_cov has correct rate dimension; old bare Z+a is only used in fixed numerical units with its original dimensional constants and not declared universal covariant law. 
 In normalized NS, original joint received scalar and fresh full-h Hessian upper bounds proven in f9f06f3… read
 Ĵ_joint≤√(ẐÂ)[|b|C_s n_s Ŝ^{2/3}+C_v n_v^{2/3}Ŝ^{1/3}].
Here b=2(c0/3)(κ_matrix+1) dimensionless; C_s,C_v fixed dimensionless Sobolev/profile constants, n_s,n_v actual active counts. Define Ŝ_*=S_*/ν³ fixed dimensionless, L̂=M̂(|b|C_s n_s Ŝ^{2/3}+C_v n_v^{2/3}Ŝ^{1/3})/(Ŝ+Ŝ_*). For any fixed admissible Osgood log product Ψ(x), normalize ratio x=Ŝ/Ŝ_*. Then
 L_eff=L̂/(C Ψ), actual bound ratio =L_eff √H_inv/(1+H_inv).
Same exact thresholds: all H_inv if L_eff≤2; else outside H_±=((L_eff±√(L_eff²−4))/2)². This is genuinely invariant IF active mask/kernel profiles and S definitions are pulled back covariantly. Physical RHS selected ≤C g_cov (S+S_*)Ψ(S/S_*). Osgood proof and all ¾D3 reserve then transform unchanged. Do NOT infer old numerical mask coverage by plugging H_inv into old raw L with no coefficient changes.
 
### Exact mask covariance prescription and actual profile checks
Transport any existing frozen mask natively by pullback: pair positions x=β x′,y=β y′, time t=αβ t′; Fourier k′=β k; velocity threshold multiplied α and gradient threshold αβ. Scalar mask m'(t',x',y',k')=m(t,x,y,k) has identical value on corresponding arguments, including fractional shares and tagged domains. Thus owner recursion λ_i+θ_next=θ_old, sum=1 preserved pointwise. With physical kernels and actual stocks pulled back, internal identical-density cancellations and signed unequal-density jumps scale with respective true rate, not deleted. Source-only masking introduces no new ∂t/Δ boundary. Any actual moving historical mask term transforms with D₂′=αβ D₂, ν′Δ_X′=αβ νΔ_X, including genuine diffusion and time jumps. 
 - Actual pair memory min separation s and current ρ scale β^-1, M_p=s^-3 scales β³; β_memory=M_pρ³−1 invariant; log-history ratio and directions n invariant. Dyadic radii r_j′=r_j/β; fixed R0,r0 physical lengths transport likewise. Q_Z=M/Z0 invariant, R_*=r0 Q_Z^-7/2 scales as radius; microscopic ζ_j, ψ_j built from r_j/R_*, log(R_j/s) invariant under pullback.
 - For actual scalar receiving kernel K_j'=β³ K_j(βy') in R³, mass m_j invariant, Π_K profiles K′=βK, Λ′=βΛ, r_j k unchanged; T_mid similarity as convolution preserves uniform L³/L^{3/2} operator norms. Counts of active dyadic shells unchanged if actual transported masks and radius grids carried; no universal absolute count bound as M̂ grows.
 - Full-h K dimensionless geometry fixed, Dh scales α, relative/common gradients B_i,m_i scale αβ, hence bare P_H,N_H,Q (spectral gradient contractions) scale α³β²; exact eigenspaces and sign projections preserved. Multiplying ν and pair radial kernel/integration yields physical source rate α⁴β⁻². Previously paid Q/2, P_H fractions then scale together, no new reserve. The spectral selection N_H≤P_H/2+τ_j g_j has g_j grad² scale α²β², so actual speed threshold τ_j must scale α; e.g. dimensionless coefficients computed with τ_j=U0 τ̂_j. Compare τ_j on actual original owner, not independently changing it.
 - Example actual formulas of adaptation and new selectors, when evaluated in *hats* and then mapped back, give dimensionally covariant version. Let G_phys=Z+ν⁴a, B_j=U0 G_phys (1+S/S_*)η_j. Microscopic/adaptive mixed radius formula Rν_hat=(Ẑ+â)/(ẐÂ)^¾ maps to Rν_phys=U0 G_phys/(ZA)^¾∝β^-1. Actual scalar d_ad_hat²=(Ẑ+â)/(ẐÂ) maps to d_ad_phys²=Z0 G_phys/(ZA)∝β^-2; fixed record floor expressed in ℓ0 units. C_j=min(r_j^-1/2√E,||u||₃) scales α/β. Then normalized one-endpoint thresholds from b6ebf49… map to L_G=[B_j/(C_j(ZA)^{1/3})]^{3/2}∝α and T_G=min(EZ r_j^-3/B_j,(YZ r_j^-3/B_j)^{1/2})∝α (η exponents may differ between low/high). Costs pre-ν scale α³/β and rate α⁴/β² as required. R_pair, Wcrit and other profile thresholds must use corresponding length and speed units, or actual transported original numerical thresholds. Changing old bare numeric profiles to these normalized formulas is a new normalized instance of the same analytical proof, NOT a retrospective new allocation of old results. Never add transported and recomputed owner receipts.
 - Actual old complete analytic manifest includes symbolic profile choices, some partial numerical owner not fully recovered. Hence one can prove exact pullback for ALL actual frozen masks in general and explicitly check the listed formulas, but cannot claim every historically serialized bare threshold already has a covariant normalization or actual complete numeric matching owner. Missing definitions are not fabricated. 
Normalizing the whole analysis once at ν̂=Ẑ0=1 is an authorized mathematical representation, preserves exact physical equations and sign. It does NOT prove number of active shells bounded or that log M̂ can be replaced by log Ŝ. The old count estimates in normalized variables n_s,n_v≤C(1+log M̂) unchanged; existing scalar clocks still do not supply that link.

## 6. CORE adversarial consistency obstruction (not a constructed NS solution)
On final strip choose m=(T−t)^−α₀, 1/2<α₀<1, Z=M=m,A=h0 m³, B=(1+δ)A²/Z with fixed δ>0, h0>0 sufficiently small consistent with explicit P bound. E′=−νZ remains positive with sufficient E0. Set P=νA+Z′/2, G_A=νB+A′/2. Then both exact scalar moment ODEs, spectral inequality strict, fixed H_inv=ν⁴h0, finite invariant clocks, Q_rec=2E0 h0 m→∞, all growing records eventually in Ω. C_N=νV+M′/M exactly and diverges cumulatively. Standard moment upper P and G_A bounds are satisfied eventually since Z′/Z³→0 for α₀>1/2 and h0 small. Even new covariance bound can be met on final strip: normalized contrast H_inv δ+ν³ M′/M³→H_inv δ whereas bound C6^{3/2}H_inv^{3/4}√δ[1+(1+δ)^{1/4}], so for fixed δ>0 choose H_inv sufficiently small and final strip. Not actual NS field or full pressure history; cannot infer counterexample to global regularity. It demonstrates finite known clocks and both scalar moment laws including this covariance bound alone do not rule out divergent record price. Missing is genuine full-field nonlinear signed upper correlation for one fixed NS history. 
Strongest target from new all-record law: uniform upper prefix on actual ∫Ω C_N, directly yielding continuation; original Osgood R_Os (including U_actual_unmatched) remains a separate sufficient route, not exchanged for a claimed solved lemma. CORE independent audit verified explicit constants and Q clamp (287923aa8324c1a253a347848e1b362f821ac331), and separately verified the exact common covariance, explicit Young constants, and scalar-model consistency with the strengthened estimate. Companion exact integer checks test covariance scaling and weighted spectral variance only; they do not prove global regularity. No universal preokret, no imposed exit, no D3 double-count.