# Structural singularity compatibility and curvature feedback

25 Dec 2026. **Original abstract scalar witness excluded at the first R³ physical bound; repaired scalar witnesses survive arbitrary static GN constants; actual fitted singular law matches all initial moments but fails real later signed jets. Exact material H″ decomposition retains common pressure/deformation and viscosity commutators. More flexible scalar laws can match additional finite jets but remain nonphysical unless all NS dynamics verified.** No proof of global regularity, R_rem open, 3/4 D3 untouched.

## 1. First obstruction, then intentionally fix it

Earlier scalar compatibility trajectory ν=1,Z0=1,E0=32,Z=(1−t/4)^−1/2, E=32−8(1−sqrt(1−t/4)), H=Z³/16,D=A2=Z³/16,P=Z³/8. It fits energy and coarse differential inequality with coefficient 1, but is NOT compatible with sharp enough actual R³ static inequalities even at t0. Incompressibility: ∥S∥₂²=Z/2, tracefree symmetric S gives |ω·Sω|≤sqrt(2/3)|S||ω|². Sobolev via isoperimetric/coarea: for scalar g, ∥g∥_{3/2}≤[3(4π/3)^{1/3}]^-1∥∇g∥₁; applying to |ω|⁴ and Hölder yields ∥ω∥₆≤C6 ∥∇ω∥₂ with C6=4/[3(4π/3)^{1/3}]. Interpolate ∥ω∥₄²≤∥ω∥₂^{1/2}∥ω∥₆^{3/2}. Consequently
**P≤(4/sqrt(27π)) Z^{3/4} A2^{3/4} <(4/9) Z^{3/4} A2^{3/4}.**
Here A2=∥Δu∥²=∥∇ω∥². Thus original at t0 P≤1/18<D=1/16, H≤−1/144. This genuinely excludes that chosen scalar witness for finite-energy R³; it is not an exclusion of all scalar laws or a global proof.

Repair deliberately: for any positive admissible static constant C*, choose small a>0 with 2a^{1/4}ν^{3/4}<C*, fix E0>0,ν>0, Z0≥ν/(a E0), and set 
Z(t)=Z0(1−4a Z0² t)^−1/2, H=aZ³, D=aZ³, P=2aZ³,A2=D/ν,
E=E0−[ν/(2aZ0)](1−sqrt(1−4aZ0² t)).
The energy debit ≤E0/2; E Z=(E0−ν/(2aZ0)) Z+ν/(2a) increasing, so A2≥Z²/(2E) holds. The static production ratio P/(Z^{3/4}A2^{3/4})=2a^{1/4}ν^{3/4} is below ANY prescribed positive constant by taking a small enough. Abstract local step time ∼Z^-2 summable along dyadic records, weighted palinstrophy finite. This repaired scalar trajectory still does not determine an actual 3D field. Example ν=1,E0=32,a=1/65536,Z0=2048: E_min16, T*=1/256; P ratio1/8, passes even sharp Sobolev estimate. Thus no bound of this static type alone excludes finite-time divergence in the scalar model. A sharper initial constant is useful but not the missing full dynamics.

## 2. Stronger attack: fit all initial moment values to an ACTUAL 3D field

Exact periodic CORE compressing seed abc=(0,−1,1,−1), h=1,ν=1/46750, volume mean normalization:
E0=91/32=2.84375, Z0=121/16=7.5625, P0=1/4, D0=1/4000, H0=999/4000.
Fit a=H0/Z0³=127872/221445125≈.0005774432831, d=D0/Z0³. Prescribe scalar H=a Z³,D=d Z³,P=(a+d) Z³ and exact E evolution. ALL initial moment values match actual full unforced solenoidal field (not arbitrary free scalar jets); E debit before its proposed singularity ν/(2aZ0)≈.00244914, within its actual E0, proposed T*=Z0/(4H0)≈7.57007. The scalar P,D ratio-like snapshot constraints pass because actual initial field satisfies its admissible inequalities and ratios remain fixed under model; E Z increases because debit<E0. This is an intentionally favorable assumed singular law, not the actual field evolution. Periodic volume-normalized values cannot be plugged into arbitrary R³ Sobolev constants.

Matching H at t0 fits only the first Z time derivative. That law then requires H′=6H²/Z, H″=60H³/Z², P′=6PH/Z, D′=6DH/Z. For this actual field:
| quantity | scalar fitted law | actual full NS t0 |
|---|---:|---:|
| P′ | .04953719008 | 4.83115281027 |
| D′ | .00004953719 | .00006415184878 |
| H′ | .04948765289 | 4.83108865842 |
| H″ | +.01634319512 | −2.66652246581 |
Exact H′=8109040286227/1678512000000, H″=−4904137042874797/1839150843750000. Actual first mismatch K1= ZH′−6H²=1605194933399/44390400000≈36.16086; second K2=Z²H″−60H³≈−153.43686. At first mismatch the fluid grows MUCH FASTER than the assumed singular law, not a brake; curvature sign then opposite. Actual signed P′: deformation1939/512>0, pressure16037/15360>0, direct visc−3/93500, integrated νω·ΔSω=0 exactly. D′ nonlinear3/46750 and visc−337/17484500000. No arbitrary prescribed pressure. 

A finite-energy actual R³ analogue of this strict first mismatch follows from compact solenoidal vector-potential cutoff of this periodic mean-zero seed, as in previous finite-history localization argument (only t0 needed here). In plateau away from collar actual pressure Hessian converges to periodic Hessian by local PV and integrable r^-5 far stress kernel. For fixed thin collar δ, pressure Hessian uniformly bounded by actual smooth stress local norm and far kernel; P′ including pressure is integrated against ω supported there, so plateau normalized averages plus O(δ) collar and o_R(1) errors converge as R grows and then δ shrinks. D′ pressure gradient vanishes in whole-domain inner product by solenoidality; remaining actual transport/viscous derivatives local. Thus H,H′,E,Z,P,D normalized means approach periodic values closely, strict K1 sign and strict energy surplus preserved. Fit a,d to the ACTUAL localized field's moments rather than imposing periodic values. NS dilation sets any chosen E*>0 at same ν, amplitude/time scaling chooses physical ν if needed. No claim exact equality of localized rational values, or higher-order curvature numbers on R³ without a corresponding full pressure-tangent audit.

## 3. Entire exact monomial family, then match additional jets rather than force a simplistic ansatz

If exact anchored power law Z(t)=Z0(1−t/T)^−p for 0<p<1 (finite energy), the standard local estimate Z′≤Cν^-3 Z³ requires p≥1/2 if it persists to divergence. Necessarily Z H′/H²=2(p+1)/p∈(4,6]. Actual seed ratio≈585.73260715, so NO exponent p in that range matches its initial next derivative for this exact anchored power-law family. Fitting ratio formally yields p≈.00342623 (too small for such singular law under standard upper differential estimate). This is a true class incompatibility for this datum, not a universal bound of actual space-time evolution, nor exclusion of asymptotic singular regimes not anchored in t0.

More robust ansatz for any H0>0 define actual normalized growth a(t)=H/Z³. Exact
a′= (ZH′−6H²)/Z⁴,
a″=H″/Z³−18HH′/Z⁴+48H³/Z⁵.
Actual seed a0=.0005774432831, a′0=.0110554690, a″0=−.0127748965; normalized efficiency initially rises with negative curvature, no guarantee later turn. This is the natural rate of change of the selfsimilar growth coefficient, not normalization as physical energy. To deliberately fit H,H′,H″:
β=H′/H−6H/Z,
γ=H″/H−(H′/H)²−6(H′/Z−2H²/Z²).
Choose bounded positive a_ans(t)=a0 exp[(β t+γ t²/2)/(1+(t/τ)^4)], τ>0 small. The denominator does not affect the required derivatives at t0 or the third derivative of log a; a stays positive, approaches a0 as t→∞. Z_ans^-2=Z0^-2−4∫a_ans. Pick τ small enough that a stays close to a0 and energy debit≤ν/(2 amin Z0)<E0; with actual strict static margins (or repaired scalar below bounds) pick D_ans=d_ans Z³ positive near d0. If desired fit d_ans log jets to D′,D″ too using analogous bounded exponential; choose P=H+D. Smooth mathematical scalar path with finite-time blowup still possible, no external forcing in scalar energy, but not actual velocity NS solution unless all structural coefficients agree. 

For chosen a_ans, β≈19.14555, γ≈−388.67527. Let x=H/Z, b=(log a)′, c=b+6x. Then H′=cH,x′=x(b+4x), c′=b′+6x′, c″=b″+6[x′(b+4x)+x(b′+4x′)], H‴=H(c³+3cc′+c″). This deliberately fixed ansatz has b″(0)=0, predicts H‴≈−3770.83945. Actual exact Fourier jets yield H‴=12 Z4, Z4=−26423142087140214481192051/15451692023196000000000000, hence ≈−20.52058. Large mismatch again, no fixed-order fitting claimed universal. Exact coefficient code/record prior CORE order5 and 7, all generated frequencies retained. 
**General lesson:** excess degrees of freedom in scalar a(t) can match ANY finite initial jets with positive a0 by choosing a0 exp[polynomial in t/(1+(t/τ)^k)] with k larger than matching order. For sufficiently small τ remains uniformly close to a0 for t≥0, then returns to positive a0, permitting finite-time divergence with finite E whenever initial static slack and energy condition hold. Formal matching of arbitrary finite scalar jets is therefore not a realization certificate or universal impossibility proof. Actual full field graph and its verified propagation constrain all later values. We should not keep inventing scalar ansatz with one more fitted derivative and call each failure global regularity.

## 4. Actual signed curvature H″ from full NS, no lost cross-coupling

On smooth full R³/periodic solenoidal domain, D_t=∂t+u·∇, S=sym∇u, Ω=skew∇u, K=∇²p, ω=curl u. Exact
D_tω=Sω+νΔω, D_tS=−S²−Ω²−K+νΔS.
Since Ωω=0, **D_t(Sω)=−Kω+ν(ΔS)ω+ν SΔω**. This is a genuine nonlinear stretching/deformation cancellation, no dissipative term introduced.
The exact earlier global P′=∫|Sω|²−∫ω·Kω+2ν∫Δω·Sω, since ν∫ω·ΔSω=0 on whole domain, its entire time derivative likewise zero (keep if masked). Material integration of scalar derivatives equals actual time derivative on whole domain.
Let V_ω=Δω, L_ω=D_tΔω=Δ(Sω+νΔω)−(Δu·∇)ω−2∑_i ∂_iu·∇∂_iω. Let B_ω=−Kω+ν(ΔS)ω+νSΔω. 
**P″=2⟨Sω,B_ω⟩−2⟨Sω+ν V_ω,Kω⟩−⟨ω,(D_tK)ω⟩+2ν[⟨L_ω,Sω⟩+⟨V_ω,B_ω⟩].**
D_tK from full Poisson law previously proved (∇²D_t p−GᵀK−KG−Σ(∂p)∇²u). Combining first and pressure terms gives −4⟨Sω,Kω⟩, a common physical cross-curvature between originally positive stretching term and pressure derivative. Its sign is not presumed. L_ω includes true transport/diffusion commutators. All pressure/material source and visc terms kept; no identification as independent physical dissipation. Actual nonlinear operator N=−ℙ(u·∇u), A=−Δ:
D′=2ν⟨Au,AN⟩−2ν²⟨Au,A²u⟩,
**D″=2ν[⟨Au_t,AN⟩+⟨Au,AN_t⟩]−4ν²⟨Au_t,A²u⟩**, 
N_t=−ℙ(u_t·∇u+u·∇u_t).
Equivalent D″=2ν||Au_t||²+2ν⟨Au,Au_tt⟩. H″=P″−D″. Positive H′ and negative H″ can coexist because actual derivatives of the same P′ sources change sign; numerical H″ or normalization alone not a sufficient explanation. CORE exact signed evaluation of this formula for the seed requested; no invented allocation until received.

Actual old CORE result shows *first matching scalar jet can exist*: smooth exact 2D3C shear and genuinely spatially 3D Fourier polynomial small ν field with K1=0 at exact algebraic ν, K2≠0; detailed archive pending. Therefore K1 nonzero is not a universal proof even at a point. More jets may be matched by actual parameter freedom; user requested adversarial search.

## 5. Real cumulative problem

For actual a=H/Z³, d(Z^-2)/dt=−4a signed exact, but claiming its integral stays below initial threshold would simply be the enstrophy blowup question again. On record portions the already proved real energy/J_r lower cost and needed quadratic upper remain. H′ and H″ local signs can reverse, and arbitrariness of finite scalar matches shows why they cannot replace uniform full-field dynamic error and cumulative signed estimate. R_rem still contains unweighted high amplitude pressure/mixed/strong compression and scalar renewed production even after bounded angle factor; no link from a″ at isolated states to uniform bound of its prefix proved here. Keep 3/4 D3, no double count, no global proof.
