# CORE: actual negative-pressure sector with arbitrarily many finite positive-X refills, genuine nonpressure source

**DOKAZANO, genuine finite same-history ℝ³ NS construction:** for every prescribed finite N one fixed smooth compact solenoidal datum and fixed positive viscosity can exhibit N complete repeated quadratic/shifted-storage declines and refills with χ deeply active, X>0, actual raw pressure Π0<0, matched z<0 and centered pressure input y<0 throughout. Actual normalized nonpressure source R_X>0 pays these refills despite negative pressure and positive normalization response. Complete-cycle signed original I_b and full augmented RHS can both stay positive. Each N is a different selected datum; no infinite fixed-data trajectory, no data-dependent cumulative bound refutation, no new J_E/A,¾D3. This directly attacks negative-z sector suggested by numerical seed20261693, but is a separate exact analytic witness, not claimed to reproduce that numerical seed.

Use original exact variables from dd3b442..., c503d719..., cde409..., 0f620..., 52199329..., 01cab576...:
```
U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,P=∫ω·q,Y=P−νA,k=Y/Z,
χ=k/(νc), ξ=(1−1/χ)_+ on χ>0 (threshold1), ds=2νc dt,
ρ=|ω|²/Z,b=log(1+ρ/ε),B=∫ρb,W=b−B,
j=ω·q/Z,p=P/Z,C_p=∫b(j−pρ),
d=|∇ω|²/Z,m=A/Z,D_b=∫bd,I=∫|∇ρ|²/(ρ+ε),
K=C_p+ν(mB+D_b+I/2), X=K/(νcB),
Π0=−Z^-1∫ω·Hess p_pressure ω, Πb=−Z^-1∫b ω·Hess p_pressure ω,
p_hat=Π0/(2ν²c²), z=Πb/(2ν²c² B), y=z−p_hat,
κ=1/5, Splus=ξ[κ/2 (X+1/κ)^2+κ z_+].
```
Original exact pressure-X equation (R_X excludes centered pressure y):
```
X_s=y+R_X−[1+χ+(log B)_s]X.
```
No replacement of R_X by arbitrary scalar forcing.

## 1. One actual steady Euler/passive two-cell preparation with negative actual pressure

Use independently audited 69d00f46467fca4e22038107c357681f5bb6823e, 2110e20..., 913c618... . Steady horizontal periodic ψ=cosx cos2y+a cos2x cos y, a>1/4 near1/4, v=(ψ_y,−ψ_x), Δψ=−5ψ. Full actual 2D3C Euler with vertical w passively transported, actual pressure independent of w in this special geometry. Elliptic point x_e=(0,0), weak hyperbolic x_h=(π,0), inverse covector dynamics as previous:
```
λ_e=√[(4+a)(1+4a)], Q_e=(4+a)/(1+4a)>1,
λ=λ_h=√[(4−a)(4a−1)]→0,
R_e(t)=cos²λ_e t+Q_e sin²λ_e t,
P_e^unit=R_e′/2, E(t)=exp(2λ t).
```
Growing hyperbolic covector rate +λ, target mass E, stretching λE. At actual stationary cells H_p,e=+λ_e² I_2, H_p,h=−λ² I_2. Full q=(A_horiz Jg,0), g=∇w, J 90° rotation, so |q|²≤C|g|² and j=−g·A_horizᵀg/Z despite possibly huge full S. All log remainder estimates use this cancellation, not bounded full velocity gradient across concentration.

Fix finite N periods, T=Nπ/λ_e (or any finite larger count). Choose λ weak enough E(T) close 1 and Q_e exp(−λπ/λ_e)>1. Let
```
r0=4 λ² E(T)/λ_e², β=r0.
```
For sufficiently small λ, r0 C_e≤λ/4 where C_e=max|P_e^unit|, and r0 Q_e≪1. Prepare actual compact scalar carrier packets with initial gradient masses m_h=η,m_e=βη (η small), centers hyperbolic and elliptic respectively, orientation growing hyperbolic covector and ellipse e1. Same real vertical w contains both supports simultaneously; no independent restarts. As prior proof, large directional carrier frequencies and sufficiently small radii make actual passive masses, stretching and pressure contractions arbitrarily close uniformly on finite T to linearized models, by true flow DΦ inverse-transpose approximation at critical points. Subtract vertical mean for periodic inverse curl. Raw model stretching
```
P_model=η[λE+β P_e^unit]≥(3/4)ηλ>0
```
throughout, but raw physical pressure contraction before dividing by Z:
```
Q_press_model=η[λ² E−λ_e² β R_e]
≤η[λ² E(T)−4λ²E(T)]≤−3ηλ² E(T)<0.
```
Thus selected finite accurate actual periodic Euler has strictly negative raw pressure and positive raw stretching over whole interval. Small η ensures p=P/Z=O(ηλ), c≈5, U≈U_h, Z≈Z_h, horizontal nonzero background; all moments actual.

Choose log scales L_h m_h=Q,L_e m_e=r0Q, L_j=2log(1/r_j), Q→∞. With β=r0 radii may equal. Common log expansion from prior true density proof:
```
B=Σ M_j L_j/Z+O(1),
∫bj=Σ P_j L_j/Z+O(1),
Πb=Σ Q_press,j L_j/Z+O(1),
∫b|q|²/Z=Σ [∫packet_j|q|²]L_j/Z+O(1).
```
Last follows same bound |q|²≤C|g|² and bounded r_j²ρ; no q² estimate by derivatives of arbitrary full S. Outside supports q=0, pressure contraction zero (vertical ω only and pressure Hess no vertical columns), background entropy bounded. All constants for fixed finite geometry/masses/carrier and T, log radii tend small so errors O(1)/Q→0. Actual log ratios approach
```
M_weighted=(∫bj)/B≈[λ E+r0 P_e^unit]/[E+r0 R_e]≥cλ>0,
Πb/B≈[λ² E−λ_e² r0 R_e]/[E+r0 R_e]≤−cλ²<0,
Q_weighted=(∫b|q|²/Z)/B ≳ λ² E/(E+r0 R_e)≥cλ²>0.
```
For q² lower use true hyperbolic growing covector: A_h Jg=−J A_hᵀg=λJg, so q² exactly λ² gradient mass in local model; elliptic contribution nonnegative. Finite strict margins survive choose η small first (raw p and unweighted q²/Z small), direction precision, Q large. In particular
```
C_p/B=M_weighted−p≥cλ>0,
Πb/B≤−cλ²,
Π0<0 but |Π0|=O(η λ²), so Πb/B−Π0≤−cλ²<0,
Q_weighted−∫|q|²/Z≥cλ²>0.
```
Raw q² estimate O(η) suffices by choosing η≪λ². Thus both matched pressure z and centered pressure y genuinely negative once ν selected; no inference from one pressure-only sign.

Exact actual Euler B′=2C_p+2∫ρ/(ρ+ε)(j−kρ), with remainder bounded uniformly in log radii by actual j cancellation. B~Q, C_p/B positive ⇒ (\log B)'_E≥cλ>0 for Q sufficiently large; no arbitrary assumption on normalization. All strict conditions on actual prepared field hold on whole finite interval.

## 2. Quadratic X and shifted storage repeated refill while pressure remains negative

Take actual small positive ν at fixed prepared smooth Euler field, actual true periodic NS convergence on finite interval as before (steady horizontal eigenfunction viscously decays, passive scalar actual diffusion; or smooth perturbative local-on-finite-reference stability). Then P_E>0 uniformly ⇒ χ arbitrarily deep active for sufficiently small ν, ξ→1. K=C_p+nonnegative ν terms, C_p>0 ⇒ X>0. Actual pressure ratios converge to strictly negative selected Euler values ⇒ z<0 and y<0 on whole interval, raw Π0<0. Positive B motion persists by exact NS density derivative and high moment stability. So actual H=z_++X²/2=X²/2, Splus purely shifted X store, not positive pressure storage hidden.

At ellipse extrema t_j=jπ/λ_e, t'_j=(j+1/2)π/λ_e, P_e^unit=0, e_t=r0 R_e/E, actual scaled target
```
ν² Qst=ν² ξ X²/2→(C_p/(cB))²/2≈ λ²/[2 c_h²(1+e_t)^2],
ν² Splus→κ(C_p/(cB))²/2
```
at these chosen endpoints. Both exact model functions strictly decreasing in e_t; e_{t'_j}/e_{t_j}=Q_e exp(−λπ/λ_e)>1 and e_{t_{j+1}}/e_{t'_j}<1, so strict decline then refill each of N cycles. Low-to-next-low e decreases (E increases), so even complete-cycle net endpoint Qst/Splus positive in chosen model. Choose finite raw mass η small so p,c errors below all fixed positive gaps, then orientation/radius accuracy, then ν small; true actual Euler/NS endpoint signs preserved. This establishes repeated actual quadratic regeneration **without pressure becoming positive, without X changing sign and without deactivation**. Each refill can exceed 1 by choosing ν small, but data-dependent constants allowed.

## 3. Actual physical nonpressure source is responsible for replenishment

Use exact K′ identity from c503d7192a04246c8dbb1643ea4e167241828971 and original R_X convention in dd3b... . At fixed smooth prepared field as ν→0+, exact scaled nonpressure source limit, after subtracting the actual centered pressure term y, is
```
ν² R_X → R_X^*
=1/(2 c_E² B_E) [ Z_E^-1∫ W_E |q_E|²
                  −4 k_E C_{p,E}
                  +2∫ h_E²/(ρ_E+ε) ],
h_E=j_E−k_Eρ_E, k_E=p_E.
```
This follows directly from full signed K′: at ν=0 K=C_p=∫bh, pressure part Z^-1∫W(−ω·H_pω)=Π_W, viscosity/deformation gradient terms explicitly proportional ν or ν² vanish in this scaled limit at fixed finite reference derivatives. No simultaneous widening unbounded derivative family within that limit. The (-4k C_p) drift retained; h²/r actual nonnegative Euler source; all pressure already separated.

On selected actual prepared two-cell geometry,
```
Z^-1∫W|q|²/B = (∫b|q|²/Z)/B−∫|q|²/Z ≥cλ²,
4 k C_p/B=O(p λ), p≪λ via raw η small.
```
Therefore R_X^*≥cλ²>0 uniformly on chosen finite interval. Actual ν small and true full-space transfer preserve R_X>0; this is genuine centered stretching q² production after removing shared pressure and normalization, not merely absolute sign of a negative term.

Define β_X=1+χ+(log B)_s>0 on actual selected history, Qst=ξ X²/2. Exact original X equation multiplied ξ X:
```
(Qst)_s + ξ β_X X² + ξ X(−y)
 = ξ X R_X + ξ_s X²/2.
```
All (X>0,y<0) so pressure input to X genuinely opposing, and β_X positive. On every actual refill interval,
```
∫ ξ X R_X ds+∫ ξ_s X²/2 ds
 = ΔQst+∫ ξβ_X X² ds+∫ ξX(−y)ds>0.
```
This is exact signed source ownership; no double debit of X², pressure or dissipation. At fixed prepared field ν→0 with P_E uniformly positive, ξ_t=Oν, νX→x_E^*=C_p/(cB)>0, ds=2νc dt, so scaled activation (
u²∫ξ_s X²/2 ds	o0), not discarded in actual finite ledger. Remaining actual nonpressure integral strictly positive:
```
ν²∫ ξ X R_X ds →2∫ c_E x_E^* R_X^* dt>0,
ν²∫ ξ X(−y) ds →2∫ c_E x_E^* (−y_E^*)dt>0,
y_E^*=(Πb_E/B_E−Π0_E)/(2 c_E²).
```
Thus actual covariance/stretching production can repeatedly refill X despite pressure opposition. This does not claim pressure negative is never useful, or that R_X always positive, or that every individual term has same sign on arbitrary data.

## 4. Complete-cycle signed net and exact original augmented negative-pressure branch

At low ellipse mass extrema t_j, P_e=0 and true raw P_h≈λη E_j increases E_j, Z=Z_h+η(E_j+β), U≈U_h. As 01cab576..., rational f_E=U_h λη E/(Z_h+η(E+β))² increases for η small relative Z_h/Emax. Finite strict low-low endpoint gaps of actual f_E=UP/Z² survive. Thus original exact continuous-active
```
ΔI_b=ΔG(χ)+Δlog(UZ), G=χ−1−logχ,
ν ΔI_b→Δ f_E>0
```
on each complete cycle, true product records all times (χ>1 ⇒ O=0). Storage ΔSplus low-low positive as above, so A_rec−L_C=ΔG+ΔSplus positive across chosen complete cycles. Signed not sum of refill variation only.

Existing full augmented exact shifted ledger:
```
(I_b+Splus)_s + D_aug = R_aug,
D_aug=ξ[κ(2+3χ)−1]z_+ +ξ(1+κ X)z_-
   +ξ[1+κ(1+χ+(log B)_s)] X².
```
Here actual z_+=0,z_->0,X>0,B_s>0,χ>1, so **both remaining left coefficients positive** (negative pressure branch is genuine opposition in this family). Full signed augmented RHS integration (all J_z masks, nonpressure, pressure p_hat, normalization, activation as in original 0f620...):
```
∫R_aug ds = ΔI_b+ΔSplus+∫D_aug ds>0
```
on each true complete cycle. This exact net uses no absolute part and no omitted F1. Thus even when negative pressure actually contributes favorable left response and all normalization damping positive, real nonpressure production may refill X and leave positive signed source on finite cycles. Not proof net source cannot be paid cumulatively: left response, initial storage and future full signed dynamics all retained.

## 5. Genuine compact R³ transfer, arbitrary finite N but not one fixed infinite path

Apply independently audited long finite-time modulation/stability transfer in 2110e20c... to this selected smooth periodic Euler preparation on fixed finite T. Divergence-free amplitude/time-modulated curl cutoff approximate, residual small in Hölder after Leray low log bound, actual full unforced NS difference stability via pressure gradient Lipschitz and Hölder bootstrap, L²/high moment interpolation, true pressure Hess Poisson convergence. Select finite large L and sufficiently small fixed positive ν jointly. ε_L=(1/16)/V_L fixed on chosen whole-space history. All true normalized moments, covariance/storage, pressure ratios, B′ and K′ (latter actual full signed pressure/viscosity formula, high moments finite selected) converge as required, so all uniform signs and strict finite sample/cycle gaps survive. R_X^* actual source transfer uses same normalized pressure Hess L² and local polynomial/weighted density integrals; choose high enough m in actual stability. No assumption whole-space remains exactly 2D3C or pressure prescribed. One actual compact initial datum chosen once, actual continued history through N finite cycles with true active product records and negative pressure.

Optional exact scaling common initial energy, viscosity, upper horizon across differing N/data as previous, ε covariantly scaled for augmented storage. Original I_b independent ε. This can refute an energy-only bound on these positive variations and selected signed sources, not C(u0,ν,T) permitted initial high norms. The genuinely requested arbitrary infinite cycles within one *fixed* datum up to hypothetical singular time remain unresolved. Our exact selected family does not give a new uniform upper bound or prove that total nonlinear nonpressure input must/will diverge on any one infinite history. No double-counting of original energy, F1, J_E/A or ¾D3. GLOBAL REGULARITY — OPEN.
