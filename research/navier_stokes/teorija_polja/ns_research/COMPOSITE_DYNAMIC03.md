# DRNAS COMPOSITE-DYNAMIC03

No new DNS, and no fit to future extrema. Uses STORAGE02 archive matrices;
the underlying receipts include COMPOSITE-FEEDBACK01 and WAVE-DECAY runs
51007672151 and 51000971393. Mobile must not be used to reconstruct absent
variance or full strain derivatives.

## Physical control coordinates and exact derivative

Use Z=||ω||²/2, dτ=Z dt, B=∫ω·Sω, P=||∇ω||², H=B−νP,
Q=H/Z², ℓ=L(0)>0, L=νP/Z², W=ν² Varω(|k|²)/Z².
Let C=∫|ω|⁴/(4Z²), A=B²/D_a, D_a=2Z||Sω||²+ℓ²Z⁴.
p=−∫ω·∇²p_phys ω/Z³ is the signed pressure contribution. Set bounded
r(p)=(1+p/(ℓ²+|p|))/2 and m_τ=ℓ(r−m), m(0)=1/2.
With the frozen C0=C(0), define

    b=(1/(1+L/ℓ), 1/(1+W/ℓ²), 1/(1+C/C0), A, 1−m),
    s=(1−b1, 1−b2, 1−b3, A, r),
    (a_i)_τ=ℓ(s_i−a_i), a_i(0)=1/2,
    S_dyn=ℓ Σ w_i a_i b_i,  w=(4,4,1,1,1),
    F=Q_++S_dyn.

The controller senses increasing dissipative wavenumber, bandwidth,
spatial concentration, alignment and signed pressure; relaxation models
a finite response in energy time, not an added physical forcing.
Both b_i and a_i lie in [0,1] and obey ℝ³ scaling. Pressure's derivative
is not required because the pressure sensor is causal; the pressure
Hessian remains in the physical jets.

Quotient derivatives:

    (b1)_τ=−(L_τ/ℓ)b1²; (b2)_τ=−(W_τ/ℓ²)b2²
    (b3)_τ=−(C_τ/C0)b3²; (b4)_τ=A_τ; (b5)_τ=−ℓ(r−m)
    (S_dyn)_τ=ℓ Σ w_i [a_i(b_i)_τ + ℓ(s_i−a_i)b_i].

L_τ and W_τ are full equations from STORAGE02, with N2 and M3.
For M4=∫|ω|⁴, M4'=4∫|ω|²ω·ω_t, and
C_τ=M4'/(4Z³)−2QC. The nonlinear and viscous terms are both retained;
advection integrates out on T³ and sufficiently decaying ℝ³. Let M=||Sω||²:
M'=2⟨Sω,S_tω+Sω_t⟩,
D_a'=2H M+2Z M'+4ℓ²Z³H,
A_τ=(2BB'D_a−B²D_a')/(ZD_a²).
These Eulerian derivatives use the **full** projected RHS and its
derivative, or equivalently the pressure Hessian in the strain equation.
For a first-contact H=0 jet use max(Q_τ,0) as the right derivative;
for time integration use the a.e. positive-part chain rule.

## Exact conclusion / zero-free extension on nontrivial prefixes

Coefficient motion has total absolute budget at most
ℓ²(sum w_i)E0/(2ν); 0≤S_dyn≤ℓ sum w_i. No assumption of finite
variation for b2/b3/b4; these physical channels can recharge repeatedly.

Try g=F_τ+cQ_+², c=1/2. Then
cJ_+(T)≤F(0)+∫g and also ≤F(0)+∫g_+.
Because storage is uniformly bounded,
sup_T ∫g<∞ iff sup_T (Q_+(T)+cJ_+(T))<∞.
This is exact bookkeeping, **not** an independent a priori estimate.
Fitting coefficients to decrease finite-prefix debit cannot settle
regularity. An independent sufficient criterion is a bound solely
from the full PDE on the signed production on rising record levels;
for example prove a good-set lower bound for effective volume
V_eff ≳ E²/[sqrt(Y) sqrt(1+r)] on a fixed positive fraction of each
unit log-enstrophy record block (Y=2Z, r=log(Y_record/Y0), constants
allowed to depend on initial data and ν, not the terminal peak).
The Serrin-type estimate Y'≤Cν⁻⁷||u||₄⁸Y then forces a divergent
harmonic energy cost. Instantaneous energy-only bounds cannot establish
the good-set estimate; a temporal/geometric mechanism is necessary.

## Negative controls and evaluation scope

The exact test recomputes 20 full projected periodic initial jets and
four shears, compares H,L_τ,W_τ rationally with the storage receipt,
and checks 36 whole-space scaling rows (not discrete self-similar NS
solutions). All 13 prior adverse jets still have g>0 with fixed,
half-initialized dynamic and state-initialized coefficients. Therefore
automatic pointwise g≤0 **fails** for these candidates. This does not
rebut a signed time bound under an independently proven PDE constraint.
Spatially projected Fourier jets use full convolution, no FFT truncation.

Archived traces give controller response and finite signed debit, not
certified M3/N2 or full variance derivative. Preserve archived warnings
and never combine TG, MIX and random states as a single trajectory.
No claim of a universal analytical closure.

For the user's physical-time target, define F_user=F/c. Because
dτ=Z dt, the exact identity reads
d(J_++F_user)/dt=(g/c)Z.
An upper bound g/c≤C independent of time, resolution and number of
shells would therefore prove the requested bound, but no such bound
was obtained. The bounded causal relaxation law is a physically
motivated controller, not an evolution law deduced for a new independent
NS field. Its product derivative is exact for that chosen functional.
