# DRNAS JPLUS-RICCATI01

Research only, smooth unforced 3D incompressible Navier–Stokes; periodic DNS
and rational tests, no continuum certificate for the tested trajectories.
Use the full-space integrals on R³, normalized spatial means on the torus.
In this document Z=||ω||₂²/2, B=∫ωᵀSω, P=||∇ω||₂², H=B−νP.
Existing CAPTURE P means B, D means νP, H means Q/2, G means G*/2.

## Exact budgets and clock

D_t=∂t+u·∇, A=∇u, S=sym A, Ω=skew A; Ωω=0.
D_tω=Sω+νΔω, D_t S=−S²−Ω²−Hess p+νΔS.
Consequently

B'=∫[|Sω|²−ωᵀHess(p)ω+ν(2Δω·Sω+ωᵀΔSω)].

The pressure term is
−ωᵀ(Hess p−(Δp/3)I)ω + |ω|²|S|²/3 − |ω|⁴/6
because Δp=|ω|²/2−|S|². No sign assigned to the deviatoric Hessian.
Local stretching b=ωᵀSω obeys
∂t b+div(ub−ν∇b)=|Sω|²−ωᵀHess(p)ω
−2νΣ_j[(∂jω)ᵀS∂jω+2(∂jω)ᵀ(∂jS)ω].
This retains the coupled viscosity, not only a negative square.

D_t∂jω=∂j(Sω)−(∂ju·∇)ω+νΔ∂jω.
Thus p_v=Σ|∂jω|² obeys
∂t p_v+div(up_v−ν∇p_v)=
2Σ_j ∂jω·[∂j(Sω)−(∂ju·∇)ω]−2ν|∇²ω|².
P'=∫2Σ_j ∂jω·[∂j(Sω)−(∂ju·∇)ω]−2ν||Δω||₂².
Terms are signed; the transport fluxes vanish only on the whole periodic
domain or with adequate decay at infinity. Moving cores additionally require
Reynolds boundary transport. Galerkin projection residuals are retained
in the existing B audit.

dτ=Z dt, E'=−2νZ, τ(T)≤E(0)/(2ν).
Q=H/Z², G*=(B'−νP')/Z³, dQ/dτ=G*−2Q².
J+=∫Q_+² dτ. Absolutely continuous positive-part chain rule gives
 Q_+(τ)+2J+(τ)=Q_+(0)+∫1_{Q>0}G* dτ.
For 0<ε<2 the sufficient *cumulative* target is
 sup_τ ∫₀^τ 1_{Q>0}[G*−(2−ε)Q²] dσ ≤ C(data,ν,T)<∞.
Then εJ+≤Q_+(0)+C. The stronger pointwise bound
G*≤(2−ε)Q²+C0 for Q>0 implies C≤max(C0,0)E0/(2ν).
It is not necessary to forbid reactivation or prove permanent H≤0.
Cauchy–Schwarz gives (log[Z(t)/Z(0)]_+)² ≤ J+(t) E0/(2ν).
If Z=0 the zero-vorticity smooth trajectory is trivial (mean drift on torus);
do not divide by zero. A priori finite J+ through a potential finite singular
time would bound Z and provide the standard H¹ continuation criterion.
Neither C nor universal boundedness of J+ has been proved.

## Exact negative controls near H=0

Re-use engine/exact.py full untruncated initial Fourier jet and independent
rotational RHS. For d=1, ν=1/10, the exact jet has Z=1, H=0,
H'=303/400>0. Hence at the boundary the flow can grow into H>0, not an
invariant region. Perturb amplitude upwards at fixed ν to get Q→0⁺
and G*→303/400. No finite coefficient multiplying Q² alone suffices.
Repeat on additional d values. Small-amplitude controls at fixed ν have
H<0; do not infer a general small-Z statement on R³ from torus controls.

## Conditional DSS audit

For exact spatial contraction λ>1, whole-space norms with finite integrals
scale as Z→λZ, H→λ³H, Q→λQ, G*→λ²G*, dτ→λ⁻¹dτ, J+ per cycle→λJ+.
For a recurrent similarity profile only if these global norms and the
scaling hypothesis hold, finite total clock does not exclude divergent J+;
a bound with uniform integrable remainder is a new PDE requirement.
A bounded similarity core alone retains boundary flux; no invented
Alpoge/Buckmaster profile. The workflow replays original ALPOGE-AUDIT01
at its pinned repository revision and checks the additional scaling factors.

## Campaign

Reuse VISCOUS-ENTRY01 CAPTURE paired solver, full B-decomposition,
signed spectral/geometry observers and actual GENESIS/NEMESIS integration.
Compare 32³ dt and dt/2, 48³ same dt; stress TG, MIX and random amplitudes,
and a small-amplitude control. Report signed integrated G*, per-episode J+,
normalized Q and B',νP', finite sampled effective coefficient G*/Q²
away from Q=0, maximum sampled/interpolated residual C per ε and signed
prefix residual, with explicit projection and quadrature disagreement.
The residual extrema are for linear interpolants, never continuum enclosures.
No universal conclusion from finite resolution or finite time.
