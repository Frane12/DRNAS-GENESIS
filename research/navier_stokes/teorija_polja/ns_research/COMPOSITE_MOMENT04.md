# DRNAS COMPOSITE-MOMENT04

MOMENT04 retains the full CAPTURE Galerkin evolution and independently checks
the centered spectral moment budget. Archived STORAGE02/DYNAMIC03 scalar
CSV traces do not encode M3 or N2; do not reconstruct them from scalar proxies.
Three matched observations only: same WAVE MIX initial field, T=3, ν=1/60,
amplitude 4; 48³ at Δt=.002, 48³ at .001, 64³ at .002. This separates
spatial and timestep changes. Same-state shell and split tests do not count
as independent trajectories.

## Exact budgets on smooth ℝ³ and periodic flows

Let A=−Δ, ω=curl u, S=sym∇u, N=Sω−u·∇ω (since ∇u ω=Sω),
Z=M0/2, M_j=⟨ω,A^j ω⟩ and N_j=2⟨A^jω,N⟩. Then

    M'_j = N_j − 2νM_{j+1}
    M3 = ||∇Δω||²
    N2 = 2⟨Δω,Δ(Sω)−Δ(u·∇ω)⟩
       = 2⟨Δω,SΔω+2Σ_i (∂i S)(∂iω)+(ΔS)ω
                   −(Δu·∇)ω−2Σ_i (∂i u·∇)∂iω⟩.

The missing leading transport contribution is zero by integration by
parts, because ∇·u=0; the two transport commutators need not be zero.
The retained Galerkin mask commutes with A, is self-adjoint, and has
no effect inside these pairings against a retained test mode. Apply
Fourier de-aliasing consistently.

Write a=M1/M0, b=M2/M0, V=b−a², C3=Eω[(|k|²−a)³]. Then

    T_c = 2⟨[(A−a)²−V]ω,N⟩/M0
    V' = T_c − 2ν C3
    dτ = Z dt, Q=Z'/Z², W=ν²V/Z²
    W_τ = ν²(T_c−2νC3)/Z³ − 2QW.

Also C3+aV=Eω[|k|²(|k|²−a)²]≥0, so viscous V' may be
positive but at most 2νaV. Only raw moments have monotone viscous
covariance. Evaluate centered moments directly as well as by quotient
to detect subtraction error. Shell summation is exact algebra, but
sign cancellations can come from remote bands and are not assumed universal.

Pressure: curl∇p=0, so there is no additive pressure term in N2.
It is physically present in the time evolution of S. With Ω the skew
part of ∇u, D_t S=−(S²+Ω²)−∇²p+νΔS. In N2' it enters explicitly
through 2⟨Δω,Δ[(−∇²p)ω]⟩ and indirectly through the transport
time derivative containing u_t; no independent pressure forcing or
double-counted B' budget. Existing sampled pressure trace/deviatoric
and projection residuals are carried into the new trace, not assumed
to be the cause of any sign changes.

## Negative controls and scaling

20 exact projected Fourier jets include all 13 prior adverse inputs;
four exact unforced shears validate viscosity signs. Two other
transverse shears supported at q=1,4,9,16 use positive vorticity
weights 1±c_q, c_q=1/∏_{r≠q}(q−r). Their M0,M1,M2 agree but
M3 differs exactly by 2. Thus scalar low moments do not specify
even the viscous derivative. Sign reversing an exact divergence-free
jet leaves every M_j invariant and reverses every N_j; spectral
mass alone does not determine signed transfer. Neither control is
a singularity example.

Under whole-space NS scaling u_λ=λu(λx,λ²t), ν fixed, M_j scales as
λ^(2j+1), N_j as λ^(2j+3), M3 and N2 as λ^7, V' as λ^6 and
W_τ as λ³. Each DSS row tests this scaling accounting only, not a
real self-similar solution. T³ measurements use averages and must
not be transferred as whole-space norms.

## Decision and closure gate

For every sample compare spectral, centered and quotient forms, N0/2
against CAPTURE B, νN1 against Ddot_nl and V against Q_variance. On
roughly 40 nodes per run also compute transport independently in
physical space. Compare V' and W_τ with centered finite differences
away from endpoints; report these defects, M3 tail share, energy and
second solver residuals and all scale warnings. A successful CI job
or low total J+ discrepancy cannot validate the higher moments:
compare matched positive/negative N2 and T_c budgets, their time
locations, and tail shares before claiming improvement.

Bounded dynamic storage only changes signed debit by bounded
endpoints, so this derivative completes instrumentation, **not**
the global proof. The remaining P0 is a noncircular a priori
control of cumulative positive concentration/recharge for the same
unforced ℝ³ flow on arbitrarily many records. For example, a bound
on risky signed input over record blocks must be derived jointly
from transfer, geometry and viscosity, independent of resolution
and the peak being bounded. Closing V alone does not imply this;
no post hoc fitting, no numerical replacement for that bound.
