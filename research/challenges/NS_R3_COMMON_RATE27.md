# R3 common-rate clock — sharpen the ORCH10 residual weighting

Follow-up to #118, ORCH07 and merged ORCH09/10 (#137/#138), separate from the
GRAND Lyapunov search and the multi-rate nonlinear reference #159.
No change to the equation, no periodic-domain inference. This is a
sufficient comparison estimate for the explicit single-packet family,
not coverage of arbitrary R3 data.

## Derivation

Use the Fourier normalization, solenoidal Schwartz packet, viscosity nu>0,
complete heat-reference defect and strict perturbation bootstrap from
NS_R3_CONTROLLED_COVER.md and NS_SAT_R3_COVER07.md. Write
X=X_-1(u-v), Y=X_1(u-v), V=X_0(v), r=X_-1(R). While X<=b, for
a,b>0 with a+b<nu, the original all-frequency inequality gives
    X' + (nu-b-a)Y <= (V^2/a) X + r.
For the single packet with axial band 1<=|xi_1|<=2 and transverse
width delta=2^(-2j), both pointwise comparison envelopes have exactly
the same time rate lambda=2 nu:
    V^2/a <= lambda K exp(-lambda t),   K=J/a,
    r <= lambda F exp(-lambda t).
Here A=1+delta, J=M^2 A^2/(2nu). For F use the minimum of the #118
split bound and ORCH09's full dyadic bound for equal-scale same-axis
self interactions:
    F0=M^2 A [4 gamma A+3 delta/gamma]/(2nu),
    F1=M^2 A delta [4 A+24j+3]/(2nu),
    F=min(F0,F1), gamma=2^(-j).
Neither bound drops any near-zero output or harmonic; the residual is
P div(v tensor v), not zero.

Let H(t)=K(1-exp(-lambda t)). The comparison ODE is
    z'=H'(t) (z+F/K), z(0)=epsilon,
so
    z(t)=epsilon exp(H(t)) + (F/K)(exp(H(t))-1).
By scalar comparison X<=z before the first crossing; z is nondecreasing
for epsilon,F>=0 and K>0. Since ln 2>69/100, with
k=ceil(100 K/69), B=2^k, we have
    X(t)<=B epsilon+(B-1)F/K.
This is a sharper **available** bound, not a claim that the actual
residual has this time profile. No assumed cancellation or time reset.
The ORCH10 split weighting gives a second valid bound
    Wold=F[2/3+1/(3(1+h+h^2/2))], h=5K/8,
    X(t)<=B(epsilon+Wold).
Taking their minimum yields the new weighted residual cap
    W=min(Wold, F(1-1/B)/K).
Whenever B(epsilon+W)<b, the same strict first-crossing argument applies.
Integrability of Y follows by integrating the original differential
inequality, using X<=b and integrable comparison envelopes.
The inherited continuation argument is restricted to the specified
smooth data/reference class; independent analytic review remains needed.
All viscosity values and dimensions follow #118 conventions with
fixed axial scale; no scale transfer to arbitrary initial data.

## Finite paired tests

For the five original (nu,M) choices, keep the eight ORCH07 Young
parameter pairs. With identical F,J,B, scan integer j>=4 up to 2048
for the first strict admission at epsilon_target=b/(4B), separately
for ORCH10 weighting and the new clock. At each old admissible support
compare strict radii halfway between target and the respective
admissible supremum b/B-W. Record also the first support allowed by
the new comparison, with the same radius-selection convention.
An independent rational expansion checks F0,F1,J, exponent, clock
weight and strict margins, and every preceding integer support.
Native CORE chooses finite maximal radii, tests absence of a better
catalog row, identifies a paired gain and broader-support witnesses,
and checks a contradictory empty pool. SHA256 binds rows, CNFs,
certificates and independent verification outputs. Seven negative
controls per case and strict equality rejection. No CDCL fallback.
All earlier certificates remain unchanged.

This is not yet a multi-rate comparison for distinct lambda_ik and
does not solve the unresolved broad-overlap/unknown-remainder
descriptors. No theorem-memory promotion or NHC registration.
Global regularity UNKNOWN. Existing orchestrator registry and
sequence manifest extended only; schedule and autonomous memory unchanged.
