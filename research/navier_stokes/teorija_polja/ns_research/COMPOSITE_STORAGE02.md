# DRNAS COMPOSITE-STORAGE02 — variance, bounded storage and signed memory

No new DNS. Reuse the 8 CAPTURE/WAVE artifact trajectories and the
COMPOSITE-FEEDBACK01 (#485) paired mobile outputs. Keep B-decomposition,
projection residuals and all existing resolution warnings. User's mobile
CSV lacks the full M3/N2 or variance derivative; do not invent it.
GENESIS-style fixed candidate construction, NEMESIS exact adverse initial
catalogue and existing CAPTURE replay; reuse actual GENESIS/NEMESIS
integration receipts. DRNAS SAT16 checks finite exact rational predicate
catalogues, not nonlinear real PDE estimates. Existing YOYO, Riccati,
WAVE, ALPOGE and SHELL identities retained with original scopes.

## Full moment equations, not a pure-damping assumption

Fix A=-Δ on the torus or Fourier transform on R³, smooth decaying flow
with the needed moments. Let ω_t=N+νΔω,
N=−u·∇ω+ω·∇u, M_j=∫ |k|^(2j)|ωhat|²,
N_j=2∫ |k|^(2j) Re(ωhat* Nhat).
M_0=2Z, M_1=P, M_2=||Δω||².

M'_j=N_j−2νM_{j+1}.
m_j=M_j/M_0, m'_j=(N_j−m_j N_0)/M_0−2ν(m_{j+1}−m_j m_1).
Let a=m_1, b=m_2, V=b−a²≥0 and C3=m_3−3ab+2a³.
Then exactly

V'_NL = [N_2−2aN_1+(2a²−b)N_0]/M_0,
V'_visc = −2ν C3,
K=P/Z=2a, K'_visc=−4νV≤0.

Both N2 and M3 are genuinely higher spectral moments; not inferable from
Z,K,V alone. N_j includes full signed transfer; splitting gradient
and nonlinear flux again would double count. The pressure Hessian enters
the evolution of the strain relation used in B'; it is not an
independent forcing in the vorticity equation.

Useful sign facts: C3+aV=E_ω[X(X−a)²]≥0 with X=|k|²;
thus V'_visc≤2νaV. Moreover
m'_j,visc=−2ν Cov_ω(X^j,X)≤0 for j≥1, because the two factors are monotone.
This applies to the raw second moment b, not necessarily its variance V.
Exact unforced transverse shear u=(a₀ sin y+b₀ sin 2y,0,0) has N=0.
For a₀=b₀=1,ν=.1, variance=36/25, C3=−324/125,
V'_visc=+324/625 but K'_visc=−72/125.
For a₀=4,b₀=1 the variance is the same and C3 changes sign.
A single Fourier mode has V=0 at any wavenumber: no uniform positive
variance gap proportional to K² follows. These are exact smooth
periodic controls, not singular flows. Symbolic rational differentiation
and a finite DRNAS SAT catalogue independently check the sign predicates.

## Candidate storage and pressure memory

Use Q=H/Z², R=B/(νP), H=B−νP, clock dτ=Z dt and
L=νP/Z², so Q=(R−1)L.
W=ν²V/Z², U=W+L²/4=ν²m₂/Z²,
L_τ=νP'/Z³−2QL,
W_τ=ν²V'/Z³−2QW, U_τ=W_τ+LL_τ/2.

Let ℓ=L(0)>0 on a nontrivial positive-Z,P smooth prefix.
Set C=∫|ω|⁴/(2Z)², C0=C(0)>0;
A_reg=B²/(2Z∫|Sω|²+ℓ² Z⁴), so 0≤A_reg≤1 by Cauchy–Schwarz.
Regularization avoids ill-defined alignment at Sω=0; zero-vorticity
case is separate. C is effective inverse volume, not K. The full
M4' and directional dynamics are those in COMPOSITE_FEEDBACK01.md.

Let p(τ) be signed pressure contribution to G*=(B'−νP')/Z³.
Define bounded causal pressure memory:
s=p/sqrt(ℓ⁴+p²), m(0)=0, m_τ=ℓ(s−m).
Then |m|≤1 exactly and
∫ |[ℓ(1−m)]_τ| dτ≤2ℓ² E0/(2ν) (finite on any prefix).
This is a non-divergent memory variable, not an assertion that the
unclipped pressure source has finite variation.

Fixed candidate:

F=Q_+ + αℓ²/(ℓ+L) + βℓ³/(ℓ²+W)
      + γℓ/(1+C/C0) + ηℓ A_reg + δℓ(1−m),

with nonnegative finite coefficients independent of future maxima.
Alternative replaces W by U, whose viscous raw-moment covariance
has a definite sign before normalization. Geometry and alignment retain
pressure/viscosity via their own full equations; do not introduce
extra energy sources. Candidate family is generated from fixed weights.
No fitted theorem. Numerical mobile replay omits W/U and alignment
where the needed operators were not saved (no proxies invented).

**Proved lower bound:** F≥0, and 0≤F−Q_+≤ℓ(α+β+γ+η+2δ).

For 0<c<2, using the positive-part chain rule on smooth prefixes,

F_τ+cQ_+² = g
 = 1_{Q>0}(G*−(2−c)Q²)
   −α ℓ² L_τ/(ℓ+L)²
   −β ℓ³ W_τ/(ℓ²+W)²
   −γ ℓ (C_τ/C0)/(1+C/C0)²
   +ηℓ (A_reg)_τ −δℓ²(s−m).

Exactly c J_+(T) = F(0)−F(T)+∫g dτ
                    ≤ F(0)+∫g_+ dτ.
The weaker sufficient target is a uniform upper bound for **signed**
cumulative g, not finite absolute integral of every constituent.
One proof obligation remains: prove such bound from the full coupled
PDE, independent of sup ω, resolution, and number of waves. We have
only proved the lower bound and finite bounded-memory term, not the
integrability of the positive total residual.

The finite storage correction cannot hide infinite accumulation:
its signed change across arbitrarily many waves telescopes and is
bounded by initial-data constants. Its variation need not be finite.
This is how the delayed feedback must be used: through a genuine
PDE restriction on the signed source, not by inserting unbounded
memory or silently assuming integrability. Unclipped ∫G_+ is circular.

## Attacks and scope

Exact d=1,ν=.1,H=0 initial jet has Q_τ=303/400>0; rational
neighborhoods at fixed ν give positive residual even with α=β=4,
and raw-second-moment alternative. This disproves automatic
pointwise nonpositive residual, not the cumulative inequality.
Counterexample catalogue is exact rational + finite SAT16 source
predicate checks; EXHAUSTED_NO_MODEL applies only to catalogue.
No global claim from SAT. On R³ NS scaling: Z→λZ,
K→λ²K,V→λ⁴V,Q,L,ℓ,F→λ(Q,L,ℓ,F), W,U,g→λ²,
C/C0 and A_reg invariant, dτ→λ⁻¹dτ. Memory scaling is compatible.
Fixed initial-data constants must scale accordingly. Torus averages
with periodic frequency dilation are not R³ total norms.
Original ALPOGE-AUDIT01 shows finite clock/DSS-compatible scaling
alone does not close J+. The WAVE scalar countermodel and exact
YOYO phase witness show why neither fixed peak order nor monotone
wave decay is an assumption. No reconstruction of unpublished profile.

## Numerical deliverables

Replay signed cumulative screen for fixed candidates; independently
reconstruct spectral variance from Ddot_visc and compare to Q_variance.
Compute sampled F lower bound, prefix debit, **positive increments** of
the sampled debit, saturated pressure memory, finite memory bound,
rank against test instances incl. extreme and random; no universal
fit. Higher moments N2/M3 absent in artifacts, so their full variance
evolution is tested only on exact rational jets. Mobile uses source-
checked composite artifacts and avoids repeating either simulation.
The archived mobile MAC/discrete D-split residuals remain reported.
The final mathematical obstacle is the PDE-specific integrable residual,
not a new rephrasing of the scalar J+ criterion.
