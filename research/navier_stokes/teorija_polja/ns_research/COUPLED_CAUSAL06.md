# DRNAS COUPLED-CAUSAL06 — causal support of the gradient budget

Archive-only. Do not equate feedback along a trajectory with a counterfactual
intervention. No new DNS and no parameter fitting.

## Gradient excitation and viscous response

Write H=B−νM1, dτ=Zdt, Q=H/Z² as before. Let L=νM1/Z²,
X=ν²M2/Z³, Y=ν³M3/Z⁴, S=νN1/Z³, T=ν²N2/Z⁴, U=B'/Z³.
In physical time (νM1)'=νN1−2ν²M2. Production acting on the
existing gradients is signed. Viscosity acts on gradients immediately,
not with a physical onset delay. In energy time:

    Lτ=S−2X−2QL;  Xτ=T−2Y−3QX;  Qτ=U−S+2X−2Q².

Here U retains full strain/vorticity derivatives, including pressure
Hessian, deformation, viscous strain and transport in the projected
budget. Pressure is not a separate source of N1 or N2 (curl gradient
vanishes), but the evolving strain is coupled to it. Do not drop the
higher-moment transport commutators or count N2 and M3 again in U.

For Z>0 define K_m(b,s)=(Z(s)/Z(b))^m. Multiplying the equations by
Z² and Z³, respectively, and integrating gives exact retarded formulas:

    L(b)=K₂(b,a)L(a)+∫_a^b K₂(b,s)(S−2X)(s) ds.
    X(b)=K₃(b,a)X(a)+∫_a^b K₃(b,s)(T−2Y)(s) ds.

Substitution into L yields the term from T

    −2 ∫_a^b [ ∫_r^b K₂(b,s)K₃(s,r) ds ] T(r) dr.

The bracket is nonnegative. Thus positive transfer T has a negative
contribution to the later L bookkeeping through the X channel on the
observed path. Signed nonlinear back-transfer T<0 and the −2Y forcing
of X produce opposite contributions, respectively. Neither statement
proves an increase of viscosity changes the flow by the computed
component: the kernel, other sources and Z are dynamical and coupled.
In particular, T may either create or deplete a moment; observed
cancellation is not inevitable wave shutdown.

## Untuned storage, exact failure of universal instantaneous damping

The nonnegative F=(Q_++L)/2 is fixed by cancellation, not numerical fit.

    (J_++F)_τ = (U−2QL)/2                     when Q>0,
              = (S−2X−2QL)/2                 when Q≤0 a.e.

At Q=0 a right derivative uses max(G,0) for (Q_+)_τ. In particular at
positive first contact it agrees with the active expression. A proven
upper bound on the right-hand branch, independent of resolution and
terminal maximum, implies d(J_++F)/dt≤CZ and J+ bounded because
∫Zdt≤E(0)/(2ν). Even a signed time-integrated upper bound is sufficient.
The nonlinear pressure/deformation and transport terms in U, together
with recharging on inactive gaps, are the remaining proof obligation.

Exact Fourier replays of the 13 adverse STORAGE02 initial jets all
give strictly positive right derivative; this rules out unconditional
nonincrease for this candidate, not an upper bound with C(u0,ν,T).
R³ scaling at fixed ν gives F,J+~λ, τ~λ⁻¹, clock rate~λ²,
physical rate~λ³. A useful negative control is the sign-reversed or
more concentrated data with the same spectral-mass constraints: a
scale-only result cannot give a uniform bound without an independent
scale-sensitive hypothesis. Periodic exact jets and the R³ scaling
accounting are not singular trajectories.

## COUPLED05 provenance and residual

MIX48, T=3, ν=1/60. On the full saved dt=.002 trajectory, C=X/L has
nonlinear covariance +0.77579336, viscous term −0.67919262 (87.55%
compensation), and normalized term −0.04045549, leaving +0.05614525.
X has +0.12705784, −0.11872228 (93.44%) and −0.00544601, leaving
+0.00288955. These use whole trajectories, not only Q>0 episodes;
the active-only viscosity fractions are about 82.23% and 88.65%.
Halving dt changes the whole-trajectory fractions negligibly on
that grid. They are distinct from the numerical residual and do
not represent cancellation of global G. The saved steep spectral
tail shares (M3≈90.58%, absolute N2≈86.0% at their maxima) require
matched spatial refinement before any robust fine-scale inference.

Replay integrates the nested kernels as sampled quadratures and reports
defects against stored L,X. These defects and the original projection,
discretization and tail warnings are kept separate from physical net
terms. No correlation, time lead or finite sampled cancellation is a
proof of either intervention causality or global regularity.
