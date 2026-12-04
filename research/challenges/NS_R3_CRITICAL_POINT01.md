# Critical spacetime concentration on the whole space

We consider unforced incompressible 3D Navier–Stokes on R³, ν>0, smooth rapidly
decaying solenoidal initial data, and the smooth solution up to its maximal
existence time. The goal is to detect concentration at any center z=(x,t).
The proposed open lemma concerns repeated concentration in one solution across
scales. Each fixed center is held still while its cylinders shrink.

## What is compared

For Q_r=B_r(x)×(t−r²/ν,t), put M_z(r)=∫_{Q_r}|∇u|² and
D_z(r)=M_z(r)/(νr). These are unnormalized spatial and temporal integrals.
D is invariant under Navier–Stokes similarity and reduces to the usual
dimensionless dissipation at unit viscosity. For a suitable weak solution the
Caffarelli–Kohn–Nirenberg interior criterion gives regularity at z if
limsup D_z(r) as r→0 lies below a universal positive threshold. See
[Miao and Wang, §1, condition (1-3)](https://msp.org/pjm/2017/288-1/pjm-v288-n1-p10-s.pdf)
for the normalized criterion. No numerical value of the threshold is assumed.

At r_j=r0/2^j the normalized change over m halvings is exactly
2^m M_z(r_{j+m})/M_z(r_j) when the denominator is positive.
If M vanishes on an outer cylinder, it vanishes on its subcylinders.
For any one center it suffices to find m>=1, θ<1 and J so that
M_z(r_{j+m}) <= θ 2^(−m) M_z(r_j) for every j>=J.
Iteration gives decay of D on each of the m residue classes.
For r between r_{j+1} and r_j, positivity yields D_z(r)<=2D_z(r_j).
Thus D_z(r)→0 over all radii. The premise is sufficient and can be
stronger than the CKN criterion. Even a plateau below the CKN threshold
would be compatible with regularity. Allowing m>1 admits intermittent growth.

The open issue is to deduce all-scale control from the PDE for every possible
first singular event for arbitrary admissible data, or to obtain a different
sufficient continuation estimate. Geometric iteration alone gives no such
premise. Positive lower and upper mass bounds at finitely many scales generally
allow incompatible finer-scale continuations. A scalar mass model is not a
Navier–Stokes counterexample. Pressure-mediated flux and viscous transport
must be retained if a new closure uses local kinetic-energy transport.

## A usable analytic baseline for arbitrary initial data on a short interval

Set U=||u||₂², Y=||∇u||₂², X=||Δu||₂². U is nonincreasing by the energy
identity. In the unitary Fourier convention, Cauchy–Schwarz with weight
A|ξ|²+B|ξ|⁴ gives

    ||u||∞² <= (2π)^(-3) (A Y + B X) · 2π² / sqrt(A B).

The integral of the reciprocal weight is
4π ∫₀^∞ (A+Bρ²)^(-1)dρ. Minimizing with A Y=B X gives
||u||∞ <= c (Y X)^(1/4), c=1/sqrt(2π). Zero norms give the trivial solution.
Testing the original PDE against −Δu eliminates the pressure by solenoidality
and bounds the full convection term by ||u||∞ sqrt(Y X). Hence

    Y'/2 <= −νX + c (Y X)^(3/4) <= 27 c⁴ Y³ / (256 ν³).

The last coefficient is the maximum over X>=0. As π>3, Y'<=3Y³/(512ν³).
If Y(0)<=B0 with B0>0, integrating the scalar inequality gives Y<=2B0
through T0=64ν³/B0². The standard H¹ local strong existence and continuation
criterion for smooth data on R³ extends the solution through this interval.
For every x and every backward cylinder contained in it,

    M_z(r) <= (r²/ν) 2B0,      D_z(r) <= 2B0 r/ν².

The bound applies to all centers despite requiring no local samples. Its
duration depends on the initial norm and viscosity.

## A sufficient all-time test for specified data

Integration by parts gives Y²<=U X. For Y>0 the same nonlinear bound yields

    Y'/2 <= X [−ν + c (U Y)^(1/4)].

If upper bounds U0>=U(0), B0>=Y(0) satisfy U0 B0 < 36ν⁴, then
c(U0 B0)^(1/4)<ν because (2π)²>36. Continuity, U(t)<=U0 and the negative
derivative at any first crossing of B0 imply Y(t)<=B0 throughout the
maximal smooth interval. Strong continuation makes this interval global.
The zero datum is handled directly. Thus D_z(r)<=B0 r/ν² on every backward
cylinder after the initial time. This is a conservative classical small-data
argument; failure of its sufficient test leaves the large-data question open.

For the whole-space field w=e^(−|x|²/2)(x(1−z²), y(1−z²), z(x²+y²−2))
from [FEEDING-OBSTRUCTION02](https://github.com/Frane12/DRNAS-GENESIS/pull/211),
let u0=a b^(3/2) w(b(·−x0)), b>0. Direct Gaussian moments give div w=0,
U(w)=7π^(3/2)/4<10 and Y(w)=63π^(3/2)/8<44. They can be reproduced by
integrating each monomial against exp(−|x|²), using normalized even moments
(2k−1)!!/2^k in each coordinate and zero odd moments. Hence U0=10a²,
B0=44a² b² are rigorous rational enclosures. At ν=b=1, a=1/2 gives U0 B0=55/2<36,
Y<=11 and D<=11r for all times. At a=1 the same test instead gives
T0=4/121 and D<=88r on that prefix. No approximation to a trajectory is used.

## Refinement using incompressibility and the existing energy–enstrophy quotient

For each unit vector e use solenoidality in the Fourier estimate above.
Only P(ξ)e contributes to e·u, with P=I−ξ⊗ξ/|ξ|². The spherical mean of
|Pe|²=1−(e·ξ/|ξ|)² is 2/3. With the same radial weight, the squared bound
for |e·u| gains exactly 2/3, uniformly in e and x. Taking the supremum yields
c=1/sqrt(3π). Thus c⁴<1/81, Y'<=k Y³/ν³ with k=1/384, and the interval
through which Y<=2B0 increases to 144ν³/B0². The immediate enstrophy cap
Y<=B0 for all time holds whenever U0 B0 < 81ν⁴.

Apply the quotient method of [ENERGY-PRODUCT37](NS_ENERGY_PRODUCT37.md) with
these normalization conventions and the new constant. Write P0=U0 B0,
P(t)=U(t)Y(t), L=1−P/(768ν⁴). The energy equality U'=−2νY gives

    P' <= −2νY² [1−P/(768ν⁴)] = −2νY² L,
    L' >= k Y² L/ν³.

For P0<768ν⁴, L starts strictly positive and stays positive on each existing
smooth prefix by the integrating factor inequality. The quotient rule then
gives (Y/L)'<=0. Since L<=1, Y(t)<=B0/(1−P0/(768ν⁴)) up to the maximal
smooth time. This uniform bound gives strong continuation for the specified
datum, including the range where Y can grow transiently. It also bounds
D_z(r) at every center by this same cap times r/ν². The worker first tries
the immediate enstrophy cap, then the quotient estimate, then the longer
finite-prefix bound. No claim is made at the strict product threshold by
the quotient argument. The constant 768 is sufficient and need not be sharp.

For the full amplitude reference field at a=b=ν=1, P0=440 gives
Y(t)<=44/(1−440/768)=4224/41 for every time. The earlier finite-prefix
bound 88 remains tighter on its stated short interval. For the half amplitude
the immediate cap 11 remains preferable. At a=2, b=ν=1 the improved
test yields prefix T=144/176² and D_z(r)<=352r on contained cylinders.
In the unchanged 36-row catalog 12 satisfy the immediate cap, 9 more
satisfy the quotient criterion, and 15 receive a finite prefix. The
first baseline replay is preserved separately for comparison.

## Reproduction and data handoff

The registered plan and execution pin the worker source and the controller's
catalog. New cases extend research/inputs/ns_r3_critical_point01.json.
A gaussian entry has id, kind, nu, amplitude and concentration. A cylinders
entry has id, kind and a data object following the benchmark input written
by the worker. Use one solution per dataset, fixed Cartesian centers and end
times, uniform dyadic radii, and integer or rational-string enclosures for
the unnormalized masses. Describe data provenance in source. Input hashes
identify bytes; validity of supplied physical enclosures requires external
review. A sampled maximum refers only to the supplied centers at the common
finest scale. Upper bounds alone do not measure where a vortex peaks.

    python research/challenges/ns_r3_critical_point01.py --catalog research/inputs/ns_r3_critical_point01.json --out results
    python research/challenges/test_ns_r3_critical_point01.py --replay results

For interval data, propagate upper bounds inward and lower bounds outward
using nesting. For each block compute an upper bound on its normalized
multiplier, capped by the nesting bound 2^m. A zero outer mass makes the
mass inequality vacuous. Report all centers whose finest-scale upper bound
reaches the largest lower bound. Overlap can leave several candidates.
Independent arithmetic controls exercise the Gaussian norms and clock,
scaling, intermittent growth, a critical plateau, a delayed tail, zero
mass, and feasible interval chains. Analytic peer review remains open.
