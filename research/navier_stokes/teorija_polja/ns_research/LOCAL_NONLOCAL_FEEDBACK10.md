# DRNAS LOCAL–NONLOCAL FEEDBACK10

[Buaria, Pumir & Bodenschatz (2020)](https://www.nature.com/articles/s41467-020-19530-1)
observe weakening of strain from intense vortices in forced,
statistically stationary periodic DNS. We reuse the precise
local/nonlocal split, not a purported theorem for unforced R³.

## Exact fixed-radius reduction

For smooth decaying incompressible R³ flow, let S_far be the part of
the strain singular integral from distances greater than fixed R>0.
The strain kernel is a trace-free angular second derivative of the
Newton potential; averaging the potential over a ball gives its
unmodified exterior value and a radial quadratic inside. The
interior Hessian is isotropic and cancels in the strain kernel.
Thus S_far is exactly the ball average of S, with Fourier multiplier

    m(q)=3(sin q−q cos q)/q³, q=R|k|, m(0)=1.

S_near=S−S_far. Define B_near=∫ω·S_nearω and likewise B_far.
These are signed additive terms; neither the radius split nor the
difference between nested radii changes D=ν||∇ω||². The pressure
Hessian and Reynolds/viscous boundary terms in moving volumes are
separate. Pointwise as R→0 at a smooth fixed state,

    S_near=−R²ΔS/10+O(R⁴).

Its leading stretching term has opposite sign to the corresponding
ν∫ω·ΔSω viscosity term in B', but analytical control of remainder
near an extreme would require derivative bounds not assumed here.

With Z=||ω||²/2 and C=√(3/(4π)), Cauchy and ||S||₂²=Z give

    ||S_far||∞ ≤ C R^(-3/2) √Z,
    |B_far| ≤ 2C R^(-3/2) Z^(3/2),
    ∫_0^T |B_far|²/Z³ dt ≤ 3T/(π R³).

This is unconditional on a fixed-radius smooth prefix and does not
assume bounded maximum vorticity. By H_+≤(B_near−D)_+ + |B_far|,
Minkowski in dt gives J_+^(1/2) ≤ J_near^(1/2)+√(3T/(πR³)),
where J_near=∫ (B_near−D)_+²/Z³ dt. In particular if near does not
exceed D, the full J obeys the far bound directly. A shrinking radius
needs a separate independent ∫R(t)^−3 dt estimate; replacing R
by a resolution- or peak-dependent core radius invalidates this
uniform proof route. These use R³ volume measures, not torus average
normalizations.

A stronger geometric hypothesis illustrates the missing step. The
near contraction in Biot–Savart is dominated by
C r(x)² ∫_(|z|<R) r(x+z)|ξ(x)×ξ(x+z)|/|z|³ dz.
If the angle factor is ≤K(t)|z|^(1/2) on every contributing
nonzero pair, the fractional integral L²→L³ and Sobolev
interpolation give |B_near|≤C K Z √M1. Young, the far bound,
and ∫Zdt≤E0/(2ν) give continuation if ∫K²Zdt<∞ up to finite T.
Indeed d(log Z)/dt ≤ C K² Z/ν+C_R √Z, and √Z is time-integrable.
This is a conditional route, related to established coherence
criteria such as [Constantin–Fefferman (1993)](https://iumj.org/article/3627/).
The required angle/control on an actual extreme trajectory is not
proved here; this is not a new unconditional geometry theorem.

## Rational witnesses and authenticated field replay

For the pinned STORAGE02 13-state adverse catalogue the script
computes exact trilinear Fourier coefficients by |k|² and encloses the
multiplier with an alternating rational series at four fixed radii.
Reversing the initial velocity reverses B_near and B_far and leaves
D invariant; no time reversal or new SAT invocation is implied.
A separate ABC Beltrami control curl u=u has global B=0 by
⟨u,u·∇u⟩=0, but local stretching +3 at the origin and −3 at
(π,π,π). Since this field has one |k| shell, both nontrivial
split pieces retain the corresponding local signs. Thus perfect
alignment does not establish a nonpositive local source. Ordinary
velocity-vorticity helicity changes under a Galilean boost
locally; the archive uses velocity relative to its whole-box mean.

Run 49753901034 retains only four Fourier states, indices
0,164,238,288 at archive turnover times 0,6.8333,9.9167,12,
all from one ν=.015, Re=960 Taylor–Green periodic trajectory.
The two inputs were validated against GitHub SHA-256 digests
4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739
and 0a25e1040805c9071a2550a58b12af06f3b3baabcdc618acd89b53f7c4da40ee.
Use R=.25,.5,1,2 in the same 2π-box physical/radian length
units. Reconstruct on the base 96³ and padded 128³ quadrature
using the *same* spectral fields; this is not spatial evolution
convergence. Report signed global and top-one-percent enstrophy
density/core-complement budgets and separate 50%, 70%, 90% of peak-amplitude masks; report their volume and enstrophy fractions and effective vorticity volume fraction <|ω|²>²/<|ω|⁴>. Unlike the fixed-percent mask, these volumes may change across saved states. Include all viscous pieces, plus
pressure trace/deviatoric at padded nodes only and near-zero
unresolved split. The instantaneous core is not a material
domain. Its regional storage/time derivative or moving boundary
flux is not inferred. Annuli telescope linearly in signed B,
not in squared positive doses. Four snapshots cannot establish
a time-integrated near bound or causal feedback.

Under whole-space NS scaling R→R/λ, Z→λZ, B_near and B_far→λ³,
J_+→λ and T→λ^-2, so T/R³ has the correct scaling.
The mechanism to establish is a same-trajectory, noncircular
bound on accumulated positive *near* excess, including inactive
recharge. None of the archive signs establishes that bound.
