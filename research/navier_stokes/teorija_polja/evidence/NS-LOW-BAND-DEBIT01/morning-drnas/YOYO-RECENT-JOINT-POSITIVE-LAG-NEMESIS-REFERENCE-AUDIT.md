# Pure recent joint signed source: explicit positive-lag periodic witness and R³ localization gate

This probes the actual zero-start recent reference remainder, not an
independently selected tensor at t=0. It is a sign obstruction, not
a bound contradiction: the residual is O(h²) on a short initial lag,
and existing vector heat might absorb it. No universal cumulative
failure or singularity follows.

## Explicit 2.5D Fourier witness
Let horizontal streamfunction ψ=cos(Nx)+cos(N(x+y)),
v=(ψ_y,−ψ_x). In the unit-scale N=1 formulas, ∇v(0)=[[-1,-1],[2,1]].
The horizontal Euler vorticity forcing is
ζ_t=−v·∇ζ=sin x sin(x+y), ζ=−Δψ.
Thus its projected momentum streamfunction is
ψ_F=(1/2)cos y−(1/10)cos(2x+y).
For the actual velocity F_h=(ψ_F,y,−ψ_F,x), the pressure source
tr(∇F_h²) = (2/5)cos y cos(2x+y),
p_F=(1/20)cos 2x+(1/40)cos(2x+2y).
Its Hessian at the origin is
[[-3/10,−1/10],[-1/10,−1/10]].
For a=(-1/4,1),
a·∇v a=11/16>0 and (∇v a)·Hp_F a=−3/160<0.
All signs persist on a small open neighborhood and for vorticity
directions in a small cone about ±a.

Add vertical w=εχ(x,y)sin(K(4x+y)) with smooth bump χ supported
in that neighborhood and fixed ε>0. Its horizontal vorticity
ζ_h=(w_y,−w_x) is mainly parallel to (1,−4)=−4a for K large.
The actual stretching vector B=(∇u)ω has horizontal
B_h=(∇v)ζ_h, B_3=0. Vertical velocity has no effect on horizontal
Euler evolution or planar Poisson source. Consequently total
P=∫ζ_h·∇v ζ_h>0 and
−∫|B|B·Hp_F ω>0 for large K (leading cos² and |cos|³
averages, with lower-order cutoff derivatives). Mean vertical
constant can be subtracted.

## Actual fixed-lag reference and masks
Use the existing affine low-linear-dissipative reference with
zero-start remainder w_rem=u−v_ref, initial v_ref(0)=u(0),
v_ref solves the low linear transport/stretch equation plus
paid remote/asymmetric/safe/angle/very-low-output input masks.
Thus
   ∂t w_rem−νΔw_rem = L_ref(t)w_rem+F_R(u(t)),
where F_R is the complementary actual HH direct forcing.
Recent field c=P_high w_rem. (Here this c is recent velocity,
not compensated scalar.) Fix physical low input/output cutoffs,
far wedge parameters and relative threshold λ as in prior
construction. Choose N sufficiently large, and away from any
dyadic shell boundary: the two base inputs (N,0),(N,N) are
comparable, nonparallel, with nonzero projected interactions
at (0,N),(2N,N), both comparable to the inputs. Therefore they
are strictly outside the far-remote input wedge (whose threshold
grows superlinearly with output), small-relative-input criterion,
small-angle criterion, and very-low-output criterion. Increase
amplitude A so the populated horizontal shells are strictly
unsafe. Thus both nonzero horizontal interactions are in
F_R and above the reference's low output.
For pressure of this newly generated pair, their nonparallel
cross outputs are (2N,0),(2N,2N), again comparable with their
inputs, with sine angle 2/√5 and high output. For N sufficiently
large they lie outside fixed low output, remote-input and
small-angle pressure wedges. Parallel self interactions
produce zero pressure source. Vertical modes may have different
mask classifications but do not enter horizontal forcing or
pressure of z-independent velocities (termwise, k_z=0).

For positive times sufficiently small, the strict populated
shell classifications persist by continuity. The reference
equation's actual Duhamel solution gives
c_h(t)/t → A² F_h, with spatial derivatives; horizontal
2.5D invariance is preserved by Leray projection and masks.
This follows directly by integrating the zero-start remainder
equation: linear terms applied to the remainder tend to zero
in the required lower Sobolev norm, and actual forcing tends
to its initial value. For smooth data and prior relative
diffusion bounds one can take the high-order energy
construction, using strong H^s continuity and bounded map
H^s→H^(s-2); for all relevant horizontal nonzero modes
strict masks ensure the forcing continuity. Fix actual lag h0=t
sufficiently small once, so this is a full positive initial lag,
not an independently specified c at t=0.
Then the pure recent high-output pressure Hessian divided by t²
tends to A⁴ Hp_F. Choose A sufficiently large: P scales A³,
D A², so actual H(0)>0 and remains so for short time. The
positive signed pressure pairing has leading coefficient in
t² proportional to A⁹, whereas the complete pure recent
viscous C(c,c) pairing has coefficient bounded by CνA⁸.
For finite A large and sufficiently small positive lag, the
joint pure recent signed source in the vector-stock derivative
is therefore strictly positive. Positive common clip/stock
coefficient does not alter this sign (choose threshold so
active if studying the clipped derivative). This conclusion
concerns the pure recent source, not the total vector heat
or the stock derivative. No cumulative implication.

## R³ localization and continuity verification
The following verifies the localization for the mathematical
reference masks specified above and the previously established
high-order relative-dissipation reference estimates. It is not
a claim about a different implementation or a numerical run.
Take zero-mean periodic vector potential of the above seed,
u_R=A curl(η(x/R)V), η smooth compact nonnegative. At t=0
the Fourier products are sums of localized envelopes around
the periodic harmonic pairs. For horizontal nonparallel
interactions the strict exclusions above allow dominated
convergence in both convolution variables (bounded masks,
rapid envelope Fourier decay, polynomial derivative weights).
Shell norms containing the fixed populated horizontal
harmonics scale as A R^(3/2), strictly unsafe for large R.
For horizontal self interactions the limiting projected symbol
vanishes; at output 0 the derivative factor removes the
possible multiplier ambiguity. A vertical interaction term's
horizontal part vanishes when k_z=0 and remains o(1) in
weighted Fourier L¹ for localized inputs, regardless of
vertical mask switches, by bounded masks and dominated
convergence. Moreover ∂z of the full localized forcing is
o(1) in Fourier L¹. The parameter selection below ensures the stated strict exclusions uniformly in R. The actual
horizontal initial recent forcing is
A² η_R² F_h+o(1) uniformly with needed derivatives, all
derivative Fourier L¹ norms of the full forcing bounded.
The pressure of the leading forcing is independent of its
vertical component at k_z=0. Its nonparallel horizontal
input pairs have strict pressure-mask exclusions; same
convolution domination gives the pure recent pressure Hessian
of the forcing A⁴ η_R⁴ Hp_F+o(1) uniformly. The leading
positive pressure pairing divided by R³ therefore tends to
a positive constant times A⁹∫η⁹. Pure C term divided by R³
is bounded by C A⁸ (B has compact initial support of volume
O(R³), forcing derivatives Fourier L¹ uniformly bounded).
Actual H(0)>0 for A large by averaging P and D.
This establishes the sign of the leading coefficient for the
specified mathematical mask/reference construction.

Parameter and time-continuity verification:
* Fix physical Λ0,f and low-output thresholds. Choose N large
  enough for all the strict exclusions above; direct far forcing
  threshold grows as output^(13/2), asymmetric/very-low output
  powers are 2/3, and safe small-angle threshold tends to zero
  at large Q. The extra recent C high-output angular slices (thin
  sin or cos wedges) likewise do not contain the fixed-angle
  cross pair; their actual C contribution is merely bounded in
  the A⁸ estimate. For the relative smallness parameter choose
  λ_R=λ_* 2^-j(R) ≤ λ_* as small as needed for the prior
  energy-dependent relative-diffusion bounds. Dyadic shell endpoints
  then keep the same phase: choose λ_* so none of the relevant
  horizontal harmonic magnitudes is a boundary. This choice
  exists because only countably many values are excluded.
  Decreasing λ_R only strengthens the strict asymmetric, small-angle
  and very-low-output exclusions of these harmonics. For all
  large R the horizontal shells are unsafe (their L² norms grow
  as AR^(3/2), and shell scales are unchanged). After selecting
  large finite R and fixed A, pick a sufficiently small admissible
  safe threshold ε_safe avoiding the countably many equalities
  Q_n^1/2 ||u_n(0)||₂=ε_safe ν. This ensures strict initial
  classification for every shell. This threshold selection does
  not affect the already guaranteed unsafe main horizontal shells.
* Under the previously established high-order reference estimates,
  the smooth initial data yield v_ref∈L²_t H⁶_x and
  ∂t v_ref∈L²_t H⁴_x on a short interval by the relative
  operator bounds, low-coefficient estimates and energy method.
  The Hilbert-triple continuity lemma gives v_ref∈C_t H⁵_x
  (same for the smooth actual u), hence w_rem→0 in H⁵.
  All reference linear operators map H⁵→H³ with uniform
  bounds on that short fixed window, including diffusion.
* The actual complementary forcing is continuous at t=0 in H³.
  For fixed data, each safe label converges to its initial value
  because each shell L² norm is continuous and strict there.
  All other masks are fixed in the initial window or have
  continuous thresholds; equality surfaces of their frequency
  inequalities are null. Dominated convergence applies to the
  masked Fourier convolution using the positive weighted absolute
  convolution majorant in L². Changes in u(t) itself are
  bounded by the same uniform H⁵×H⁵→H³ bilinear convolution
  estimate (first-order source symbol bounded by C(|p|+|q|),
  standard weighted Young inequality with Fourier L¹ from
  Sobolev H²). Thus integrating the actual zero-start equation
  gives w_rem(t)/t→F_R(u(0)) in H³. The recent projections
  preserve this convergence by L² multiplier bounds and
  dominated convergence at any moving boundary. On the initial
  time interval reference starts at 0; its fixed physical
  parameters do not depend on h0 as long as t≤h0, so choose
  h0=t>0 sufficiently small once.
* Masked pressure Hessian and C bilinear products are continuous
  H³×H³→L² for these bounded masks: absolute Fourier convolution
  majorants of first derivatives (pressure source) or second
  derivatives (C source) correspond to products of fields in
  H¹⊂L⁴, hence L² by Hölder. The pressure Hessian order-zero
  multiplier is bounded. Dominated convergence handles masks
  with fixed parameters and null boundary surfaces as thresholds
  converge. Pair these strongly convergent L² products with
  the actual B-weights |B|Bω or |B|B in L², continuous in
  time by smooth actual flow. Therefore the strict positive
  initial leading t² joint source coefficient indeed persists
  at some fixed positive full lag h0, on the one actual
  smooth compact forward trajectory.

This verifies a full-space positive sign witness for the specified
reference with freely chosen admissible fixed physical parameters;
it does not assert positivity for every preassigned lag h0 or
different mask definitions. In particular no cumulative bound
or remaining-heat absorption is contradicted: the source is
O(h0²) as the chosen lag shrinks, while the initial vector
heat can be nonzero.

No DNS, independently specified pressure/viscosity tensor,
negative time, same-flow cumulative blowup or regularity claim.
