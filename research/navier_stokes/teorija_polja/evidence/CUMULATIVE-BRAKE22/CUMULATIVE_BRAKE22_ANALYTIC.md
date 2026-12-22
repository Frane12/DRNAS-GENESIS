# CUMULATIVE-BRAKE22 — record clock requires a recharge budget

Use SELF18 conventions for smooth unforced 3D NS:
E=||u||²/2, Z=||ω||²/2, P signed stretching, D=||∇ω||²,
H=P−νD=Z', dτ=Zdt, F=H/Z² and A=H'/Z³ (physical H').
Then the signed identity is F_τ=A−2F². For P>0,
G=P⁴/(Z²D³), y=νD/P, the identity is
G y³(1−y)=ν³ F, not ν³H/Z³. The use of F_+ in growth
estimates does not license throwing away signed P, D′, or
pressure terms within A. At F=0 the positive-part chain rule
is an a.e. derivative statement; a right derivative at a
transversal crossing is max(A,0).

## A joint first-passage criterion, strictly localized in time

Let r(τ) be the running record of log(Z/Z0), with Z0>0.
On its advancing set B we have dr=F dτ and F>0 a.e. The
first-passage area formula gives ∫dr/F_*(r)≤E0/(2ν).
Instead of imposing F_τ≤aF+b everywhere, require it **only on B**.
This alone does not close anything; it misses recharging in
open off-record gaps. For completed gap components
(α_j,β_j) of {log(Z/Z0)<r}, independently control the sum of
positive endpoint recharges

    Σ_[β_j≤first_hit(r)] [F_+(β_j)−F_+(α_j)]_+ ≤ C0+C1 r.

Only partial histories up to every first passage count, not the
signed sum after later peaks. A uniform signed upper bound of
the same partial sums would also suffice if eventually negative
gaps are possible in the chosen partition. On the record-set
rest (record equality but no advance), F_+'=0 a.e. by the
level-set derivative property. At a first hit the trajectory
is not inside an unfinished off-record gap. Thus integrating
F_+' on B and on completed gaps gives

    F_*(r) ≤ F(0)_+ + a r + b E0/(2ν) + C0+C1 r.

Consequently ∫dr/F_* diverges if arbitrarily high records are
reached, contradicting finite energy clock. This proves a
sufficient record+recharge condition with no demand for
finite global J+ or pointwise sup G. More generally, replacing
the pointwise B estimate by a cumulative upper bound on the
positive excess ∫_B [A−2F²−aF−b]_+dτ≤C2+C3r works identically.
None of these conditions is asserted to follow from energy alone.

### Physical gate at a recharge, and why it is not automatic

At both endpoints of a completed off-record gap the level Z is the
same z_j. The positive endpoint recharge is bounded by

    [ΔP − νΔD]_+ / z_j².

In physical time on this gap, let N_D be full signed D production,
k(t,s)=exp(−2ν∫_s^t L/D) and T_P=Q_S−Q_H+νQ_ν. Then the
numerator can be computed without assuming monotonic gradient growth:

    ΔP−νΔD = ∫ T_P
             +ν(1−k(tβ,tα)) D(tα)
             −ν∫ k(tβ,s) N_D(s)ds.

Pre-return pressure/stretch supply must be compared with the
**surviving** signed gradient stock, including negative transport
and loss of the initial D. Crucially, a bound on the endpoint
sum must come independently from these forcing and attenuation
channels (or geometric estimates), not from substituting measured
F endpoints and declaring them bounded. The finite energy identity
does not bound positive gap recharge; complete gaps have ∫F dτ=0
regardless of their changes in F. A disappearing terminal residual
or a sampled interval of successful cancellation cannot certify
this linear-in-record envelope.

The bounded exact phase potentials from the second-wave note offer
a separate sufficient route, retaining recharging and all signs:
for z=[log(P/(νD))]_+, φ=e^(−3z)(1−e^(−z)),
F_1(z)=∫₀ᶻφ≤1/12 and F_2(z)=∫₀ᶻφ²≤1/168, and
(F_m)_τ+cν^(3m)F_+^m=1_(z>0) φ^m(cG^m−(log y)_τ).
m=1 controls positive log Z and m=2 controls J+ if the weighted
shortfall is independently integrable. This phase clock is
not inferred to control the gap endpoint sum; it is an
alternative conditional explanation of what must be proved.

## Exact limitations

1. **A frontier-only brake is insufficient even when F_τ≤0
on all advancing times.** In a scalar relaxation let
q=log(Z/Z0), and make block n start at running record n
with F=0. In the first piece set q=n−s²(1−s), 0≤s≤1,
then in the second set q=n+s−s²/4, 0≤s≤2, where each
piece has dτ=ℓ_n ds, ℓ_n=2^(−n). The pieces join with
continuous F=q_τ, and each block ends at a new record n+1
with F=0. The whole first piece is off record, recharging
to F=1/ℓ_n at the previous record; the advancing piece
has F_τ=−1/(2ℓ_n²)≤0. Yet r tends to infinity on a
finite clock Σ3ℓ_n=6, while the actual energy loss is finite
and can be paid by taking E0 sufficiently large. Positive
F is O(Z) since q≥n−4/27 and F≤2^n, so this even meets
a cubic scalar Z growth ceiling. The history is piecewise
smooth; it is an exact scalar relaxation, not an NS trajectory.
It disproves omitting gap recharge from an argument that only
controls the advancing times.

2. **No energy-only constants in the affine pointwise target.**
Use the known compactifiable active periodic seed
u=(cos y,0,cos x+sin(x+y)) at ν=1/16. Exact period means
give F=1/16 and F_τ=3/8>0. The compact cutoff from ENERGY16,
including the pressure shell estimate, preserves positivity
of the signed normalizations. NS spatial scaling subsequently
sends F→λF and F_τ→λ²F_τ while E→E/λ. Thus constants
(a,b) depending only on ν and an energy ceiling cannot work.
An exact fixed-initial-energy variant adds a disjoint
adjusted background; its cross-pressure contributions are
lower order by the separated Hessian estimate in SELF18.
This compares different data and does not disprove estimates
depending on the full fixed datum or finite cumulative
control on one actual flow.

The new record+gap control is a rigorous sufficient criterion,
not a solution. The included checks provide exact rational
algebra and the finite scalar construction; no new DNS or
SAT search is performed.
