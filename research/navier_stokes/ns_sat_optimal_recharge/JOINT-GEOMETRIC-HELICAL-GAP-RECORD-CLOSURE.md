# Joint geometric–helical gap closure (includes oppositely helical near-collinear interactions)
24 December 2026. **Exact R³ partial bound.** This enlarges DOUBLE-HELICAL-GAP-RECORD-CLOSURE within the same clean all-high birth remainder. It uses exact receiving-mode energy transfer and the full projected inner tangent; not a new independent dissipative budget.

## 1. Outer triad: retain pressure-compatible geometric cancellation
Take parent a+b+c=0, divergence-free (possibly complex helical) vectors U_a,U_b,U_c. In the exact symmetric convective cubic production P, group the two orderings with the same advecting leg i and other legs j,l. Their joint polynomial is, apart from the common −i and ordered-normalization factor,
    (|k_l|²−|k_j|²) (k_j·U_i) (U_j·U_l).
Indeed k_l·U_i=−k_j·U_i by incompressibility. This is the actual signed energy exchange of the receiving pair. The identity holds with any one vector replaced by a solenoidal tangent, including the pressure-projected generated mode. All three exchanges are retained.

Let a,b be the two unchanged parent legs, c the generated leg and R=max(|a|,|b|), so all parent radii ≤2R. For every choice of i,j,l,
    ||k_l|²−|k_j|²| ≤ C R |ki|,
    |k_j·U_i| ≤ |ki×kj|/|ki| |U_i|,
    |ki×kj| = |a×b|.
Thus each paired term (including the case generated mode c is the low advector) has magnitude ≤C R |a×b| ∏|U| = C R² d_out^g ∏|U| where
    d_out^g=|a×b|/R.
Zeros of ki are harmless in the original paired formula and can be omitted from R³ integrals. This cancellation avoids dividing by the possibly tiny generated wavenumber. It is not a claim that each velocity mode dissipates energy. From the previous helical Vandermonde identity on the same helical parent, the SAME joint cubic form is bounded by C R² d_out^h ∏|U| with d_out^h=|α−β|. Hence we may use the stronger
    d_out=min(d_out^h,d_out^g).
Taking a minimum of two independently verified bounds for the same grouped form does not add their contributions or reuse dissipation.

## 2. Inner pair: retain incompressible geometric cancellation and pressure
Let p+q=c and S=max(|p|,|q|); use inner helical velocity inputs U_p,U_q with eigenvalues ξ,ζ. The exact ordered-symmetric projected tangent has the Lamb form (1/2)(ζ−ξ)Π_c(U_p×U_q), bounded by C d_in^h |U_p||U_q|, d_in^h=|ξ−ζ|. Its equivalent projected convective form is
    −(i/2)Π_c[(q·U_p)U_q+(p·U_q)U_p].
Because p·U_p=q·U_q=0, this is bounded by C d_in^g |U_p||U_q|, where
    d_in^g=|p×q|(1/|p|+1/|q|).
Indeed the pure gradient difference between Lamb and convective formulas is annihilated by the full projection. The bounds also hold after projecting the generated mode onto either helical eigenspace; both eigenspaces remain in the exact sum. Let d_in=min(d_in^h,d_in^g). If the two inner legs are collinear, d_in^g=0 irrespective of helicity sign; if the two outer legs are collinear, d_out^g=0 irrespective of helicity sign. This is the geometry of the actual interactions, not an assumed alignment of arbitrary tensors.

## 3. Combined joint bound and complete radial sum
For the grouped quartic source (as precisely defined in the previous helical note), the magnitude is bounded by
    C R² d_out d_in |U_a||U_b||U_p||U_q|.
Select only the region d_out d_in≤G_*(1+L(r))² for fixed G_*>0, with signs retained through both exact pair and cyclic groupings. This includes all previously closed double-helical-gap terms and enlarges the selection to mixed helical/angular and purely geometric small-gap regions, even if helicity signs are opposite. It does NOT imply the whole quartet source has a fixed sign.

Note the masking can be done at the fully grouped parent-triad / symmetric inner-pair / chosen replacement-slot level: the quantities defining the mask are unchanged by interchange inside either designated pair. The causal high observation kernel depends only on the common parent decay rate. Thus using this mask does not interrupt the exact individual exchange/cyclic identities. As in the previous note, take only the complement of the already paid parent and low-input sectors. Replace the previous helical-only mask by this larger mask (or include its disjoint new extension); never add the overlapping portion twice.

The proof of the dyadic pair sum from DOUBLE-HELICAL-GAP-RECORD-CLOSURE applies unchanged: the joint bound is C G_*(1+L)² R² times the four-mode amplitude; summing inner scale S gives C G_*(1+L)² R Z² at a fixed R. Summing parent R by K≤C min(M^−2,ν^−4/R²) costs Cν^−2/M. Thus
    |Q_joint_gap(t)| ≤ C G_* E0 ν^−3 (1+L(t))².
The full energy clock ν∫Z≤E0 suffices; no extra viscosity reserve, no number-of-bands factor. Original bounds are uniform on every smooth prefix and under unrestricted Fourier integration with fixed initial data. This enlarges the all-high closure, but does not touch the truly broad-radial, non-collinear active region with large combined product gap. Its cumulative signed contribution remains the open obligation.

## 4. Audit
The 24 additional exact rational tests compare ordered and paired outer convective forms and projected inner Lamb/convective forms on actual solenoidal Fourier vectors. Eight collinear cases have exactly zero outer and projected inner contribution; sixteen noncollinear cases have both nonzero. All equality residuals exactly zero. The test removes the purely imaginary common Fourier factor and uses real rational vector components, sufficient to verify the polynomial identities on these finite examples. It is not a time-evolution simulation, a sign theorem, or the continuum proof (provided by sections 1–3).
