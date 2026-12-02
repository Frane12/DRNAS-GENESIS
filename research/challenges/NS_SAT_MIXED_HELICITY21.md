# ORCH21 — mixed helicity, angular alignment and signed residual

Follow-up to ORCH20 #148 (dedicated CI 2/2; 4/7 signed admissions,
3 more than the generic baseline). This is a new conditional whole-space
criterion for explicit cone-shell atoms, not a proof for arbitrary data.
The two original ORCH18/19 UNKNOWN descriptors are preserved exactly.

## Full symmetrized interaction

Unforced incompressible R3, viscosity 1, same Fourier normalization and
X_j norms as ORCH18. An atom has Fourier transform

    m_i L_i f_i(xi) h_i(xi),
    h_i=(P_xi p_i + s_i i (xi/|xi|) cross p_i)/2,

where p_i is a real unit vector, s_i=+1 or -1, and f_i is smooth,
compact and Hermitian with integral |f_i|<=1. It is supported in
L_i<=|xi|<=U_i=L_i(1+w_i), and within the two cones
|xi/|xi| cross n_i|<=d_i around a coordinate axis n_i.
The |f_i| marginal along n_i is bounded by H_i/L_i.
A real solenoidal Schwartz remainder has supplied X_-1 bound tau.
These are explicit analytic hypotheses; the descriptor does not
verify an external raw velocity. Broad radial ranges and narrow
cones admit smooth densities with bounded axial marginals. Full
angular support and thin radial shells also admit radial densities
with the stated marginal caps. The helicity polarization is
solenoidal, Hermitian, norm <=1 and a curl eigenvector.

For a pair of Fourier inputs a,b at eta,zeta and k=eta+zeta,
symmetrize the convection before taking absolute values:

    C = (i/2) P_k[(a dot zeta)b+(b dot eta)a]
      = -(1/2)(s_b |zeta|-s_a |eta|) P_k(a cross b).

The second equality needs the helicity hypotheses; the first applies
to all solenoidal fields. Since a dot eta=b dot zeta=0, both dot
products can be replaced by dot products with k. Split each vector
into its component along k and its perpendicular component.
For unit inputs the projected norm divided by |k| is at most

    (|a_parallel||b_perp|+|b_parallel||a_perp|)/2 <= 1/2

by Cauchy-Schwarz, also for complex inputs. Thus the universal
symmetrized factor 1/2 does not assume favorable helicity or phase.

For normalized pure helical vectors and noncollinear directions,
choose the common unit plane normal e and the transverse unit
vectors t_eta=e cross eta_hat and t_zeta=e cross zeta_hat.
Up to complex scalar phases the unit helicity vectors are
(t_eta+i s_a e)/sqrt(2) and (t_zeta+i s_b e)/sqrt(2).
Writing R=|eta|, S=|zeta| and theta for their angle, direct cross
product and projection give the squared normalized defect factor

    [(s_a R-s_b S)^2 sin(theta)^2
      (|k|^2+(s_a R+s_b S)^2)] / (16 |k|^4).

The formula extends to collinear nonzero outputs by continuity.
At k=0 the derivative output vanishes. It explicitly distinguishes
mixed-helicity nonzero interactions from geometric cancellations:
opposite signs do not by themselves imply cancellation.
Check 56 nonzero-output rational mode configurations and four
zero-output controls, with both helicities and five angles. Native
SAT finds a zero and a nonzero mixed-helicity interaction, and
finite UNSAT excludes violations of the half bound in that catalog.
These algebraic fixtures are not finite-energy R3 solutions.

## Angular improvement on an unchanged descriptor

When two input axes coincide, solenoidality and the two cone
conditions imply |a dot zeta|<=|a||zeta| min(1,d_i+d_j):
the component of a along the common axis is at most |a| d_i,
while the transverse component of zeta is at most |zeta| d_j.
Apply also to b dot eta. When axes differ use the trivial factor 1.
Thus C/|k| has a bound by the input norm product times
D_angle/|k|, where D_angle=(U_i+U_j) alpha/2 and
alpha=min(1,d_i+d_j) for the same axis, 1 otherwise.
This is valid for both helicity signs, not an assumption that
mixed-sign phases cancel. The helical identity independently gives
D_hel/|k| with D_hel=max |s_i R-s_j S|/2 over shell endpoints.
Take D=min(D_hel,D_angle). The low-output product mass is at most
min(1,2 r min(H_i/L_i,H_j/L_j)), by conditioning and the certified
one-dimensional marginal. The minimum radial separation sep is
also a valid lower bound on |k|. A complete bound is therefore

    factor <= min(1/2, D/sep if sep>0,
                  (1/2) min(1,2 r Hmin) + D/r).

Optimize the split radius on the existing dyadic grid. All ordered
interactions including diagonal and near-zero outputs remain.
Use the same heat coefficient J_ij=m_i m_j L_i L_j/(L_i^2+L_j^2),
F_ij=factor*J_ij, weighted Duhamel residual, strict bootstrap margin,
original remainder plus all omitted mass, and dynamic gradient clock
as ORCH17/18. The positive dissipation reserve is unchanged.

Compare three methods on precisely identical descriptors, subset
choices and 13 Young pairs: universal half bound, signed radial
bound, and combined signed/angular bound. Eight new descriptors
give 1326 catalog rows. Expected admissions are respectively
1/8, 2/8, 5/8; actual results must come from CI. Narrow collinear
mixed pair/triple and widely separated crossed mixed scales are
new conditional families; the crossed same-scale and full-angular
mixed narrow-shell controls remain UNKNOWN. The same-sign radial
and small-data controls must not regress. The large unresolved
remainder remains UNKNOWN. The new families can be very narrow
in angle and are not representative of arbitrary data.

## Original UNKNOWNs and next frontier

Re-execute the original two ORCH18 cases with their native decisions.
Do not assign favorable helicities or change their unknown remainder.
Improve their existing pair bound only through the universal
symmetrization: each ordered pair may use min(1/2,(g_ij+g_ji)/2)
since the heat factors J_ij and rates agree for interchanged indices.
Test 130 same-data subset/Young rows. Strong broad overlap still has
diagonal factors 1/2 and any admitted fractional reference would
need each retained mass >3, so F>27/4 and W>9/2, which blocks this
particular bootstrap. The unresolved 1/2 tail has the ORCH19
heat-growth obstruction. Neither statement is PDE nonexistence.
The original cases remain UNKNOWN even if new specialized cases
pass. Need an improved bound for broad same-scale crossed mixed
helicity or a verified decomposition of actual remainder data.

Archive exact arithmetic and native certificates, full ordered
matrices, paired mode catalogs, source-bound scoped proof graphs,
and tamper controls for missing interactions, altered helicity/angle,
zero defect, foreign scope and lost mass. No CDCL fallback,
universal claim or proof-memory promotion. Analytic premises and
continuation argument require independent review, plus parent-chain
integration and actual exact-head CI. Use existing sequential
workflow only.
