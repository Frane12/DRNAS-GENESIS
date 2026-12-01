# ORCH18 — adaptive Fourier decomposition on R3

This is a research-only sufficient criterion, not a proof of global regularity
for arbitrary data. It accepts a finite explicit descriptor, not an opaque
velocity field. Unforced incompressible R3, viscosity normalized to 1, same
convolution-normalized Fourier transform and X_j norms as ORCH07–10.

## Input and error accounting

Write the actual initial Fourier field as a finite sum of atoms plus a real
solenoidal Schwartz remainder with a supplied upper bound tau on X_-1.
An atom i has rational orthonormal frame (n_i,p_i,q_i), scale L_i>0,
width 0<delta_i<=1, and amplitude m_i L_i, m_i>0. Its Fourier field is

    m_i L_i f_i(xi) P_xi p_i,

where P_xi is the orthogonal Leray projector. The smooth compact density
f_i is Hermitian (complex signed phases are permitted), int |f_i|<=1,
and its support is in the two opposite oriented boxes

    L_i<=|n_i dot xi|<=2 L_i,
    |p_i dot xi|, |q_i dot xi|<=delta_i L_i.

The pushforward of |f_i| along n_i has density bounded by H_i/L_i.
All these are explicit analytic premises, not facts inferred from the
descriptor or checked for an external raw field. Both transverse
polarizations may appear as separate atoms. Such atom classes are nonempty
for appropriate envelopes. An omitted atom has X_-1 <= m_i, because
|xi|>=L_i and ||P_xi||<=1. For retained subset S the heat reference is
the exact sum of their heat evolutions, and

    epsilon = tau + sum_{i not in S} m_i.

No omitted frequency, atom, or uncertified remainder may be silently dropped.
The empty subset is the small-data control. The finite descriptor parser
checks rational parameters, frames and scope; it cannot establish that an
arbitrary external field satisfies the required density or remainder bounds.

## All ordered interactions

For eta in i and zeta in k, solenoidality replaces the derivative frequency
zeta by eta+zeta. Since |P_eta p_i|<=1, the ratio
|(P_eta p_i) dot zeta|/|eta+zeta|<=1 almost everywhere. Also
|P_eta p_i-p_i|<=delta_i, so the numerator is bounded by

    D_ik = min(3 L_k, L_k [2 |p_i dot n_k|
                 + delta_k (|p_i dot p_k|+|p_i dot q_k|)
                 +3 delta_i]).

Use ||zeta||<=3 L_k. For each of the two relative signs of the boxes,
project their sum onto the coordinate axes and the two rational frames.
For unit e, the center of the projected interval is
(3/2)(L_i n_i +/- L_k n_k) dot e, and the half width is the
sum of L_j (|n_j dot e|/2 + delta_j (|p_j dot e|+|q_j dot e|)).
The maximum positive distance from zero over these projections is a
valid lower bound on |eta+zeta| for the chosen signs. Take the smaller
of the two sign bounds R_ik. If positive, D_ik/R_ik is another upper
bound on the solenoidal ratio.

For any r>0, the integral of |f_i||f_k| on |eta+zeta|<r is at most
min(1,2 r min(H_i/L_i,H_k/L_k)), by conditioning and applying the
axial marginal bound to either packet. On the complement the ratio is
<=D_ik/r. Thus the integrated ratio is bounded by the sum of those
two terms. Minimize over a finite dyadic split catalog and the other
valid bounds, obtaining g_ik<=1. All pairs including self and
overlapping/near-zero output frequencies are retained. This argument
does not assume cancellation of signs or phases.

The exact heat product time integral cap is

    J_ik = m_i m_k L_i L_k/(L_i^2+L_k^2),
    F_ik = J_ik g_ik.

For a retained subset, sum every ordered pair to get J and F.
For rate lambda_ik=L_i^2+L_k^2, take the same explicit comparison
C(t)=sum lambda_ik J_ik exp(-lambda_ik t)/a as ORCH10. The residual
has the corresponding nonnegative F_ik envelope. With H(t)=int C,
the lower bound on H at t>=1/lambda_ik is
h_ik=(5/8) sum_{lambda_jl>=lambda_ik} J_jl/a.
The weighted residual bound is therefore

    W = sum F_ik [2/3 + 1/(3(1+h_ik+h_ik^2/2))].

Here 1-exp(-1)>5/8 and exp(-1)>1/3 follow from 8/3<e<3,
and exp(-h)<=1/(1+h+h^2/2). No output cutoff or sampled
quadrature is used. Take B=2^ceil(100 J/(69 a)) >= exp(J/a),
using ln2>69/100; c=1-b-a must be positive.

## Admission and time control

The strict ORCH07–10 bootstrap admits a reference only if
Xstar=B(epsilon+W)<b. All-time statements are conditional on the
analytic envelope hypotheses, Fourier differential inequality and
standard smooth continuation theorem. On any existing smooth interval
the ORCH17 integration gives

    integral X_1(w) <= min(Xstar,epsilon+F+(J/a) Xstar)/c = Ycap.
    integral X_1(v) <= sum_{i in S} m_i = Vcap.

Set Lclock=Vcap+Ycap, K(t)=X_1(u)/(1+Z(t)). The ORCH17 geometric
bridge yields integral K Z <= Lclock and
1+Z(T)<=(1+Z(0))2^ceil(3 Lclock). This is an upper bound,
not a simulated trajectory, and not a new unconditional theorem.

## Research campaign

For each of eight constructed descriptor families, enumerate all retained
subsets and the eight existing rational (b,a) choices. Reconstruct the
complete directed pair matrix and independently re-evaluate projected
support intervals, heat integrals, marginal split, omitted norm, weighted
terms and strict margins. Native CORE tests full and empty references,
selects admissible rows, improves the clock, and verifies absence of a
strictly better **catalog** row. Explicit near-boundary and broad-data
controls remain UNKNOWN when the sufficient certificate fails.

The eight cases include small mixed broad data, a shared transverse
polarization on oblique axes, three separated scales with arbitrary
rational 3D frames, broad small-mass components eligible for omission,
both transverse polarizations, strong broad overlap, excessive
unresolved remainder and strict equality. The expected admissions and
UNKNOWN controls are regression expectations, not measured results.
Reconstruct five scoped affine consequences per selected reference
and two missing-premise UNKNOWN controls. Replay native certificates,
reject foreign scope/data, lost remainder or pair, and missing receipts.
No CDCL fallback or production proof-memory promotion.

A caller can pass --input with the JSON descriptor schema used in
target.json. This tests that descriptor's conditional sufficient bounds.
For genuinely arbitrary Schwartz initial data one would still have to
construct a decomposition, establish the envelope and remainder
certificates, and prove that some reference passes the strict test.
Finite approximation alone does not ensure admission. All analytic
arguments require independent review, and universal regularity remains
UNKNOWN. The campaign is stacked on ORCH17 and uses the existing
scheduler; it is not an independent recurring workflow.
