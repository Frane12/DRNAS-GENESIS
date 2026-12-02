# ORCH08 — whole-space multipacket interaction ledger

Research extension of the ORCH07 sufficient condition, not a proof of
arbitrary-data regularity. Only R^3, unforced, incompressible, viscosity 1
in the campaign. No torus inference.

## Analytic premises

Use the convolution-normalized Fourier transform and X_j norms from ORCH07.
For each packet i, choose an axial scale L_i>0, direction e_{d_i} from
the coordinate axes, and a transverse coordinate e_{p_i}. The real even
smooth nonnegative density f_i of mass 1 is supported where
L_i<=|xi_{d_i}|<=2L_i and both transverse coordinates have absolute value
<=delta L_i; its axial marginal is <=2/L_i. Such densities exist.
Set the polarization a_i(xi)=e_{p_i}-(xi_{p_i}/xi_{d_i})e_{d_i}
and initial Fourier data M_i f_i a_i, with M_i=m_i L_i.
The velocity is Schwartz and divergence-free, |a_i|<=A=1+delta,
and |xi| lies between L_i and 3L_i. Set
v=sum_i exp(t nu Delta) v_i(0).
All terms of the defect P div(v tensor v) are included.

For each ordered pair (i,k), the time integral of the product of the
two heat amplitude envelopes is bounded by

    T_ik = M_i M_k / [nu (L_i^2 + L_k^2)].

Consequently J=int X_0(v)^2 <= sum_ik T_ik A^2. The residual integral
F=int X_-1(R) is bounded by the sum of ALL directed pair entries.
On the diagonal reuse the scaled ORCH07 near-zero output-frequency
estimate F_ii<=T_ii A [4 gamma A + 3 delta/gamma], delta=gamma^2.
It is scale invariant in terms of m_i. No assumption of cancellation.

For i!=k, the Fourier convolution integrand includes
|a_i(eta) dot zeta| |a_k(zeta)| / |eta+zeta|. Solenoidality replaces
zeta by eta+zeta in the dot product, giving the general bound A^2.
This covers also overlapping supports and arbitrarily small output
frequencies. At exact zero the output is understood by the bound
almost everywhere.

If L_max>=8 L_min, then |eta+zeta|>=L_max-3 L_min>=L_max/2.
Using |zeta|<=3 L_k gives the improved ordered factor
min(A, 6 A L_k/L_max) times A. If both packets share the axial
direction, |a_i(eta) dot zeta|<=3 delta L_k independently of the
transverse polarization, giving the further factor
min(A, 6 A L_k/L_max, 6 delta L_k/L_max) times A.
Multiply these by T_ik. Neither signs nor relative phases are assumed
to cancel. Projection has norm <=1. All finite packet pairs and the
entire continuum of frequencies in them are covered by these bounds.

The ORCH07 condition then applies unchanged:

    (epsilon+F) exp(J/a) < b,  a>0, b>0, a+b<nu.

Choose k=ceil(3 J/(2a)), B=2^k, epsilon=b/(4B); ln2>2/3 gives
exp(J/a)<=B. Check the strict margin and dissipation exactly.
The norm of the initial datum on disjoint annuli (gap>=3) is at least
sum_i m_i/3, since |a_i|>=1 and |xi|<=3L_i. Every allowed perturbation
has X_-1 norm <=epsilon, hence the triangle inequality gives
X_-1(u0)>=sum_i m_i/3-epsilon. Perturbations are real divergence-free
Schwartz data. These are sufficient neighborhoods, conditional on the
analytic premises and standard continuation argument in ORCH07.

For a finite number of fixed m_i, increasing scale separation sends
each off-diagonal T_ik to zero while each diagonal J stays bounded.
Narrowing the individual packets sends the diagonal F to zero. This
suggests a constructive family with mixed directions at arbitrary
finite amplitudes; the finite test does not establish a general cover.

## Protocol

Test small crossed packets, parallel and crossed pairs at matched
amplitudes, stronger crossed pairs, and crossed triples at two
amplitudes. Compare a bounded dyadic catalog of support widths,
separations and the existing Young parameters. Each table includes
all directed pair integrals. Independently recompute from normalized
scale ratios, including exact exponent, all interactions and strict
margin. Native CORE chooses admissible rows, improves lexicographically
(radius first, then smaller separation, then wider support), and
checks the absence of better candidates within the catalog. A separate
query checks unseparated references; failure of this sufficient bound
is NOT a counterexample to Navier–Stokes regularity. Test deletion of
a pair, omission of cross defect, tampered admission and foreign T3
scope; strict equality fails. Use the existing orchestrator, source
pinning and independent Boolean replay, with SHA256-bound evidence.

No new production NHC certificate, no claim of novelty or global
coverage. Analytic premises require independent mathematical review.
The exact rational and SAT audits do not themselves prove the PDE
theorem. In particular very large separation ratios and very small
neighborhood radii may make this result restrictive.
