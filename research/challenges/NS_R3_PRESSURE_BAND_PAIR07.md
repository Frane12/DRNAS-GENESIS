# PRESSURE-BAND-PAIR07 — paired increments, band dissipation and certified kernel tightening

Inactive analytical pre-admission adapter for #153, stacked on #287 exact head 096131f3c3266193eaf57cb3e3f3a20c31d05387 (both exact-head CI checks successful at inspection). #286 supplies the full Newton potential split and constant-offset cancellation; #258/#259 supply the conditional terminal band-dissipation premise. Independent continuum review of those prerequisites remains pending. Domain: unforced classical incompressible NS on R3, positive constant nu, smooth sufficiently decaying finite-energy solenoidal initial data and compact smooth prefixes. No new native query, PDE trajectory, scheduler, main, registry, prior certificate or ledger changes. No novelty or universal regularity claim.

## 1. Exact paired pressure-work cancellation

Write m=|u|, n=u/m where m>0. For fixed L>0 set J_L(m)=int_L^(2L)(m-lambda)_+ d lambda and j=j_L=J_L(m)n, zero below L. Dband=int_L^(2L) D_lambda d lambda, with D_lambda the exact nonnegative viscosity pairing of LOCK24 #259. In particular
    Dband = sum_i int (partial_i u)^T Dj_L(u) (partial_i u) dx,
where Dj_L is the symmetric derivative of the radial vector map. Its radial eigenvalue J_L' is in [0,L] and both tangential eigenvalues J_L/m in [0,L]. Thus Dj_L^2 <= L Dj_L as quadratic forms and
    ||grad j||_2^2 <= L Dband.
There is no artificial reset or evolution of a separately truncated fluid.

Use N_R=chi(|z|/R)/(4pi|z|), p_N=sum_ij partial_ij N_R*(u_i u_j) and p_F=p-p_N, the exact full-source potential split of #286. Define delta_z f(x)=f(x-z)-f(x). The tensor K_R=D^3 N_R is odd and symmetric in the last two indices. By incompressibility and the distributional constant-offset cancellation justified in #286,
    grad p_N(x)=int K_R(z)[delta_z u(x),delta_z u(x)] dz.
Integrate its pairing with -j(x). In the exchanged integral apply (x,z)->(x-z,-z), which has unit absolute Jacobian, reverses the increment but also reverses the kernel. Average the two equal expressions to get the signed identity
    B_L[p_N]=(1/2) int int delta_z j(x) dot K_R(z)[delta_z u(x),delta_z u(x)] dz dx.
At fixed positive R all integrals are absolutely convergent on compact smooth prefixes: near zero use first-order increments and bounded derivatives, j in L1 and the energy estimates; outside zero the support is bounded. The swapped representation also follows directly by L2 translation and Holder. The sign and factor 1/2 are essential. This split retains the entire pressure, including the cutoff annulus. It does not impose a universal local pressure sign. The identity differs from #286's pointwise odd/even symmetrization: here the source and target are exchanged after integrating the work.

## 2. Continuous certified reduction of the near-kernel constant

Use the identical C^3 cutoff chi of #287, with chi=1 inside R, zero beyond 2R, and chi=1-35 q^4+84 q^5-70 q^6+20 q^7 for q=r/R-1 in [0,1]. For s=r/R, define
    A=s^3 chi'''-6s^2 chi''+15s chi'-15chi,
    B=s^2 chi''-3s chi'+3chi.
For e=z/r, the tensor 4pi r^4 K_R acts on vectors v,w as
    T(v,w)=A(e.v)(e.w)e+B[(e.v)w+(e.w)v+(v.w)e].
These formulas keep all cutoff derivatives. For real v!=0 let y=(e.v)^2/|v|^2 in [0,1]. Direct decomposition into the parallel and perpendicular components gives
    |T(v,v)|^2/|v|^4 = B^2+2B(A+4B)y+A(A+4B)y^2.
The diagonal bound extends to the bilinear norm: contract with a fixed unit vector and use the spectral norm of the resulting symmetric real matrix, then take the supremum over that vector. For r<R the sharp norm is 6. In the annulus the above squared norm is a polynomial of bidegree (14,2) on [0,1]^2. Exact rational Bernstein enclosure on the 64 by 16 dyadic rectangular partition yields maximum upper squared bound
    48735043593898820833944549/479615345916448342016 < 320^2.
Each polynomial lies between the extreme Bernstein coefficients on its rectangle, by the nonnegative partition of unity. This is coverage of the entire continuous polynomial parameter domain, not interpolation of sampled jets. Two arithmetic implementations (local affine power-to-Bernstein conversion and global-net de Casteljau midpoint subdivision) reproduce the same exact bound. At q=7/8,y=1 the squared norm exceeds 300^2, providing a negative bound control. The explicit estimate is
    |K_R(z)[v,w]| <= k(r/R)|v||w|/(4pi r^4),
where k=6 on 0<s<=1, k=320 on 1<s<2, and k=0 outside. This improves the old uniform 2754 by factor 8.60625 on the annulus and keeps the sharper interior constant. It concerns a fixed explicit cutoff, not an optimal constant or a global PDE improvement.

## 3. Spherical averaging and a fourth-power increment clock

For z=re define A_{r,e}={x:max(m(x),m(x-re))>L}; delta j vanishes off this set. Define the nonnegative instantaneous functional (normalized sphere measure)
    H_R(t)=int_0^(2R) k(r/R)/r * [mean_{e in S^2} int_{A_{r,e}} |delta_{re}u(x)|^4 dx]^(1/2) dr.
All terms use the actual full velocity, not a projected trajectory. By the translation bound ||delta_{re}j||2 <= r||partial_e j||2, Holder in x and Cauchy in e, and the exact isotropic identity mean_e ||partial_e j||2^2 = ||grad j||2^2/3,
    |B_L[p_N]| <= ||grad j||2 H_R/(2 sqrt(3))
                <= sqrt(L Dband) H_R/(2 sqrt(3)).
In particular Young gives |B_L[p_N]| <= nu Dband/2 + L H_R^2/(24 nu). Retaining the actual grad j norm avoids using the maximum eigenvalue of Dj_L when it is pessimistic. No second spatial derivative bound is required: on a smooth slice ||delta u||4^2 <= ||delta u||inf ||delta u||2 <= r min(2||u||inf,r||grad u||inf) sqrt(G), so H_R is finite there. This is not a uniform-in-time bound near a hypothetical singular event. No bounded rescaled BUC^2 assumption from #287 is used.

For the far remainder take the adaptive R of #286:
    E0=||u(t0)||2^2/2, z=L E0/nu^3, a=int_{m>L}m^2/(2E0),
    d=int_{m>L/2}|grad m|^2/G, G=||grad u||2^2,
    R=(E0/nu^2) z^(-1/3) a^(1/6)d^(1/4).
When a or d is zero, j=0 by the truncated Sobolev argument of #286, so band work and Dband vanish; H_R may be assigned zero. Otherwise R>0 and the complete far pressure estimate gives |B_L[p_F]|<=C nu^4 G/E0. Moving instantaneous radii are only used in exact slice-wise splittings; there is no dropped time derivative in the original equation.

## 4. Conditional relative dissipation gate on ONE trajectory

Assume a hypothetical finite maximal smooth time T of one fixed solution, and the reviewed validity of the LOCK23/24 necessary band-dissipation premise. Let t_L be its first crossing of speed L, with t_L->T. For sufficiently large L, integrate the exact band balance from t_L to T: the initial band storage is zero, terminal band storage is nonnegative, and
    d_L=(1/nu^2) int_{t_L}^T Dband dt >= c1 log(2)>0,
    int_{t_L}^T B_L[p]dt >= nu int_{t_L}^T Dband dt.
Both integrals exist by #259; Dband<=L G, so for each fixed L its integral is finite. The absolute integrated far work divided by nu^3 is at most epsilon_L=C nu/E0 int_{t_L}^T G dt ->0. Set
    A_L=(L/nu^4) int_{t_L}^T H_R^2 dt,
    theta_L=int_{t_L}^T ||grad j||2^2 dt / (L int_{t_L}^T Dband dt) in [0,1].
Using the preceding signed pairing and Cauchy in time gives
    d_L <= sqrt(theta_L d_L A_L/12) + epsilon_L.
If the H_R^2 integral is infinite this bound is vacuous; use the corresponding integral-product form rather than an undefined zero times infinity. On positive finite d_L the actual grad j integral is positive because Dj_L is nonnegative and Dj_L^2 vanishes on exactly its nullspace. Therefore the following relative normalized budget is necessary at a hypothetical singular time:
    liminf_{L->infty} (int ||grad j||2^2 dt)(int H_R^2 dt)
                     /[12 nu^2 (int Dband dt)^2] >= 1,
all three time integrals on [t_L,T). A strict liminf below 1 is sufficient for continuation, conditional on the upstream continuum premise. This allows nonzero or even growing absolute increment budgets, provided the relative pressure-work capacity remains below dissipation. A weaker sufficient gate replaces theta_L by 1. Neither gate is proved for arbitrary data. In particular energy alone does not provide the needed relative upper bound. Under corresponding NS scaling u_s=s u(sx,s^2t), L_s=sL, R_s=R/s, the ratio is invariant: spatial ||grad j||2^2 scales s^3, H_R^2 scales s, Dband scales s^2, time scales s^-2. This calculation is for corresponding radii, not an assertion that the energy-based adaptive R scales the same way across fixed-energy data with ballast. Critical pulses #285/#287 remain adverse controls; no assertion of a real singular solution or of a universal critical rate.

## 5. Evidence, external challenge, and gate status

Exact Python Fraction replay executed locally: 46080 Bernstein coefficients per method, identical exact maximum from a second midpoint-subdivision implementation; 3125 tensor jets, 2401 paired antisymmetry fixtures, 2064 band eigenvalue checks, 19683 angular-matrix identities, 65 scaling cases, and a negative kernel bound control. The computed polynomial enclosure is continuous in its stated finite polynomial domain; it is not coverage of all fluid trajectories. Local source SHA256 8e1ed184e3b62770b195dd64554c7bac5637c1a4f3ccb64ad65a699190b34f9c. The new PR-only workflow is an arithmetic reproducibility check, not a research simulation or native decision.

External Alpoge–Buckmaster repo main ad53419de079eb8f95f60313473374624a348546 and lean/NOTICE checked 2026-12-06: no supplied certificate; no numerical profile reproduced, CLAIMED/PENDING. The relative gate does not rule out a critical nondepleting profile. No T3, forced or fractional inference.

Proposed INACTIVE obligation R3-PRESSURE-BAND-PAIR07-RELATIVE-DISSIPATION, R3_UNFORCED_NU_POSITIVE: derive strict relative subcriticality along an unbounded sequence of velocity bands on every hypothetical finite maximal smooth prefix from full PDE and initial datum, or rigorously falsify it. UNKNOWN. Existing reviewed source integration, native CORE selection without CDCL fallback and independently audited source-bound CNF/model/proof and NHC must precede activation. No duplicate Z-COLLAPSE worker. Independent continuum review PENDING; native_CORE NOT_RUN; universal_regularity UNKNOWN.
