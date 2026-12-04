# NS R3 CYLINDER-BRIDGE02 — positive lower and upper local dissipation bounds

Research-only proof obligation #153, #213, #118. Stacked on the exact #210 head dcf0ecd63d7119c8a10a02f1c086a4d06e8ca98b (parent source Git blob 707c562de1a8d4d2f15c873c5f5a5110d8f64c13; exact-head arithmetic run 47285548613 and common CI 47285548622 success). Neither parent #210 nor #213 is assumed independently reviewed or integrated. This is a new **arithmetic handoff adapter**, not a new native-selected experiment or global continuation result. Do not activate it in the registry before reviewed integration. No modifications to parent solver, full residual, checkpoints, schedules, certificates or existing catalogs. The proposed catalog contains a single new case for eventual import into #213, not a second run of its existing catalog.

## 1. Analytic premises and new local bound

Use the whole-space Fourier convention and exact Schwartz localized Taylor–Green family of #210. Fix any one allowed even smooth probability bump, viscosity nu>0, amplitude M>0, and fixed solenoidal smooth finite-energy u0 satisfying B(u0-v0)<=epsilon; keep the same datum throughout. For example, an even probability bump is the normalized product of exp(-1/(1-(16 x_i)^2)) on |x_i|<1/16, extended by zero. The result below holds uniformly over that family and neighborhood; no profile values are sampled.

On the parent strict contraction slab [0,T], T=nu h^2, take B0=W+delta from its full Taylor residual, including the original nonzero initial error. All frequencies are retained. The mathematical premise is the parent analytic estimate B(u(t)-v0)<=B0 throughout the slab; its independent analytic review is still pending. The parent's coefficient majorant computes a full finite defect rather than assuming an infinite Taylor series converges. No next slab or reset is used.

The Frobenius norm satisfies ||grad(u-v0)||_infinity <= B0/4 because s/(1+s)^2<=1/4. The reference v0=M curl(chi A) has frequency support in |xi|<2 and ||v0hat||_1<=7M/4. Here A=curl u_TG/3. The trigonometric reference u_TG=(sin x cos y cos z,-cos x sin y cos z,0) is odd under simultaneous inversion; A and chi are even, A(0)=0, grad A(0)=0, chi(0)=1 and grad chi(0)=0. Thus v0 is odd and grad v0(0)=M diag(1,-1,0) exactly. No symmetry of the perturbed initial field is required. Since grad v0 is even, the Fourier inversion difference uses cos(xi.x)-1. With |1-cos a|<=a^2/2 it gives

    |grad v0(x)-grad v0(0)|_F <= |x|^2/2 integral |xi|^3 |v0hat| <= 7 M |x|^2.

Put r0=nu h, so r0^2=nu T. Let e=B0/4+7M r0^2, L=7M/5-e, H=10M/7+e (using 7/5<sqrt(2)<10/7). If L>0, then on B_r0(0) x [0,T], L<=|grad u|_F<=H. Hence on **every** fixed-center backward cylinder Q_r=B_r(0) x [t-r^2/nu,t], with r<=r0, t<=T and r^2/nu<=t,

    (4pi/3) L^2 r^5/nu <= M_z(r) <= (4pi/3) H^2 r^5/nu.
    D_z(r)=M_z(r)/(nu r).
    D_z(r/2)/D_z(r) <= (H/L)^2/16.

The last constant is independent of r, so this is not inference from a finite sequence of sampled radii. It is an exact consequence of a strict, **finite-time** continuum majorant for the specified neighborhood. At every spatial center the upper bound also holds with H replaced by 7M/2+B0/4, using the full reference Fourier L1 bound; this does not assert a global spatial maximum at the origin. No moving center, T3 transfer or extrapolation to a future singular event.

For the catalog handoff, use the rational volume bounds 4 < 4pi/3 < 88/21. The weaker ratio computed from independently enclosed masses is (22/21)*(H/L)^2/16. Require both the analytic and rational handoff ratios <3/40. The lower bound is essential: a zero lower mass does not certify contraction from upper masses alone. All bounds describe one fixed solution per row, not a family of changing initial data along one trajectory.

## 2. Large-data stress neighborhood

The disjoint eight packets give ||v0||_2*^2 >= 8*(19M/128)^2*64=361M^2/32>9M^2, and ||grad v0||_2*>=3||v0||_2*/2. If epsilon<=M/10^6, the initial errors in the normalized L2 and gradient L2 norms are at most 8epsilon and 2epsilon. Thus ||u0||_2*>2M and ||grad u0||_2*>4M. In physical unnormalized L2, (2pi)^3>216 implies

    ||u0||_2^2 ||grad u0||_2^2 / nu^4 > 864*3456 M^4/nu^4.

Every tested parameter neighborhood lies above both the #213 sufficient product threshold 768 and the #215 sufficient threshold 144pi^4 (<36864). This shows that the local adapter applies outside those sufficient smallness criteria, not that those solutions are globally regular or that no other smallness criterion can apply. In particular for nu=1,M=16,epsilon=M/10^6, order 8, T=1/4194304 and r0=1/2048. The local interval is very short; a new non-resetting slab is needed for continuation.

## 3. NEMESIS: critical profile and delayed-tail controls

Read the external authors' repository on 2026-12-04 at commit ad53419de079eb8f95f60313473374624a348546, dated 2026-11-20, including README, lean/NOTICE and lean/Challenge.lean (blob 0ad1865e8651e1a136d090b9bafbac7f1f666979). The formal theorem assumes a nonzero self-similar solution periodic up to a linear isometry, with decay, or an appropriate weak profile. Its conclusion for compactly supported smooth divergence-free R3 data is conditional on existence of that profile. The README explicitly says that the certificate and the rigorous computation verifying it are not included; it also says the patched package was not rebuilt on assembly. No new release or newer commit was observed. Status CLAIMED/PENDING, no independent Lean build or certificate replay.

For a hypothetical smooth twisted-periodic profile W(s+P,y)=R W(s,R^-1 y), write tau=T-t, s=-log(tau) (a fixed reference time unit can be inserted), u=sqrt(nu/tau) W(s,(x-x*)/sqrt(nu tau)). Direct change of variables yields

    D(r)=integral_0^1 q^(-1/2) integral_{|y|<q^(-1/2)} |grad W(-log(r^2/nu)-log q,y)|^2 dy dq.
    D(r exp(-P/2))=D(r).

Orthogonal twisting preserves ball integrals and Frobenius norms; the stated decay makes the integral finite. If the smooth decaying profile is nonzero, its gradient is nonzero on an open set at some phase; repeated periods and expanding similarity balls give D(r)>0. Such a hypothetical exact profile cannot obey a strict contraction of D at all sufficiently small scales. This is a conditional obstruction to a universal scale-contraction argument, **not** a reproduced solution, nor a claimed local-cylinder result for the compact-data realization theorem. In particular the profile itself need not have finite kinetic energy. The compact-data conclusion in the authors' theorem remains contingent on the missing profile/certificate. The present local gradient-bounded adapter does not contradict it.

Sources: https://github.com/tristanbuckmaster/navier-stokes/tree/ad53419de079eb8f95f60313473374624a348546 ; https://github.com/tristanbuckmaster/navier-stokes/blob/ad53419de079eb8f95f60313473374624a348546/lean/NOTICE ; https://github.com/tristanbuckmaster/navier-stokes/blob/ad53419de079eb8f95f60313473374624a348546/lean/Challenge.lean .

The arithmetic code additionally retains critical plateau M(r)=r and a finite r^5 prefix followed by an r-proportional tail as scalar negative controls. These are NOT admissible NS trajectories, and demonstrate why finite checks without the analytic all-radii premise cannot be promoted.

## 4. Replay and gating

Reproduce: python research/challenges/ns_r3_cylinder_bridge02.py --out cylinder_bridge02_results . The adapter validates parent source Git blob, recomputes parent coefficient and full residual bounds using the parent's independent rational replay, and checks expanded gradient, radius, product, mass and contraction identities. It emits exact rational rows, an isolated one-entry proposed catalog for #213, source SHA256, and summary. The PR-only arithmetic CI is not a native solver run. The same 50 parent parameter/order/error combinations are used, not 50 newly sampled PDE trajectories. Each row generates 17 nested radii and 16 adjacent comparisons for its own same-solution slab. No independent continuum convolution shapes or measured masses have been computed.

An independent local Fraction transcription of the parent recurrence and the new ratio computation was actually executed on all 50 rows before writing this adapter; worst analytic ratio approximately 0.07137232521, below 3/40. At the stress row the analytic ratio is approximately 0.06525262994. CI must still execute the actual committed adapter, source binding and full replay. No NHC theorem certificate, native admission, ledger integration, or arbitrary-data global proof is claimed. Next obligation: independently review #210 and this lemma, then pass the proposed catalog through the existing CORE-gated route for #213 only after compatible integration; carry the full terminal error into the next continuous slab. A small or vanishing local mass on this initial interval does not establish a bound at a possible first singularity of an arbitrary solution. Universal regularity UNKNOWN.
