# NS R3 Z-COLLAPSE11 — parabolic net-growth occupation and signed near-high Hessian impulse

Research-only sequel to #281, with exact upstream finite CORE/NHC audit of #272. Scope: actual unforced classical incompressible NS on R3, nu>0, smooth finite-energy H^s prefix (s>5/2, sufficient higher regularity on compact interior prefixes). No fixed vortex axis, symmetry, microscopic cutoff or self-similarity assumption. This is a conditional continuation obstruction, not global regularity. Existing main, native registry, proof memory and scheduler unchanged.

## 0. Source-pinned gate, 2026-12-05

PR #272 is open, unmerged, head a1e750dc55f637724ac8ad3f77cca8b60e7af7de. Dedicated run 47557443371 has successful jobs 145790813713 (GENESIS/NEMESIS) and 145790925797 (native CORE/NHC). Both logs actually read. Downloaded artifacts 15948591357 (exact) and 15948189006 (native), ZIP CRC passed, SHA256 respectively 26687bb08658ff0dec62eded6f194f780984ecb1d8a3704f26f9e668b77791f5 and 3e2760cafd8b18c429e3a7252d37c3b97fa840da41393f9b1a436a5e32d7cf8e, matching metadata and logs. Exact original CNF bytes matched across artifacts, task JSON and proposals; original finite table re-encoded independently, task and certificate SHA256 matched. An independent checker (not the NHC implementation) verified the complete 273-variable SAT assignment against 36098 clauses (selected variables 2 and 264, i.e. k=5, s=251), and replayed all 186 RUP additions including empty clause against the 37130-clause capped UNSAT original. Flipped SAT assignment and truncated proof rejected. This is an actual finite native gate with independently replayed certificates, NOT a continuum result. Reproduce with audit_z_collapse01_artifacts.py NATIVE.zip EXACT.zip. No new native solver query is asserted for the analytic lemma below.

PR #281 open/unmerged, head 161c8cab52ea6846985f44e6b65307eb12b0f148, dedicated run 47563303682, job 145809290942 success; log and artifact 15951042267 read, ZIP CRC and SHA256 1e76bb37e9968d2b4deeb22c36b997e419a06cb7e20b92d847e5d96a5d66dd63 verified. 4218 rational comparisons and symbolic identity, not a continuum certificate. #269 head d73c21e5f7c1df75dfb12468230dd03fa0643d21 dedicated 47531392203 success and #259 head 6bf31ef9cfba7cc3dd0e8ed3438a10be36149aee dedicated 47508866280 success, both open and unmerged; these are scoped conditional velocity-level pressure-work research routes, not admitted proofs. They are NOT used as premises below. Active related PRs #272–281, #259, #269–271 and axial-height/vortex-lock campaigns were checked; the following is a distinct drift-diffusion occupancy gate, not a rerun of an existing PR.

## 1. Drift-independent diffusion averaging

Let P(t,s) be the actual scalar propagator of partial_t f+u(t)·grad f=nu Delta f on R3. On compact smooth prefixes it preserves positivity, constants and mass, and contracts L1 and Linfinity by incompressibility and the maximum principle. For all t>s,
    ||P(t,s)||_(L1 -> Linfinity) <= C_N [nu(t-s)]^(-3/2),
    C_N=sqrt(3)/pi^2.
Proof with the unitary Fourier transform: for f in H1 intersect L1, Y=||f||_2^2, m=||f||_1 and arbitrary R>0,
    Y <= c R^3 m^2+R^(-2)||grad f||_2^2,  c=1/(6pi^2).
Choose R^3=Y/(2c m^2). Using the nonincreasing initial L1 bound m0 and Y'=-2nu||grad f||_2^2 gives
    Y' <= -nu (2c)^(-2/3) m0^(-4/3)Y^(5/3).
Integrate to obtain ||P||_(L1 -> L2) <= (3/2)^(3/4)(2c)^(1/2)[nu(t-s)]^(-3/4). The adjoint with reversed time and opposite divergence-free drift satisfies the same estimate, giving L2 -> Linfinity. Compose at the midpoint to obtain C_N. Smooth L1/L2 input suffices by density. This standard Nash-type argument requires no bound on the size of the drift in its constant. For any nonnegative f bounded by A and supported on a measurable set of volume V,
    ||P(t,s)f||_infinity <= A min(1,C_N V/[nu(t-s)]^(3/2)).       (1)
Neither connectivity nor number or orientation of components matters. If A,V are time-uniform suprema, integration yields
    int_s^t ||P(t,r)f(r)||_infinity dr <= 3 C_N^(2/3) A V^(2/3)/nu, (2)
using the exact integral of min(1,(r0/r)^(3/2)) on (0,infinity), equal to 3r0.

## 2. Positive net-growth occupation necessary for every maximum doubling

Define omega=curl u, S=sym grad u, W=|omega|^2, M(t)=||omega||_infinity and
    G=omega^T S omega -nu|grad omega|^2,
    q=G_+/W on W>0, and 0 on W=0.
At zeros G<=0; q is nonnegative, bounded above by ||S|| on compact smooth prefixes, and G_+=qW everywhere. The full vorticity equation implies exactly
    (partial_t+u·grad-nu Delta)W=2G.
Thus W(b)=P(b,a)W(a)+2 int_a^b P(b,s)G(s) ds; the signed source includes full viscous loss, not an imposed model. Let [a,b] be any first doubling window, M(a)>0, M(b)=2M(a), M(s)<=2M(a) throughout. At a maximizer at b (or in the supremum limit),
    3 M(a)^2 <= 2 int_a^b [P(b,s)G(s)](x) ds
               <= 8 M(a)^2 int_a^b ||P(b,s)q(s)||_infinity ds.
No differentiation of the maximum location or vorticity direction, and no nondegenerate maximum assumption. Necessarily
    int_a^b ||P(b,s)q(s)||_infinity ds >= 3/8.
With Delta=b-a, choose q0=3/(16 Delta), A(s)=||(q(s)-q0)_+||_infinity, V(s)=|{x:q(s,x)>q0}|. The low part contributes at most 3/16 by the maximum principle. Consequently
    J(a,b)=int_a^b A(s) min(1,C_N V(s)/[nu(b-s)]^(3/2)) ds >= 3/16. (3)
In particular with A*=esssup A(s), V*=esssup V(s),
    A* (V*)^(2/3)/nu >= 1/(16 C_N^(2/3)).                    (4)
If the high net-growth set is contained at each time in a union of cylinders with total volume <= pi sum_j r_j^2 h_j (h_j full lengths), the same necessary inequality holds using the supremum of that total bound instead of V*. Thus depletion of the total occupied volume relative to the diffusion length sqrt(nu/A*) can exclude doubling, even when instantaneous q is large. Axial height of only one component gives no universal bound; amplitude and collective volume matter. If a finite maximal smooth time exists, M is unbounded by ordinary enstrophy continuation (Z'/2<=M Z; H1 continuation), so arbitrarily late first doubling windows exist. A uniform failure of (3) on all sufficiently late candidate windows excludes blowup. Deriving that failure from NS dynamics remains OPEN. This is a signed Duhamel necessary condition on actual trajectories, not an upper bound on the full time integral of q.

## 3. Signed near-high pressure-Hessian impulse under the SAME propagator

Use the full normalized Poisson pressure -Delta p=partial_i partial_j(u_i u_j). For any smooth speed-source cutoff 0<=chi<=1, zero for |u|<=mu and one for |u|>=2mu (smooth function of |u|^2/mu^2), write tensor T_hi=chi u tensor u and T_lo=(1-chi)u tensor u. Define H_hi=Hess [N*partial_i partial_j T_hi,ij], N=1/(4pi|x|), in the full distributional sense. Define H_hi,far by the ordinary integral of D^4N*T_hi over |x-y|>=R, and H_hi,near=H_hi-H_hi,far. This retains all contact terms and near cancellations. Analogously for low source, H=H_hi,near+H_hi,far+H_lo. Fix any unit endpoint direction e; it need not follow a vortex, and may be chosen separately for each endpoint. Set F_e=-e^T H_hi,near e. The exact matrix equation
    (partial_t+u·grad-nu Delta)S = -S^2+(|omega|^2 I-omega tensor omega)/4-H
gives a signed projected near-high Hessian contribution I_e(x)=int_a^b P(b,s)F_e(s)(x) ds to e^T S(b,x)e. The split uses no derivative of R or cutoff in the evolution identity because the full H is exactly reassembled at each source time. For fixed or sufficiently regular source thresholds and bounded compact prefixes, if F_e<=h0 off its high set and h0>=0, with A_H=esssup_s ||(F_e-h0)_+||_infinity and V_H=esssup_s |{F_e>h0}|, (1)-(2) give the one-sided signed bound
    I_e(x) <= h0 Delta+3 C_N^(2/3) A_H V_H^(2/3)/nu.           (5)
For M0=M(a), A_H=O(M0^2), V_H=o((nu/M0)^(3/2)) and h0 Delta=o(M0), the contribution is o(M0). This gives a precise near-high depletion target and handles arbitrary moving sets and varying endpoint directions. It does NOT control the other terms in the projected strain evolution or the source cutoff itself. The signed speed-band PRESSURE WORK of #269/#259 is a different functional and is NOT inferred from (5). In particular no pointwise or time-integrated identification of the Hessian impulse with their band-work recharge is made.

## 4. NEMESIS: critical scalar model and actual short-time pressure obstruction

A) Scalar assigned family (not NS): tau=T-t, W=tau^(-2) exp(-|x|^2/(2nu tau)). Direct differentiation gives
    (partial_t-nu Delta)W=2W(5/(2tau)-3|x|^2/(4nu tau^2)).
Its positive net-rate set lies in |x|^2<10nu tau/3 and M=tau^-1 doubles indefinitely; int_R3 W=(2pi nu)^(3/2) tau^-1/2, integrable in time. Critical volume and critical amplitude keep the dimensionless occupation product nonvanishing. This is neither a divergence-free vector vorticity nor a solution of NS, and only falsifies inference from the scalar shape and integrable scalar enstrophy alone.

B) Actual short-time signed pressure impulse on arbitrarily small spatial/energy scales: set u0(y)=phi(|y-4e_z|^2) e_z cross (y-4e_z), smooth nonzero nonnegative radial bump supported at squared radius <1. Compact solenoidal data, hence a local actual smooth NS solution. Choose mu>0 small enough that chi u0 tensor u0 is not zero, and R=6. At origin the high source is remote from the evaluation point but inside R, so H_hi,near=H_hi there at t=0. As in the D^4N identity of #281, u0·y=0 and u0·e_z=0, (e_z·y/|y|)^2>=9/25. The kernel contraction is (3-15(e_z·n)^2)|u0|^2/(4pi|y|^5) <= -(12/5)|u0|^2/(4pi|y|^5). With nonnegative chi, the integral is strictly negative. Thus F_e(0,0)>0 for e=e_z. For smooth data and fixed cutoff and R, F_e is bounded continuous on a sufficiently short prefix, converges uniformly to F_e(0) as t->0, and P(b,s)F_e(0) approaches F_e(0) uniformly as b->0 (maximum principle applied to the difference using bounded grad/Delta of F_e(0)). Hence for some b>0,
    I_e(0)=int_0^b P(b,s)F_e(s)(0) ds>0
on an actual NS solution. No numerical integration or explicit certified b is claimed. Rescale at fixed nu via u_l(x,t)=l^-1 u(x/l,t/l^2), p_l=l^-2 p(x/l,t/l^2), mu_l=mu/l, R_l=lR. Exact scaling gives E_l(0)=l E(0), M_l(0)=l^-2 M(0), I_l(0)=l^-2 I(0) on [0,l^2 b]. In particular I_l(0)/M_l(0)=I(0)/M(0)>0 even as l->0. Thus neither arbitrarily small energy nor small near-source radius alone forces small normalized signed recharge across initial data. This is a true short-time existence/scaling statement, NOT a singular trajectory, nor a counterexample to a data-dependent eventual terminal depletion estimate. It is not a claim about a fixed physical threshold mu from #269.

## 5. Reproducibility and admission

New local symbolic/rational replay actually executed: Gaussian source identity, exact Nash constant and integration, 2624 Gaussian sign fixtures, 1024 scale fixtures. Script SHA256 abe7cb0b1f9619856c81edd47978c69b1a7374071e8549fa65cded58e1c658fe. Artifact checker SHA256 d413a79b9ffb5f76bbb599062a869b38ddc12362e09340451da0c77391c5478d. Dedicated CI requested for the new arithmetic only. New native CORE query NOT_RUN; old #272 finite gate independently verified; independent continuum audit PENDING; universal regularity UNKNOWN. No novelty or theorem-memory admission claim. Next genuine proof obligation: obtain terminal bounds on the actual J or depletion product, including pressure/strain and critical-scale collective high source. Standard NS vorticity continuation background: E. Wiedemann, Navier-Stokes Equations, section 4.5; L. Ryzhik, Stanford Math 256B notes, BKM section. The propagator estimate is proved directly above, not invoked as an unverified external theorem.
