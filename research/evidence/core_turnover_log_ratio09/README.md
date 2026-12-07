# TURNOVER-LOG-RATIO09 — 2026-12-07

Scope: unforced incompressible NS, fixed nu>0; analytic assertions below assume smooth Sobolev solutions on regular prefixes. Periodic experiments are not R3 solution certificates. No production registry or main changes. Base 56e1bdd92b852f9004587cd2f84b4298e5c107bd; native workflow commit 03a5386a985587936496b50a86935e632183f086.

## Verified numerical reference, nu=.08

Source https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47889652561. Same normalized-volume periodic initial field u0=-(1.2 sin z,4 sin x,4 sin y+4 sin(x+y)). At t=.76 (near but not exactly at the interpolated peak):
| N | dt | peak | R_Z | Pdot/P | Qdot/Q | log ratio slope | relative continuum-vs-Galerkin derivative defect |
|---|---|---|---|---|---|---|---|
|32|.005|.7588504361711591|.9973414444516365|-.2015259743110648|2.120409681492665|-2.32193565580373|.09025402034241031|
|48|.005|.7587895195608823|.9972129251328443|-.15900748730127276|2.152715043856648|-2.3117225311579204|.004807198906786858|
|96|.0025|.758789089993664|.997206934931751|-.15726707197936038|2.1541128053153193|-2.3113798772946796|8.434536175804326e-8|

On 96^3, P=77.99919435822936, Q=977.7207671992327, Pdot=-12.266704913467777, Qdot=2106.1208246465853. The contribution -Qdot/Q is 93.196% of the total negative log slope in this sample (additive attribution, not a causal intervention). Fdot_Galerkin=-180.7563708851946, Fdot_continuum_at_sample=-180.7563556392331. Energy residual as logged 1.552196857890209e-5. This is diagnostic consistency on a discrete solution, not an enclosure of continuum error. 256^3 was still running when checked; not duplicated. No new moving-core/near-far geometry diagnostics in this iteration.

## Exact identities and an energy condition

Let E=||u||_2^2/2, Z=||omega||_2^2/2, Q=||grad omega||_2^2, P=int omega^T S omega, F=P-nu Q, ell^2=2Z/Q. Then E'=-2nu Z, Z'=F and int_0^t EZ/nu^4=(E(0)^2-E(t)^2)/(4nu^5). R_Z=P/(nu Q) whenever Q>0. Log R_Z is used only when P>0. (log R_Z)'=P'/P-Q'/Q and at R_Z=1 it equals F'/(nu Q). On every nonzero interval (log Z)'=2nu(R_Z-1)/ell^2; finite integral of its positive part excludes enstrophy blowup by standard H1 continuation.

On P>0 set eta=P/(Z^(3/4) Q^(3/4)); standard Sobolev interpolation and ||S||_2<=||omega||_2 bound eta by a universal constant. On R_Z>1 the exact growth identity is
Z'=(eta^4/nu^3) Z^3 g(R_Z), g(r)=(r-1)/r^4.
For r>=1, 0<=g<=27/256 and the maximum is at r=4/3. Proof:
27r^4-256r+256=(3r-4)^2(3r^2+8r+16).
This 4/3 is a maximizer of the ratio factor in this normalization, not an identification with CLOCK07's independent threshold.

Define b(t)=eta^4 g(R_Z) on R_Z>1 and b=0 on F<=0 (also avoid log at P<=0). For disjoint successive doubling intervals I_k=[t_k,t_{k+1}] with Z(t_k)=Z_k>0 and Z(t_{k+1})=2Z_k, define B_k=int_{I_k} Z b dt / int_{I_k} Z dt. Since (−1/Z)'=Z'/Z^2<= Z b/nu^3, integration yields
Delta E_k >= nu^4/(Z_k B_k).
The bound is an equality if F>=0 throughout, with b given above. Hence any finite-time enstrophy explosion with finite initial energy must have sum_k 1/(Z_k B_k)<infinity. If one proves Z_k B_k<=C(k+1) for all sufficiently large k on actual NS trajectories, the harmonic lower bound excludes blowup. This latter premise is OPEN; finite constraints do not establish it. Direct log slope alone cannot supply it.

## Countercontrol to monotone log-ratio closure

nu=1, T=1, x=(1-t)^(1/4), C>0:
E=1+8 C x, Z=C/x^3, R_Z=1+x^2, Q=3 C/(4 x^9), P=R_Z Q.
Then E'=-2Z, Z'=P-Q, eta^4=3(1+x^2)^4/(4C^2) <=12/C^2. For C>=1, EQ>=2Z^2. Choose C large for any fixed positive upper bound on eta^4 and to avoid an arbitrary small EZ threshold. R_Z strictly decreases to 1 from above, (log R_Z)'=-1/(2x^2 R_Z)<0, but Z->infinity. ell^2=(8/3)x^6 and (log Z)'=3/[4(1-t)]. Total energy loss 8C; at dyadic levels Delta E_k=8C(1-2^(-1/3))2^(-k/3), and Z_k B_k=1/Delta E_k. The time-weighted growth thus diverges despite a decreasing ratio. Scalar relaxation ONLY, not a PDE solution. The mandatory E=1+4sqrt(1-t), Z=(1-t)^(-1/2) is another valid energy-only control. NS scaling E_lambda=E/lambda, Z_lambda=lambda Z makes a fixed energy threshold alone non-invariant.

## Exact initial refeeding controls and R3 transfer argument

Native artifact contains exact Gaussian-rational Fourier arithmetic, using the full periodic Leray pressure projection, no spatial truncation of the finite products in initial derivatives. For the reference field, at nu=200/609, P=16,Q=1218/25,F=0 and F'=1021279792/9272025>0. For the refeeding field u=(4 sin y+.5 cos z,.5 sin z,4 cos x+4 sin x sin y), nu=64/129 gives P=16,Q=129/4,F=0,F'=455507/16641>0. Positive log slope at critical ratio is thus a real initial PDE possibility, not just a scalar control.

R3 transfer (analytic argument, no numerical simulation of compactified fields, independent review welcome):
Choose zero-mean smooth periodic field U above, periodic smooth vector potential A with curl A=U. Take R=n*pi, cutoff chi_R equal one on cube [-R,R]^3, zero outside [-R-1,R+1]^3, uniformly bounded derivatives. Set u_R=curl(chi_R A). It is compactly supported, smooth, solenoidal; difference from chi_R U in each fixed H^m is O(R), since supported in shell of volume O(R^2). Volume V_R=(2R)^3. For any zero-mean smooth periodic divergence-free V, curl of its cutoff periodic potential similarly approximates chi_R V in H^m by O(R). For any zero-mean smooth periodic f=V+grad q, the R3 Leray projection L_R of chi_R f is chi_R V+O_H^m(R): gradient term differs from grad(chi_R q) by a shell error, and L_R is bounded on H^m. This controls the full pressure projection, not an arbitrary Hessian. The periodic nonlinear RHS f=U cross curl U has zero mean (equivalent to −U dot grad U plus gradient). The derivative f_t=V cross curl U+U cross curl V also has zero mean for divergence-free periodic U,V. Apply the projection approximation and shell product estimates to v_R=u_t(0)=L_R(u_R cross curl u_R)+nu Delta u_R and w_R=u_tt(0)=L_R(v_R cross curl u_R+u_R cross curl v_R)+nu Delta v_R. For fixed m, choose input estimates two or more derivatives higher. Multiplication by u_R and its derivatives is uniformly bounded in W^{m,infty}; v_R need not be uniformly pointwise bounded, because its difference from the periodic cutoff is used only linearly in w_R. Obtain v_R=chi_R U_t+O_H^m(R), w_R=chi_R U_tt+O_H^m(R), uniformly for nu in a compact interval. Normalized Z,Q,P,F' converge to periodic means: use F' = ||grad v_R||_2^2+<grad u_R,grad w_R>, errors O(R^(5/2)) in unnormalized inner products divided by V_R; shell errors O(R^2). At nu_R=P_R/Q_R -> nu_crit, F_R=0 and F'_R>0 for all sufficiently large R. For any prescribed nu>0 choose amplitude a=nu/nu_R and rescale time by a; F=0 and sign F'>0 preserved. Slightly decrease a: initial F<0, while at a sufficiently small fixed positive time F remains positive by local smooth dependence. Thus initial decay followed by renewed global enstrophy growth exists for smooth compactly supported finite-energy R3 data, at any fixed positive viscosity, on a local regular interval. This rejects a universal downward crossing at R_Z=1, not global regularity. It does not show high-enstrophy repeated refeeding indefinitely.

## Native results

Run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47891831068, artifact https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47891831068/artifacts/16091949102. Ten finite one-hot predicate queries over 8 exact Fourier initial-state rows, 65 scalar samples, 120 rational ratio samples: 5 SAT, 5 UNSAT. Original native SHA-256 checked. All models/DRUP proofs accepted by run.py and separate verify.py replay. These are finite lookup CNFs, not a solver derivation of the PDE or of the continuum transfer lemma. No CDCL fallback reported; methods root_conflict, fusion_GF2, fusion_elimination and shared_closure_model.

## Next target

Prove or disprove an upper bound on B_k from actual localized PDE coupling, or a LOG-DEFICIT01 integrable condition with all active maxima. The near pressure, geometry, and spectral transfer must be controlled on the same moving trajectory. Far pressure bounds, global moment identities and negative instantaneous log-ratio slope alone do not control the weighted excess growth. No new 128/256 results or local flux/circulation diagnostics were produced here. Prior #294–299 and #300 comments reviewed; old certificates not all individually replayed. Continuum UNKNOWN.
