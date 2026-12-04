# NS R3 SPECTRAL INNOVATION44 — exact nonlinear feeding and helicity drift
Research-only successor to FEEDBACK43 #229 exact head 5e4b92d26c0660fda300461fdbb842e4b6065685, refs CLOCK42 #228, GRAND #153, YOYO #218, UNIFIED-GATE #220, PHASE-LOCK #226, CYLINDER #227. No claimed literature novelty. No registry/schedule/main edits.

## Whole-space projection identity
On any sufficiently smooth decaying unforced incompressible R3 NS prefix, set w=curl u, b=curl w=-Delta u, n=P_L(u cross w), U=||u||2^2, Y=||w||2^2, H=<u,w>, J=<w,b>, D=||b||2^2=||grad w||2^2. The velocity equation is u_t=n-nu b. Exact identities:
 U'=-2nu Y; H'=-2nu J; Y'=2F, F=<b,n>-nu D=P-nu D.
Since u,w are solenoidal and Leray projection self-adjoint, <n,u>=<n,w>=0. Also <u,b>=Y. For nonzero finite-energy R3 u, Delta=UY-H^2>0: equality implies curl eigenfunction w=c u, which by Plancherel has Fourier support on a sphere (or origin), a null set. The zero field is trivial; no division by zero in that case.
Let beta=H/U, sigma^2=Y/U-beta^2=Delta/U^2, v=w-beta u. Project b orthogonally:
 b0=(Y/U)u + [(J-HY/U)/(Y-H^2/U)] v,
 r=b-b0,
 D0=||b0||2^2=Y^2/U+(J-HY/U)^2/(Y-H^2/U),
 D=D0+||r||2^2, P=<r,n>.
D0 is the component that cannot receive direct enstrophy production from n. No sign asserted for P. Here beta and sigma are first signed spectral moment and variance of curl with spectral measure induced by u; beta'=-(2nu/U)(J-HY/U).
Exact square completion (not a Young upper bound alone):
 F=||n||2^2/(4nu)-nu Y^2/U-U beta'^2/(4nu sigma^2)-nu||r-n/(2nu)||2^2.
Thus the signed enstrophy feeding requires ||n||2^2>4nu^2 D0 when F>0, and even this is not sufficient if mismatch is large. This is a state-dependent threshold, not a universal critical Reynolds number. The helicity drift term is nonnegative before its minus sign. No assumption of helicity sign, alignment, narrowband spectra, periodic transfer, gravity or modified PDE.

## Critical energy clock and scope
With Z=Y/2, E=U/2, Z_ref>0 from initial data, define I=||n||2^2/(4nu), Q=nu D0+nu||r-n/(2nu)||2^2. Exact L'= (I-Q)/(Z+Z_ref) for L=log(1+Z/Z_ref).
If a datum- and horizon-dependent finite bound on the signed integral of (I-Q)/(Z+Z_ref) holds uniformly for all smooth prefixes then Z is bounded. Sufficient but stronger: prove integral (I-Q)_+/(Z+Z_ref) <= C(T,u0,nu), or a pointwise upper bound I-Q<= A Z(Z+Z_ref) with finite A. These are targets, not a proof of new a priori control. I-Q=F identically, hence rewriting alone provides no global bound. Use the split to synthesize and refute actual estimates of the innovation n, mismatch and beta drift, not a tautological certificate. Scaling u_lambda=lambda u(lambda x,lambda^2 t): U scales lambda^-1, Y lambda, D and F lambda^3, beta lambda, sigma^2 lambda^2, beta' lambda^3, ||n||2^2 lambda^3. All terms have matching scaling and dimensions.
The dimensionless K=UY/nu^4 has exact derivative nu^4 K'=U||n||2^2/(2nu)-4nu Y^2-U^2 beta'^2/(2nu sigma^2)-2nu U||r-n/(2nu)||2^2. A K bound alone is NOT claimed to control Y if U tends to zero.
CLOCK42 scalar witness remains admissible in original relaxation; the new square identity without independent control of ||n|| or mismatch does not exclude it. Abstract finite-dimensional Gram controls demonstrate positive F is compatible with orthogonality; they are not realizable R3 fields. For actual smooth R3 data with positive P (e.g. reverse sign of the nonzero-P Gaussian in #220), amplitude multiplication A gives P->A^3 P, D->A^2 D; F can be positive initially. This uses the parent Gaussian symbolic identity subject to its review, and refutes any blanket instantaneous damping claim if that identity holds; does not establish singularity.

## Next necessary dynamical constraint
GENESIS: derive bounds on the signed innovation using the actual Leray convolution and spectral localization with all low/high/cross interactions. Use D0 and mismatch as a shared dissipation budget, never count the same viscosity twice. YOYO supplies directional/magnitude dissipation; PHASE-LOCK supplies pressure identities (Leray projection is already nonlocal); GRAND supplies candidate Lyapunov correction; FEEDBACK43 supplies curvature clock; CYLINDER supplies non-resetting certified same-trajectory enclosures. NEMESIS: attack frozen constants, concentrated Gaussian orientation, near-Beltrami and broad mixed-helical spectra, all scales; prove realizability constraints independently. Near-zero Delta needs an outward enclosure or a one-vector projection fallback, not division through zero. SAT stage only after a genuinely necessary new dynamical constraint is derived; pin and replay using the existing reviewed native CORE gate, never claim finite-dimensional UNSAT covers PDE. No new standalone campaign or schedule.

## Actual executed algebra
1024 exact BigInt fixtures each for Gram decomposition, square completion, helicity drift normalization and Cauchy bound. 925 abstract positive-feeding cases also passed the necessary feeding threshold; reversing n gave 925 negative signed feeding controls. No degenerate Gram cases in this panel. These are finite vector algebra tests, not velocity fields, no actual R3 trajectory or native solver decision. Reproduce: node research/challenges/ns_r3_spectral_innovation44.js. Independent analytic review and exact-head CI pending; no new native decision or global proof. Universal regularity UNKNOWN.