# IRS-13 — nonlinear Fourier triads and a mixed-vorticity bound

Same normalized mean-zero real solenoidal periodic Navier–Stokes, unforced, viscosity 1. This candidate changes the sufficient perturbation bound, not the PDE. Retain IRS-12's signed linear energy matrix and IRS-10's full polynomial residual and carried interface error.

## Exact signed finite diagnostic

For k=p+q, the contribution to the kinetic energy derivative of mode k is Re(conj(v_k) · [-i(v_p·q) v_q]). The Leray projector can be dropped in this pairing because k·v_k=0. Group all ordered products by the unordered triple {p,q,-k}, identifying a triple and its complex conjugate. For each advecting p, the partner product with -k as the advected mode and -q as output cancels the kinetic-energy transfer, since v_p·k=v_p·q and the Fourier state is real. Thus every closed group sums exactly to zero. Weighting each transfer by |k|² instead gives H1 production T; nonlinear enstrophy derivative is 2T. All arithmetic in this diagnostic is rational. A triad ledger at an approximate reference time describes the reference, not the unknown exact PDE trajectory.

## Bound for the infinite perturbation, not a truncation

Let X=||∇v||₂=||ω||₂, Y=||Δv||₂, ω=curl v, and S(v)=sym ∇v. The nonlinear contribution T=<∇v,∇B(v,v)>=∫ωᵀ S(v)ω, by the periodic vorticity equation and transport cancellation.

Split v=l+h at |k|∞=N. Define x=||∇l||₂ and y=||∇h||₂, so x²+y²=X². Let n=(2N+1)³−1 count the signed low wavevectors. The exact expansion of T has all-high term T_hhh=∫ω_hᵀ S(h)ω_h. All remaining terms are the sum of ∫ωᵀ S(l)ω and ∫(ω_lᵀ S(h)ω_l + 2ω_lᵀ S(h)ω_h). They represent every triad with at least one low leg, including all permutations.

For any low solenoidal Fourier field, ||S(l)||op,∞≤(1/2)∑_low |k| |l_k|≤sqrt(n)/2 x. To see this with complex coefficients, combine each conjugate pair first: its real vector amplitude at a point is 2Re(i l_k exp(ik·x)), perpendicular to k; the symmetrized rank-two matrix norm is half the product of the vector length and |k|. Also ||ω_l||∞≤sqrt(n)x, and ||S(h)||F,2=y/sqrt(2), by Parseval and solenoidality. Therefore the absolute value of the mixed contribution is bounded by

sqrt(n)/2 x X² + sqrt(n/2) xy(x+2y)
≤ [sqrt(n)/2 + sqrt(5n/8)] X³ = C_N X³.

The last step uses xy≤X²/2 and x+2y≤sqrt(5)X. This bound does not suppose that the unknown triad phases are favorable.

For T_hhh use the original velocity H1 pairing: |T_hhh|≤||Δh||₂ ||h||∞ ||∇h||₂≤B_N y ||Δh||₂², where B_N² bounds ∑_|k|∞>N |k|^-4. The finite sum through K=32 is evaluated using integer multiplicities of absolute triples, with every positive contribution rounded upward. For the infinite exterior, each unit cube centered at |k|∞>K lies outside Euclidean radius K+1/2 and satisfies |z|≤(1+1/(K+1))|k|. Integrating |z|^-4 over the exterior of the sphere yields tail upper (1+1/(K+1))^4 * (88/7)/(K+1/2), using π<22/7. All square roots are rounded upward. No high modes are discarded.

Thus T ≤ C_N X³ + B_N X Y². On X<q with B_N q<1 retain d=1-B_N q>0 of the viscosity and use extra=C_N q. Unlike the preceding Young-inequality bound, the mixed-triad growth estimate does not contain an inverse dissipation slack. The full linearized signed IRS-12 quadratic form with retained d bounds its contribution by μX². The error satisfies X'≤(μ+extra)X+F until the cap closes. Use the same rigorous interval peak, endpoint, residual and jump bounds as IRS-12. Intersect with the previous scalar sufficient estimate only when that estimate independently closes the same cap. The search also retains the IRS-12 interval option and may choose either; the verifier replays the selected method. The tail is the already established M=0 scalar heat-tail test.

The finite ledger and sample inequalities are regression tests, not mathematical proof of a particular unknown trajectory. The analytical inequalities are separate and include the infinite complement. All global claims require the entire verified schedule, including infinity; a prefix remains UNKNOWN. Candidate sets and search time are bounded. The default scheduler and previous proof contracts remain unchanged. The scaled inputs are distinct positive controls. Computational replay is not external peer review.
