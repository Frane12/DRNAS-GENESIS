# Critical energy–enstrophy product records: sharper target for the quadratic brake

24 December 2026. **Exact conditional regularity criterion for full unforced R³ solutions, with a new narrower record action. Not a proof that the bound holds for every datum.** This uses the established endpoint regularity theorem of Escauriaza, Seregin and Šverák, _L_{3,infinity}-solutions ... and backward uniqueness_, Russian Math. Surveys 58 (2003), DOI https://doi.org/10.1070/RM2003v058n02ABEH000609. In its usual strong-solution continuation consequence on R³, a uniform spatial L³ norm on a finite maximal smooth branch rules out blowup. Here the theorem is cited as an external known implication, not claimed as a DRNAS result.

## 1. Only Q>1 can drive the critical product to a record
Current normalization E=||u||²/2, Z=||omega||², H=Z'/2=P-D, Q=2EH/(nu Z²). Define the scale-invariant (under NS scaling at fixed nu) product B_p=EZ, and d0=nu Z²/(2E). Then
    B_p' = 2EH-nu Z² = nu Z² (Q-1) = 2E K,
    K=H-d0.
Thus on H>0 but Q<=1 the energy-enstrophy product is nonincreasing even while physical enstrophy grows. Q can lose acceleration without this happening, and can keep growing without product control; do not identify the three conditions. Under the normalized energy clock sigma=log(E(0)/E(t)), d log B_p/dsigma=Q-1.

By interpolation and Sobolev, ||u||_3 <= C (EZ)^(1/4) on R³. Hence bounding B_p, not necessarily Z itself, on any finite candidate singular prefix suffices for continuation by the endpoint theorem. This avoids assuming a positive lower bound on E at a hypothetical endpoint. In fact for compactly supported smooth solenoidal data, the stronger Seregin necessary condition (arXiv:1104.3615) implies B_p(t)->infinity at a finite first blowup, but the uniform-bound criterion below only needs ESS.

Let M_p(t)=max_{s<=t} B_p(s), rho_p=log(M_p/M_p(0)). Define product record action
    j_p=1_{advancing product records} K_+²/Z³.
On advancing product records Q>1, d rho_p/dt=2K/Z; otherwise it is zero a.e. Cauchy-Schwarz, with the original energy identity used exactly once, yields
    [rho_p(t)-rho_p(s)]² <= (4/nu) [E(s)-E(t)] integral_s^t j_p.
Finite integrated j_p therefore proves bounded M_p and excludes the singular branch, using the established R³ criterion. This target is strictly less demanding than full positive action J=integral H_+²/Z³: only advancing critical-product records with Q>1 contribute, and even there K<H. In a hypothetical finite strong singular branch M_p->infinity, energy tail E(s)-E(T*-) tends to zero, so the exact argument in FINAL-CLAIM-AUDIT.md gives
    [integral_0^t j_p]/rho_p(t)² -> +infinity.
Even a uniform O(1+rho_p²) upper bound for this action would suffice. This is a narrower exact continuation route, not a proof of the required bound.

## 2. A product-record storage with no spurious normalization refill
Define N(t)=M_p(t)/E(t). N>=Z and N>=max_{s<=t}Z(s), because E is nonincreasing. N'/N=gamma+rho_p', gamma=nu Z/E>0. On advancing product records N=Z; off them N still increases through actual energy loss. Set
    b=Leray(u×omega), B_L=||b||², F_N=B_L/(8nu N²)>=0.
The exact completed-square identity H=B_L/(4nu)-d0-L (L>=0) gives F_N>=H_+/(2N²) and hence F_N>=K_+/(2N²). The already derived full Lamb equation gives
    F_N' + ||grad b||²/(4N²) + 2(gamma+rho_p')F_N
      = -integral (u×b)·curl b/(4nu N²)
        -integral S_b:G0/(2N²),
where G0 is the deviator of grad u(grad u)^T and S_b=sym grad b. Every field and sign is from the actual full dynamics.

At advancing product records,
    2rho_p' F_N >= 2 j_p.
Unlike the earlier enstrophy-record normalization, energy loss supplies the additional nonnegative 2gamma F_N term even off records. This is genuine normalization of a critical product; not asserted to be new physical viscosity.

Fix theta,beta>0, theta+beta<1; kappa>0 fixed. Partition the angular source A={|u×b|²<=2theta nu gamma |b|²} and mixed source C={|G0|<=kappa N |grad u|}. Young on A consumes at most theta||grad b||²/(4N²)+gamma F_N. Young on C consumes at most beta||grad b||²/(4N²)+kappa² Z/(4beta). Thus one alternative signed ledger is
    F_N' + (1-theta-beta)||grad b||²/(4N²)
           + gamma F_N + 2 j_p
      <= kappa² Z/(4beta)+ R_p,
    R_p=-integral_(A^c)(u×b)·curl b/(4nu N²)
        -integral_(C^c) S_b:G0/(2N²).
No moving-mask derivative is required because these masks only partition instantaneous source work. No twice-paid damping: gradient fractions sum <1, one gamma F_N remains, and the product-record term is intact. This is an alternative to the existing B/M² ledger, not an extra dissipation account to sum without reconciliation.

Consequently any finite singular branch must have integrated signed R_p grow faster than rho_p²; the explicit CZ term is finitely paid by the original energy. It would now suffice to exclude that weaker product-record debt. We have not proved the needed high complement bound. In particular we cannot infer it from individual Q peaks or the new partial R³ mean-filter estimate. This formulation genuinely discards H-positive but Q<=1 records, but still requires full dynamically signed control at smaller scales.

## 3. Numerical readout from archived eligible scalar curves (not an exact continuum certificate)
The attached JSON independently recomputes positive action for all H>0 and for all K>0 (an upper envelope of product RECORD action) using trapezoidal quadrature of the saved scalar rows from commit 1989948c01e3076f379c980140d1fa0768b80d14. Sparse archived data are not an event-by-event certificate; no simulation rerun. In the verified ID14 N32 path, 21 samples have H>0 but none Q>1, and product positive action is zero on this sampling despite nonzero J. Likewise 59 eligible samples of the near-perfect 16-mode N32 long interval have H>0 but no Q>1; their sampled EZ decreases throughout the tested span. These cases are a concrete reason to distinguish enstrophy feeding from escalation of the critical norm. For N192, 37 of 38 sampled points have Q>1; J_product/J≈.8701 through t2.88, so the late strongly amplified trajectory remains a genuine challenge. For the earlier short 3-mode N32 path, J_product/J≈.0752. Scope: numerical sampled action, not global estimates or exact integrals.

## Conclusion
The ESS implication plus the exact critical-product action provide a narrower sufficient target and two rigorously paid low sectors, with a direct full 3D normalization and preserved record coefficient. Neither numerical saturation nor the fact that the product criterion is weaker establishes uniform R_p control. Global regularity remains open in the DRNAS proof.
