# FINAL SUPERQUADRATIC CLOSURE — record-localized signed budget
24 December 2026. **Exact partial result; unrestricted cumulative high-sector estimate remains OPEN.** No global regularity claim. This is a refinement of FINAL-ENERGY-CLOSURE-LEDGER.md, not a new unrelated sufficient criterion.

## Exact terminal criterion
Use E=||u||²/2, Z=||omega||², H=Z'/2=P-D, E'=-νZ. For advancing enstrophy record M=max Z, rho=log(M/M(0)), use j_rec=1_{advancing record} H_+²/Z³. The record envelope is locally absolutely continuous and rho'=1_{advancing record}2H/Z a.e.; no assumption on intervals or their lengths. In particular j_rec dt=(H/(2Z²)) d rho on advancing records. Cauchy-Schwarz for each disjoint exact dyadic hitting interval gives c_n ΔJ_rec,n >= ν(log 2)²/4, using only physical energy loss c_n=E(t_n)-E(t_{n+1}). For any m<N, sum_{m..N-1} ΔJ_rec,n >= ν(log 2)²(N-m)²/[4 sum_{m..N-1} c_n]. Since the energy tail tends to zero, J_rec(t_N)/N² tends to infinity if infinitely many doublings occur. Thus even a bound on record-only action O(1+N²) would suffice; full J_+ is not necessary. A finite maximal smooth lifetime implies unbounded H¹ norm by the standard strong continuation criterion; bounded Z plus bounded E would contradict it. This requires ν>0 and admissible smooth finite-energy H¹ initial data, e.g. smooth rapidly decaying data; no claim for arbitrary smooth L² data with infinite initial enstrophy. No approximation or periodic-to-full-space inference enters the criterion.

The existing product-record path is also sufficient: W=EZ, K=H-νZ²/(2E), M_p=max W, rho=log(M_p/M_p(0)), J_p=∫1_{advancing product records}K_+²/Z³. Exactly W'=2EK and j_p dt=(K/(2Z²))d rho. The identical tail argument applies. If W stays bounded then ||u||_3 <= C ||u||_2^{1/2}||∇u||_2^{1/2} stays bounded and the Escauriaza–Seregin–Šverák endpoint continuation theorem applies (primary reference https://doi.org/10.1070/RM2003v058n02ABEH000609). This avoids the unjustified assumption of a positive lower bound on E at a potential endpoint.

## Closed growing moderate sector (new)
On advancing product records set k=K/Z²>0. Fix **a>0 once from initial data and ν**, not from future trajectory; a has units ν/E0. Then exactly
    J_p(t)=1/2 ∫ min(k,a(1+rho)) d rho
            +1/2 ∫ (k-a(1+rho))_+ d rho.
The first term is at most (a/2)(rho+rho²/2), independently of duration, number of recharges, and resolution. This removes the entire growing moderate-efficiency sector, not just a bounded sector. The analogous identity holds for H/Z² with the enstrophy record. It does NOT control the second term.

Importantly this truncation can be implemented *inside the very same physical signed stock*, without bounding separately pressure or rotation. In the previous ledger let N=M_p/E, ell=2ν²N/E, gamma=νZ/E. Put ell_a=ell+4ν a N(1+rho), chi_a=|u×omega|²-ell_a|omega|², eta_a=chi_a+(u·omega)², S_B,a=N^-2∫(chi_a)_+, S_C,a=N^-2∫(eta_a)_+. On an advancing product record N=Z. If r=|omega|, then
    (chi)_+ = (chi_a)_+ + min((chi)_+,4ν a N(1+rho) r²).
Hence S_B <= S_B,a+4ν a(1+rho) on those records and the exact existing mismatch identity yields
    k <= a(1+rho) + S_B,a/(4ν) - d/Z²,
    d=d0(1-f_B)+D_B^mis >= 0.
Consequently (k-a(1+rho))_+ <= [S_B,a/(4ν)-d/Z²]_+ .
Keep d from the ORIGINAL region B, never re-use it as a new independent reserve. The moderate term has been paid via d rho, not via a second copy of physical dissipation. This is an upper bound for the existing action, not an assertion that the shifted sector itself is a new physical energy dissipation.

ell_a'=ell' +4νa N [(rho'+gamma)(1+rho)+rho'] >=0. Thus the exact signed moving-gate ledger remains structurally valid with ell_a and its derivative: for x=chi_a/N² or eta_a/N²,
    S_eps' + 2(rho'+gamma)∫x f_eps'(x)
          + ell_a'/N² ∫ r² f_eps'(x)
          + ν∫ f_eps''(x)|∇x|²
       = N^-2 ∫ f_eps'(x) Q_a .
Here Q_a is the SAME full raw pressure, strain, transport, geometric and mixed-amplitude diffusion source calculated at ell_a (not a frozen old Q). Specifically T chi_a=T|u×omega|²-ell_a T r²-ell_a' r², T eta_a=T(|u|²r²)-ell_a T r²-ell_a' r², T=D_t-νΔ. All spatial gradients, pressure and vorticity are from one solution. Internal rotation cancels in eta_a; normalization, cutoff motion, convex diffusion retain their signs. The smooth-gate volume bound is no worse, because ell_a>=ell. Finite-energy approximation charge is unchanged. No pressure or mixed-diffusion sign asserted for Q_a.

The high-efficiency residue is now explicitly localized to |u×omega|² > [ell+4νaN(1+rho)] |omega|², less the retained mismatch. The only task not closed is the cumulative signed source feeding this high sector. An elementary bound on its stock or on time duration independent of the full dynamics would be unjustified. For instance the classical H<=Cν^-3 Z³ yields k<=Cν^-3 Z, exponentially too large in rho for an enstrophy record estimate. The quadratic condition is genuinely weaker than finite J, but finite E alone is a lower-cost contradiction, never an upper-action bound.

## Numerical replay and negative control
Use the accepted stitched N192/N256 rows and rank3 primary/half-step rows in sibling archives; replay-superquadratic.js evaluates the sampled product record measure, k, fixed thresholds a=factor*ν/E0 and a split of sampled action. Trapezoidal quadrature in sampled rho is an illustration, not certification of the continuous maximum, crossing time, full spatial gate or all intermediate recharges. Thresholds 1,4,16,64,256 are diagnostics; they are not fitted a priori proof constants. At factor 16 the sampled stitched N192/N256 action lies entirely in the moderate part, but rank3 low-viscosity primary/half have ~97.99% above it; even factor 256 leaves ~70.68% there. This is the intended severe negative control, not a universal bound. Both rank3 low paths match closely. The available positive-viscosity trajectories currently cover at most one full product doubling (some only partial); no extrapolation to infinitely many records. All records from different simulations remain separate energy budgets. Full J_+ and product-record action must not be interchanged.

## Conclusion
The finite-energy implication, record-only reduction, growing moderate sector and favorable shifted cutoff terms are proved. The post-compensation high-sector signed cumulative bound, uniform through arbitrary records on a fixed datum, is NOT proved. Global regularity remains open. Numerical snapshots and converged finite trajectories do not close this analytic gap.
