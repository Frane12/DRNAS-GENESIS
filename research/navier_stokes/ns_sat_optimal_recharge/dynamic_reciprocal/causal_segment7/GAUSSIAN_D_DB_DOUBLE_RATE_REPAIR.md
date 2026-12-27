# Genuine R³ Gaussian polynomial/width repair of A and B growth rates

26 Dec 2026. **DOKAZANO** for actual initial fields and instantaneous NS moment slopes with full Leray gradient cancellation in pairings. No singular trajectory or global conclusion. New D=(log(A/Z³))′, DB=B′/B−5Z′/Z, n=GA/A−νc(3−γ). Full net ξ−ν(B/A+c)=n−νj where j=J_E/A; neither allocated twice.

## 1. Anisotropic widths and higher degrees

The original Gaussian a-family is extended by the real solenoidal Piola scaling v(x)=L_d^{-1}g_a(L_d x), L_d=diag(l1,l2,l3), followed by an overall β. This preserves ∇·v=0 exactly. In y=L_dx variables, Laplacian polynomial operator is −Σ l_i² (∂_i−y_i)², convection coefficient retains the original y-advector and vector component factor l_i^-1; all inner products have component weights l_i^-2 and determinant factor. Exact Gaussian monomial integrals are used, not quadrature. Finite panel l1=1, l2,l3∈{1/8,1/4,1/2,3/4,1,3/2,2,3,4,8}, a∈{1/4,1/2,1,2,4,8} gives 600 cases. At each field choose α=β(2/3)^(3/2)/ν=(B/A−3A/Z)/(GA/A−3P/Z) in normalized Gaussian ratios, when defined and positive, thus D=0 exactly. 25 growing D=0 cases, 3 with strictly positive full net, none of those 3 had both gradient channels growing; all 3 have DB<0. These are finite-panel counts only.

For a broader Gaussian polynomial curl family, let basis e_j with j∈{0,1,2}; construct each v_k=curl(e^(−|x|²/2) sign x^a y^b z^c e_j). Explicit ordered specs [j,[a,b,c],sign]:

    [2,[1,1,0],1], [0,[2,0,0],−1], [0,[0,1,1],1],
    [1,[1,0,1],1], [1,[0,2,0],−1], [2,[0,0,2],−1],
    [2,[1,0,0],1], [0,[0,0,1],1], [1,[3,0,0],1],
    [2,[2,2,0],1].

Every field is real Schwartz, exactly solenoidal, with mixed parity basis and higher polynomials, rather than a 2D3C ansatz. Precompute all exact bilinear moment forms and all cubic convective contractions P, GA, GB. 6,000 deterministic seeded integer coefficient vectors (including some lower-degree subsets, possible repeats counted as samples) yield:
- 1,916 with positive calibration α, D=0, Z′,A′,GA>0;
- 1,682 of those with positive full net;
- 1,464 with both (AV)′ and (ZΔ²)′ positive as well;
- 1,440 also with positive orthogonal input S_o=GA−ell P.
Examples have DB strictly positive and strictly negative. This is finite evidence of actual admissible instantaneous fields, not complete coverage or assertion persistence. The exact initial B′ uses the actual finite Gaussian norm ||L²u||² of these explicit profiles only; no C4 upper estimate.

## 2. Repair BOTH A and B proportional growth rates, with full net positive

Choose the continuous single-parameter coefficient family

    (128+t,0,−64,192,0,64,192,192,0,0),    0≤t≤1,

with the basis defined above and calibrated α=(b−3m)/(g−3p) (g,p here the normalized unscaled cubic ratios; b,m the normalized quadratic ratios). In each actual field use β=α(3/2)^(3/2)ν. The original signed moment derivatives including B′ are exactly known; pressure projection vanishes in the L^j pairings by solenoidality, not when differentiating nonlinear sources in time.

Split [0,1] into 256 equal rational boxes. Natural exact interval arithmetic certifies all denominators away from zero and signs α>0,Z′>0,A′>0,P>0,GA>0, full net>0, both gradient channel derivatives >0, S_o>0, Gram>0 over the entire interval. Uniform lower full net/ν≥9.509263 (directed down, exact rational test).

    DB(0)/ν=−139143040/2055469479<0,
    DB(1)/ν=9853677575275523660/35934914348535179079>0.

By continuity, **there exists** an actual fixed admissible Schwartz datum on R³ for which D=DB=0 exactly (no sampled decimal root). Rational bisection locates a root in

    t∈[105545049/536870912, 211090099/1073741824].

The full net/ν on this bracket has rigorous outward enclosure [9.590375,9.590376], not merely the pre-j source. α in [2.578626,2.578627] (with the stated unscaled coefficients). Every listed strict sign persists at the root.

This repairs both the A and B proportional rate conditions that failed the original Gaussian, while the actual *local* NS solution emanating from this field has positive instantaneous full net and both channels increasing. It does NOT certify D′=D″=0; matching the separate moment rates D=DB=0 differs from matching time derivatives of D. The fixed energy-rate pure selfsimilar calibration is also not imposed. The full projected nonlinear source derivative is the next genuine condition, not another scalar assumption or claim of a singular trajectory.

## 3. Reproduction

Run node scan_gaussian_anisotropic_widths.cjs, scan_gaussian_polynomial_curl_family.cjs, verify_gaussian_D_DB_double_rate_repair.cjs. All sign decisions and IVT bisections use BigInt rational arithmetic; floating previews used only to order finite candidates. gaussian_D_DB_double_rate_repair.json stores exact endpoint signs, root and outward directed interval bounds with scale 10^6. The 256 boxes are verified, not estimated by sampling.

**OTVORENO**: sustained full nonlinear dynamic compatibility and uniform cumulative upper primitive for the actual unweighted n on the unpaid mask. No proof of singularity or global regularity. Full J_E/A and ¾D3 protected.
