# CORE CROSS-DUAL38 — integrated reference, product reserve and signed strain tube
14 December 2026. Branch-scoped synthesis of CROSS26–37, with explicit separation of physical R³ analysis and periodic numerical experiments. General R³ regularity OPEN. No empirical geometric factor admitted into a PDE certificate. Existing parallel RELATIONS37 and HOLDOUT35 runs are not duplicated.

## 1. Minimal architecture
On a smooth unforced solenoidal R³ prefix, N(a,b)=−P[(a·∇)b]. For a reference v and residual f=v_t−νΔv−N(v,v), e=u−v, x=||e||₂, d=||∇e||₂, z=||Δe||₂, p=xd, g=||sym∇v||∞, h=||D²v||∞, r_j=||Λ^j f||₂:
- (x²)'/2+νd²≤gx²+r0 x.
- (d²)'/2+νz²≤2gd²+hxd+r1 d+P_e, P_e=−(4/3)∫tr(S_e³).
- d⁴≤x²z². Fractional Sobolev and Betchov give |P_e|≤sqrt(k)(dz)^(3/2), k=1/(54π²).
- Product reserve η(p)=2ν−sqrt(kp) if kp≤16ν²/9; otherwise η(p)=ν−27k²p²/(256ν³). The latter follows from maximizing a q³−νq⁴, q≥1, a=sqrt(kp). Thus p'+η(p)d⁴/p≤3gp+hx²+r0d+r1x. Positive reserve for p<96sqrt(3)π²ν². At p=0 use continuous integrated convention. This is a sufficient error criterion, not a physical singularity threshold. Piecewise rigorous propagation of p, ∫d⁴, and reference budgets closes H¹ continuation on covered windows. No periodic Poincaré constant on R³.
- Optional independent weighted branch y=p+βx²/2 and direct quartic Young absorption of r0d (GEOMETRY37); use union of independently valid certificates, not empirical selection of sign.

Prior local CROSS36/37 records: 705/1030 single-vortex reference-parameter combinations and 112/136 localized triple-vortex cases after taking the union, with maximum accepted normalized amplitudes 23.8 and 15.2 on the tested grids. Not independent trajectories; 349 unaccepted parameter combinations. These figures are historical reported local rational-budget replays, not new CI results or independently re-proved inherited PDE budgets. The local GEOMETRY37 archive SHA256 is 3a31bafaeedc9cd8fcd0f234cf6990598a230ce849001e246467a01a3826bfa0; FRACTIONAL36 SHA256 1946fdac2ed0c4e2a68257aeef33cd506aee865c9d63ed9566110f6b6512b5a6. Eleven available CROSS ZIPs passed CRC in the local inventory. Binary archives are not uploaded by this PR.

## 2. New dual-reference signed work estimate
Let w be another smooth solenoidal reference and q=u−w; S_e=A+E with A=sym∇(w−v), E=sym∇q. For traceless symmetric 3x3 matrices |(A²)_0|²=|A|⁴/6. Under integrability, cubic expansion and Hölder on the full spacetime cell I×R³ give
  ∫_I P_e ≤ ∫_I P(A)+C[3M²ε+3Mε²+ε³],
  C=4/(3sqrt(6)), M=||A||_{L³(I×R³)}, ε=||E||_{L³(I×R³)}.
Here P(A)=−4∫det A spatially. This is an upper bound on signed time-integrated production, not a pointwise gamma or absolute-value bound. If a separate certified q tube supplies sup_I ||∇q||₂≤D and ∫_I ||Δq||₂²≤J, then using C_s=2^(−1/3)π^(−2/3) in ||F||₃²≤C_s||Λ^(1/2)F||₂²,
  ε⁴ ≤ (C_s²/4) D² J |I|^(1/3).
This follows from ||E||₃²≤C_s d_q z_q/2, L⁴ in time then Hölder L⁴→L³. The same bound with no |I| factor controls ∫||E(t)||₃⁴. Use only independently certified D,J. In particular do not insert measured DNS error as an independent rigorous tube. A positive H¹ reserve for q gives a J budget by integrating its full H¹ inequality. Even if a product-only certificate gives J4=∫d_q⁴ rather than a positive separate H¹ reserve, one can bound D on each finite smooth prefix via d_q'≤(2g+27 k² d_q⁴/(256ν³))d_q+h x_q+r1 and obtain J from P_q≤ν z_q²/2+27 k² d_q⁶/(32ν³), d_q⁶≤D²d_q⁴. No reset. Reference budget verification and first-exit proof remain required.
A certified upper bound ∫P(A)+remainder<0 supplies a signed dissipative contribution on that cell, but does not imply a universal sign or global regularity. Retain the remainder and all viscous work; never add two upper bounds on the same nonlinear term.

## 3. Second full Picard reference
a=e^{νtΔ}u0; b=∫heat N(a,a); v=a+b; c=∫heat [N(v,v)−N(a,a)]; w=v+c. Exactly
  f_v=−N(a,b)−N(b,a)−N(b,b),
  f_w=N(v,v)−N(w,w)=−N(v,c)−N(c,v)−N(c,c).
This is a full second Picard iterate (not just one cubic term). For the numerical job, the same projected/dealiased Galerkin operator advances u,b,c with a exact heat. Zero-padded endpoint residual includes all quadratic output modes of the retained reference; this is still a periodic approximation, not an R³ or continuous-tail certificate. Compare actual errors, signed cubic production, independent projected advection, divergence, time and spatial refinement. Freeze cases before execution; retain failures and worse references. No claim that second Picard always improves a certificate.

## 4. CORE campaign scope
Exact job tests matrix identities, mixed cubic inequalities, Young optimization and bilinear residual identity with rational fixtures. Native job uses existing Controller/ns_lemma for affine consequences of the supplied certified bounds and omitted-premise negative controls, not proofs of nonlinear PDE premises. DNS matrix runs two seeded 3D geometries with matched dt and N refinement; all states and results uploaded as artifacts. No main merge or admission until actual CI and results reviewed. Existing schedules unchanged. No general R³ theorem.
