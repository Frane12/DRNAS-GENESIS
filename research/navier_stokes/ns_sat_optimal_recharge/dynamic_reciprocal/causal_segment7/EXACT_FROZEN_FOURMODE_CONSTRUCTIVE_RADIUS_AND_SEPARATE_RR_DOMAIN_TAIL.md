# GENESIS — constructive conservative radius for frozen four-mode envelope and separate regenerated-pressure box-image tail

**DOKAZANO** explicit conservative constants for the **unchanged** α=133/125 compact curl packet, taper d=√L, volume-matched ε_L=1/[16(2L)^3], and full initial R³ multiplier/curl errors. A pair of separate large envelope/domain scales is sufficient for raw initial signs; weighted signs use the independently certified periodic matched sign margins stated below. **NOT CERTIFIED:** any measured small finite L, any finite FFT mesh, high-density/high-output label after unrelated normalization, or later nonzero-time interval without actual control. No global proof, no extra J_E/A or ¾D3.

Companion to f765e984a955393033a80865f37dc789ba3ac826 and independent 81052943b03355b4795aaa663b262314bb9f3994. Reproducible exact-rational calculator finite_localization_fourmode_conservative_bounds.js at ce1d6aaf756dccfc41c4aa4c9639d8381f5d252e. This is intentionally a very loose existential finite bound; not a suggested practical simulation size.

## 1. Actual frozen taper derivative constants

The preflight code CORE_four_mode_compact_curl_packet_box_preflight.py uses one-dimensional cutoff
    η(t)=exp(−1/(1−t)) / [exp(−1/(1−t))+exp(−1/t)]
         =1/(1+exp(g(t))), g=1/(1−t)−1/t, 0<t<1,
equal 1 before t=0 and 0 after t=1, with x-coordinate t=(|x|−L)/d, d=√L. For t≤1/2 put y=1/t≥2. Then η(1−η)≤exp(2−y), g′≤y²+4, |g″|≤2(y³+8). Symmetry η(1−t)=1−η(t) gives the other half. Thus
    |η′|≤exp(2−y)(y²+4)≤8,
    |η″|≤exp(2−y)(y⁴+2y³+8y²+32)≤120.
Use elementary max y^n exp(2−y) attained at max(2,n), e>2.7 (finite exponential series): n=4 term<36, n=3 term<10, n=2 term≤4. Therefore for product χ on three coordinates in Frobenius norm
    ||∇χ||∞≤14/d, ||∇²χ||∞≤261/d²
since square sums of 3 diagonal second and 6 offdiagonal entries are ≤3·120²+6·64²=67776<261². The flat cutoff around x=0 removes |x| differentiation issue there. No replacement of frozen η by another taper.

## 2. Exact periodic finite coefficient constants

Frozen modes at both ±k:
    (1,−1,0): (2α,2α,4α), α=133/125,
    (1,−1,1): (−1,3,4),
    (1,0,0): (0,−1,−2),
    (0,1,0): (1,0,2).
Using ordered full convolution in rational Fourier coefficients (remove explicit factors i in parity), the calculator reproduces exact coefficient componentwise ℓ¹ sums below. They upper bound Euclidean/Frobenius spatial sup norms and, for integer nonzero modes, the S_−1 modulation sums in f765e984... . No modes omitted.
    u: 5628/125 <46
    ω: 8192/125 <66
    vector potential a: 12788/375 <35
    A=∇u: 11756/125 <95
    q=Sω: 30024/125 <241
    G=∇curl L^-1 q: 331312/1875 <177
    Q=tr A²: 6456/25 <259
    Q1=tr G²: 76421672/46875 <1631
    H=m_H Q: 2855168/5625 <508
    H1=m_H Q1: 3849241821495076/1040961796875 <3698.
Exact q,Q,Q1 zero coefficients all zero; periodic potential gradient sup ≤3·35=105 by largest lattice coordinate ℓ¹ norm. Periodic exact raw positive numerator margins (normalized spatial average)
    P′_Euler=32216/703125≈0.0458183111,
    Crr_num=−⟨ω·H1ω⟩=5689783456/2109375≈2697.3788236.
The first is very small because α deliberately close to root. Z_per=284.681216 exactly from rational expression. No approximation of sign cancellation by component magnitude.

For required explicit L⁶ CZ bound of Gmult=∇curl L^-1, use the standard real one-dimensional Hilbert identity (Hf)²=f²+2H(fHf), from positive Fourier support of (f+iHf)². For Schwartz f it holds exactly, extend through Lp density. H L² norm1 gives ||Hf||₄/||f||₄≤1+sqrt2<2.5 by the quadratic norm inequality. Applying identity in L⁴ gives L⁸ ratio≤2.5+sqrt(2.5²+1)<6. Interpolation gives L⁶≤6 (real functions). Schwartz transforms have finite Lp for these exponents, e.g. usual PV integral and decay, so proof of these finite norm inequalities does not assume desired constants. Directional Hilbert transform H_θ has same Lp by Fubini, and Riesz R_j=(1/2π)∫_S² θ_j H_θ dΩ, verified by sign Fourier multiplier and ∫_S² |θ_j|=2π. Thus each Riesz L⁶≤6; double Riesz≤36. Gradient curl inverse tensor has at most 18 double-Riesz component terms, each with |coefficient|=1, so conservative C_G6=648 by triangle, valid on R³ for real vector q. This is not an L∞ estimate.

## 3. Evaluated conservative envelope inequalities and finite large-radius proof

Use normalized-volume norms from f765e984..., τ=((L+d)/L)^3−1=(1+1/d)^3−1, and actual e_A,p≤(2114/d+9135/d²) τ^(1/p), where 2114=(46+105)14 and 9135=35·261. Use e_ω,p≤2 e_A,p; ∇χ normalized L² ≤14 d^-1 τ^1/2. Substitute exact upper ceilings of Section2 and C_G6=648 into (M),(C) and regenerated e_G4 interpolation from f765e984... . All operations are monotone in 1/d,τ (positive quantities). Code performs rational arithmetic, and each pth root bounded by the least integer ≥p-root of ceil(input·10^(50p)), divided by 10^50. This is an outward rational enclosure, not floating preview used as proof. Exact output check e_Pprime<P′_per/2 and e_rr<Crr_num/2 at d=10^16 is in the script.

For the requested measured envelope radii mπ, use integer d_lower=floor sqrt(3m), justified by π>3, giving very conservative upper bounds. The table shows upward-rounded coarser bounds (errors of **numerators per plateau volume V**, not normalized p′) sufficient to explain certificate status:
    L=4π:   d_lower=3,  e_Pprime<1.12e14, e_rr<1.13e25.
    L=8π:   d_lower=4,  e_Pprime<1.40e13, e_rr<5.90e23.
    L=16π:  d_lower=6,  e_Pprime<9.41e11, e_rr<1.27e22.
    L=32π:  d_lower=9,  e_Pprime<8.30e10, e_rr<3.96e20.
    L=64π:  d_lower=13, e_Pprime<1.16e10, e_rr<2.38e19.
None certifies the strict small P′ numerator margin; none certifies rr by this crude estimate. These are upper error bounds, not actual observed deviations or sign failures. Do not repair a negative measured sign by applying an asymptotic label.

At d≥10^16 (L≥10^32), all formula bounds decrease, with
    e_Pprime≤6.82e−10,
    e_rr≤273.409731,
    e_Z≤2e−12.
Thus both raw strict initial R³ signs certified for all such plateau radii containing integer periods, by these conservative bounds. This enormous upper sufficient radius is not a minimal necessary radius and not a computational recommendation.

### Matched pressure sign margin

With frozen ε_L=1/(16V), effective normalized-volume regulator 1/16. Jensen on normalized periodic measure gives
    Be_per≥(17/16)log17−1>9/8
since log17>2. The independent periodic matched calculation reports rigorous sign intervals raw full z_per∈[−9,−7] and raw rr t²-coefficient∈[15,17] (53defb9d... and associated arithmetic audit; use only after its full independent verification). These are separate regulated log-integral margins, not implied by the raw signed polynomial margins above.

At d≥10^22 (L≥10^44) calculator gives e_H1≤1.985e−6, e_Z≤1e−12 (rounded deliberately coarsely). Taper and actual density estimates from f765e984... then give explicit simplified matched-receiver error:
- τ≤7e−22; u/ω sup≤47/68, z_min≥280, tildeρ max≤17. log(1+16·17)<6 (e^6>2.7^6>273). Thus fixed entropy Lipschitz bound L_f≤7, L_g≤1.
- e_A,p≤2115 d^-1 τ^(1/p), e_ω,p≤2 e_A,p. Normalized density L¹ error ≤2e−13 using the e_Z bound and z_min≥280. Consequently e_B≤1.5e−12, e_C0≤3e−13, e_Be≤2e−12, Be_min>1.
- On plateau actual receiver difference ≤3e−10 by the explicit reciprocal normalizer and log difference bound in f765e984... . On taper sup Wmat_L≤116, sup Wmat_per≤100, sqrtτ≤3e−11, so normalized L² receiver difference e_Wmat≤7e−9. All elementary inequalities rounded outward; use 8e−9 if adding the plateau 3e−10 explicitly.
- e_H1≤1.985e−6; e_H,2 is even smaller (direct e_Q and modulation terms). Using (C) with a_Wmat≤200, a_H1≤7396 and τ term, matched rr contraction error <.001; full matched initial pressure error <.001 as well (can conservatively use e_H≤e_H1 here, verified by the same formulas).
Thus paired with rigorously certified periodic matched margins, all original four strict **raw/matched** initial signs are ensured at L≥10^44. This remains conditional if the periodic log-weighted quadrature/rounding certificate is not accepted. The explicit unresolved inequality in that case is proof of those signed periodic log-integral intervals, and none of our radius estimates substitutes for it. No high-density/high-output label inferred.

## 4. Separate computational domain B: compact full-pressure image bound

Let actual compact support cube halfwidth S=L+d; independently choose periodic box halfwidth B>S. For analytic exactly periodized compact velocity (no sampling), 81052943... gives
    ||H_B−H_R³||_(L∞ on support)≤C_img U/[2(B−S)]⁵,
    C_img=(1836/(4π))(77/2)<6000.
This uses full pressure as double divergence of compact Reynolds stress, fourth Newton derivative and lattice image sum. It includes zero-mode cancellation and all images, not merely a local Poisson solve. Thus in normalized raw P′/V numerator, additional domain error ≤z_max C_img U/[2(B−S)]⁵; in normalized matched pressure, domain error ≤3 C_img U/[2(B−S)]⁵ using actual receiver L¹≤3. The actual compact packet on a bigger box has same physical U,Z,ρ,ε independent of box beyond support, so no renormalization by B is permitted when comparing original fixed volume V.

This compact U stress estimate does NOT apply to regenerated v1=curl L^-1 q_L, not compact. Its actual domain image error is different as follows.

## 5. Separate regenerated v1 domain error, actual noncompact tail

For the true compact q=Sω of this original localized initial datum, ∫q=0 exactly. Choose R_s=2S enclosing its support in Euclidean ball. Write G=∇curl L^-1q, Q1=tr G², H1=m_H Q1. Actual G∈L² with ||G||₂≤||q||₂ by degree-zero Fourier operator norm; v1∈L² by compact q∈L¹∩L² and Fourier low-band split. Hence Q1∈L¹ and ∫Q1=0 by solenoidal v1 (integration by parts or Fourier). Let M1q=∫|y||q(y)|dy.

For |x|≥2R_s, subtract kernel value at x using ∫q=0. Newton kernel 1/(4π|x|) derivatives componentwise satisfy |D³|≤24/(4π)|x|^-4 (15+9) and |D⁴|≤204/(4π)|x|^-5 (105+90+9). The derivative of the ∇curl inverse tensor kernel along a vector has operator norm≤32|x|^-4 using at most 2 terms per each of 9 components and sqrt3<2, π>3; its second derivative directional version for the gradient tensor ≤512|x|^-5 (27 output entries, sqrt27<6). Along kernel subtraction path |x−ty|≥|x|/2. Consequently conservative
    |G(x)|≤C_g |x|^-4, C_g=512 M1q,
    |∇G(x)|≤C_g1 |x|^-5, C_g1=16384 M1q.
Thus Q1 tail ≤C_g² |x|^-8, |∇Q1|≤C_Q1 |x|^-9, C_Q1=2 C_g C_g1. First moment bound
    D_Q=∫|x||Q1|≤2R_s||q||₂²+π C_g²/(2R_s)^4.

For |x|=r≥4R_s, actual Hessian H1 is principal-value convolution D² Newton plus local distributional term −I Q1/3. Kernel Frobenius norm≤2|z|^-3 and its gradient≤20|z|^-4 by component derivative counts. Split source |y|≤r/2 (subtract kernel at x using zero Q1 mean) and |y|>r/2. First piece ≤320 D_Q r^-4. The leftover kernel at x times outer Q1 tail, and outer y away from x by ≥r/4, together ≤20000 C_g² r^-8 using ∫_|y|>r/2 |y|^-8=4π(r/2)^-5/5. For |y−x|<r/4 use the exact zero angular mean of the Hessian homogeneous kernel on a ball and subtract Q1(x), controlled by gradient bound at |y|≥3r/4; integral |z|^-2 dz finite, giving ≤200 C_Q1 r^-8. The local delta term absorbed in C_g² coefficient. Thus explicit conservative
    |H1(x)|≤320 D_Q r^-4 + (20000 C_g²+200 C_Q1)r^-8.

G and H1 are L¹ by these tails and local smooth L²; their zero Fourier modes vanish (actual bounded symbol times q or Q1 transform tending to zero at k=0). Their absolutely convergent periodizations have exactly Fourier coefficients of the periodic multipliers applied to periodized q,Q1. In particular analytic periodic regenerated gradient G_B=Σ_n G(x+2Bn), not the unrestricted assertion that v1 itself has absolutely summable periodization (v1 has slower possible decay).

Take independently B≥3R_s. For x in full periodic cell |x|∞≤B and nonzero n, |x+2Bn|≥(2|n|∞−1)B≥B|n|∞≥2R_s. Lattice sum Σ_(n≠0)|n|∞^-4 =24ζ(2)+2ζ(4)<52 by simple integral upper (strict), and same upper for power8. Therefore E_G=G_B−G has sup≤e_g=52 C_g/B⁴. Quadratic periodic source differs from periodized true Q1 by actual image cross terms:
    Q1_B−Σ_n Q1(x+2Bn)
      =2tr(G E_G)+tr E_G²−Σ_(n≠0)tr[G(x+2Bn)²].
Hence ||difference||_(2,cell)≤E_Q=2e_g||q||₂+2 e_g² (2B)^(3/2), using Σ|G_n|≤e_g. Periodic Hessian multiplier L² norm≤1 gives same bound for its output. The remaining periodized H1 images over receiving support |x|≤R_s satisfy
    e_Himg≤52·320 D_Q/(2B−R_s)^4
             +52(20000 C_g²+200 C_Q1)/(2B−R_s)^8,
because |x+2Bn|≥(2B−R_s)|n|∞≥4R_s. Thus the actual regenerated pressure contraction domain error is bounded:
    raw normalized rr:   E_rrdom≤(||ω||∞/sqrt Z) E_Q + e_Himg.
    matched normalized rr:
       E_rrdom_mat≤[(b_max+1)/Be](||ω||∞/sqrt Z) E_Q +3 e_Himg.
Here physical ω compact, ∫|ω⊗ω|/Z=1, ||ω⊗ω||₂/Z≤||ω||∞/sqrt Z, ∫matched receiver absolute≤3. These are separate from compact U image estimate; no phase independence or vanishing overlap assumed. Domain error for raw numerator per V multiplies E_rrdom by actual z_L=Z/V.

## 6. Explicit independent pair conditions and large-scale simplification

Given verified envelope margins, sufficient pair inequalities for analytic periodized fields are
    P′_per−e_Pprime−z_max C_img U/[2(B−S)]⁵ >0,
    Crr_num,per−e_rr−z_max E_rrdom >0,
    (matched negative margin)−e_mat_full−3 C_img U/[2(B−S)]⁵ >0,
    (matched positive rr margin)−e_mat_rr−E_rrdom_mat >0.
Use actual upper U,z_max and Be lower from previous sections. One can choose B sufficiently large at each fixed L; do not identify their error sources or adapt ε with computational box. Mesh alias/roundoff are a **third independent** requirement (81052943...), not covered by these pair inequalities.

For crude explicit pair L≥10^44 and B≥L², with L containing integral periods, d=√L, R_s≤4L, support volume≤16L³:
    ||u||∞≤47, ||ω||∞≤68, ||q||∞≤7000,
    U≤4·10⁴ L³, ||q||₂≤28000 L^(3/2), M1q≤5·10⁵ L⁴,
    C_g≤3·10⁸ L⁴, C_g1≤10¹⁰ L⁴, D_Q≤2·10¹⁵ L⁴.
Then compact image bound ≤2.4·10⁸ L^-7; rr image terms as derived above are ≤10²⁰ L^-4+10²⁴ L^(-13/2) plus smaller terms. For z_min≥280 and Be≥1 the normalization coefficients fixed (even bounding by 10⁴ is harmless), so these image errors are <10^-100 at this huge pair. All strict raw signs follow analytically; matched signs follow with audited periodic margins and <.001 envelope error. This does not certify any sampled FFT at that pair without rigorous N/tail and quadrature rounding, and is not a practical grid prescription.

## 7. Correct scaling/sector order

Volume-matched ε=1/(16V) is specific to the frozen envelope experiment. To force the actual high-density receiving mask ρ>a Z after localization, exact NS dilation b gives ratio ρ_b/Z_b=b²ρ/Z; with base plateau ρ/Z~V^-2, choose b≫V if needed. Sharper jerk cutoff K^5=Z²/M transforms K_b/b=b^(-4/5)K_L, with K_L~L^(3/5) initially, so b≫L^(3/4) is enough to shrink cutoff in base wave units; density scale requirement stronger. Direct cutoff c^(2/5) behaves differently, relative b^-1/5. High-output projection controlled by actual smooth multiplier and low/high cancellations; no label inherited automatically.

If fixed physical regulator ε_phys is required after dilation, base effective periodic regulator V ε_phys/b³ tends to zero when b≫V. To simultaneously keep effective regulator 1/16 would instead require b³=16V ε_phys, i.e. b~L, incompatible with b≫V in large-envelope limit. Thus either use co-dilated regulator (fixed diagnostic convention transformed with field), or treat a separate fixed-physical-ε small-effective-regulator limit with its own audited signs. The original CORE existence proof chooses finite L first, then b large, and audits ε→0 and output/mask limit in that order. Our matched ε=1/16 construction certifies raw/matched origin signs, not automatically the high-sector classification or later actual finite history.

**GLOBAL REGULARITY — OPEN.** Constructive envelope/domain estimates remove the unjustified finite-radius transfer step, but do not establish later coupled high-frequency regeneration or a universal bound.