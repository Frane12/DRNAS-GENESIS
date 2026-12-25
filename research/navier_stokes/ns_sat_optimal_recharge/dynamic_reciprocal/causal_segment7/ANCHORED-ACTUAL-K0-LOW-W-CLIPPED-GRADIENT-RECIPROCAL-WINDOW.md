# Actual exterior low-amplitude clipped gradients: partner subthreshold and reciprocal endpoint window
25 Dec 2026. **Actual disjoint original full-h K0 mixed-viscosity source allocations**, including one whole remaining low-speed window on adaptive shell radii. No universal closure, no pressure cancellation assumed or extra D3. Previous original Q ownership maintained; direct estimates leave Q untouched and explicit matching half-square replacements below are only on fresh untouched coefficients.

## 1. Exact local sublevel gradient estimates (purely spatial at every actual time)
For scalar v=u_i, define primitive T_L(v)=clip(v,−2L,2L). Integration by parts gives
∫1_{|v|<2L}|∇v|³ = −∫T_L(v) div(|∇v|∇v) ≤ C L√(ZA),
A=||Delta u||₂²,Z=||grad u||₂².
Weak clip chain valid by smoothing; gradients vanish a.e. on level sets. Boundary at spatial infinity using cutoff R gives ≤C L Z/R→0. div term bounded a.e. by C|∇v||D²v|, integrable. Sum components and tensor norm equivalence gives ∫_{|u|≤2L}|G|³≤CL√(ZA). More generally use |∇v|^{p−2}∇v for p∈[3,5], then Sobolev interpolation yields ∫low |G|^p≤C_p L Z^{(5−p)/4} A^{(3p−7)/4}. No pressure, no time derivative, no time-level boundary. L can be any current measurable positive scalar.

At fixed y with actual w=(|U|+|V|)/2≤L, both endpoint speeds≤2L and ∫masked(|G_U|³+|G_V|³)≤CL√(ZA). The original direct full-h |Gamma−L_square|≤C |d|grad² therefore costs per shell (rho~r_j)
C r_j L^{2/3}(ZA)^{7/12}, or C L r_j^{2/3} Z^{2/3}A^{1/3},
using first ||delta u||₃≤r_j ||grad u||₃, second masked ||delta u||₃≤C L^{1/3}(r_j√Z)^{2/3}. With R_nu=(Z+a)/(ZA)^.75,a=A/M²,x=r_j/R_nu>1, normalized to Z+a, ratios are x[L/(ZA)^.25]^(2/3) and x^(2/3)L/[(Z+a)^(1/3)(A/Z)^(1/6)]. Thus either cap L≤(ZA)^.25 x^[-3(1+delta)/2] or L≤(Z+a)^(1/3)(A/Z)^(1/6)x^[-(2/3+delta)] yields geometric cost x^-delta(Z+a). These direct new actual subthresholds (root independent proof) do not consume Q. Include only untouched remaining masks.

## 2. Companion outer partner subthreshold
Use actual original full-h G−Q/2≥O/40−110000 P, proved in 6afef4d4... ; O=r|grad U|²+s|grad V|²,P=s|grad U|²+r|grad V|². On current w≤L, partner convolution estimate improves by clipped gradient:
∫dxdy chi_j rho^-3 1_{w≤L}|V||grad U|²
≤ ||K_shell*(|u|1_{|u|≤2L})||₃ · ||grad u 1_{|u|≤2L}||₃²
≤ C_j L^{2/3}(ZA)^{1/3},
C_j=min(r_j^-1/2 sqrt(E), E^1/4 Z^1/4),
where ||K_shell||_{6/5}≤Cr_j^-1/2, ||K_shell||₁≤C and ordinary u L2 or L3. K_shell=chi_j rho^-3 scalar nonnegative kernel. Symmetric term same. Let R_far be previous two-clock outer threshold, and apply on untouched exterior r_j<R_far (already paid r_j≥R_far excluded), define
L_partner,j = [(Z+a)(r_j/R_far)^delta / (C_j (ZA)^(1/3))]^(3/2).
On remaining actual w≤min(Wcrit_j,L_partner,j), partner cost ≤C(r_j/R_far)^delta(Z+a), summable geometrically inward from R_far (if R_far>R0 simply smaller cost). Retain exactly half matching fresh Q; select after above direct masks if combining. No prior Qstar is consumed. This may enlarge direct subthreshold near outer radius (ratio of first partner bound to first direct bound r_j^-3/2 sqrt(E)(ZA)^-1/4), not asserted always. Positive own Hess share is same physical G, not extra dissipation.

## 3. Weighted clip and crucial reciprocal endpoint on actual low-speed surviving window
For alpha in (0,1), T'_{L,alpha}(v)=1_{|v|<2L}|v|^-alpha, T(0)=0, norm ≤C_alpha L^(1−alpha). Integration by parts as in section1 gives ∫1_low |v|^-alpha|∇v|³≤C_alpha L^(1−alpha)√(ZA). Use w≥|v|/2 at each endpoint and marked both speeds≤2L, obtaining ∫masked w^-alpha (|G_U|³+|G_V|³)≤C_alpha L^(1−alpha)√(ZA). At zero component gradient vanishes a.e.; justify via bounded approximating derivatives and monotone convergence. Full-h explicit residual after prior matching half-square (fresh selected coefficient) is ≤C |d|²/w grad². Hölder:
∫masked |d|²/w grad² ≤ || |d|² w^(−1+2alpha/3)||₃ · (∫masked w^-alpha grad³)^(2/3)
≤ C ||delta u||_(3+2alpha)^(1+2alpha/3) L^[2(1−alpha)/3](ZA)^(1/3).
Sobolev plus translation gives per shell
C_alpha r_j^(1+2alpha/3) L^[2(1−alpha)/3] Z^(7/12−alpha/6) A^(7/12+alpha/2).
Ratio to direct first bound = [r_j A^(3/4)/(L Z^(1/4))]^(2alpha/3). This improves in some local scale ranges only; α=1 is not justified by this particular unbounded primitive.

**Actual α=1 endpoint, no divergent constant:** after prior new low-chord and high-speed masks, the true still-unpaid exterior region satisfies
T_j/4 < w < Wcrit_j, T_j=(R_nu/r_j)^delta0(1+a/Z), and Wcrit_j/T_j≤x^(2+2delta0) (exact formula in 8fe62d9c...). This remains true after all other disjoint allocations. Set T=T_j/4>0,L=Wcrit_j. If L≤T region empty. Define bounded primitive F'_{L,T}(v)=1_{|v|<2L}/(|v|+T), F(0)=0, norm≤log(1+2L/T). Since w≥T and w≥|v|/2 at each endpoint, 1/w≤3/(|v|+T). Exact spatial integration by parts as before yields
∫_{T≤w≤L} w^-1 (|G_U|³+|G_V|³) dx ≤ C log(1+2L/T)√(ZA)≤C(1+log x)√(ZA).
This uses actual LOWER threshold inherited from a prior paid sector, not assumed generic nonzero velocity. No singular α constant and crucially only log x, NOT unbounded additional global record log. Hölder with alpha=1 and ||delta u||₅≤r_j ||grad u||₅≤Cr_j Z^(1/20) A^(9/20) yields (check θ=9/10)
explicit loss ≤ C r_j^(5/3) Z^(1/12+1/3) A^(3/4+1/3)(1+log x)^(2/3)
= C r_j^(5/3) Z^(5/12) A^(13/12)(1+log x)^(2/3).
Large chord uses direct |d|²/w estimate, small chord uses original exact fresh matching half-square. With r_g=√(Z/A), normalize:
r_j^(5/3) Z^(5/12) A^(13/12)/(Z+a)= x (r_j/r_g)^(2/3).
Thus the **entire actual remaining low-w window on every shell satisfying**
r_j≤r_g x^[-3(1+delta1)/2]/(1+log x), x>1, delta1>0 fixed,
has explicit absolute residual ≤C x^-delta1(Z+a). Geometric shell sum then uniform time integral independent of number of records/scales. This is a new sufficient radius selection, not just another amplitude cut. On previous far, direct, Tlog, favorable relative-gradient and partner allocations it gives no second credit (exclusive current untouched coefficients only). No intermediate radius crossing assumed. For adverse illustrative Z~Q,A~Q³, R_nu~Q^-2,r_g~Q^-1, this radius may lie below former Q^-1 joint radius; for illustrative recovery Z~Q,A~Q², R_nu~Q^-1.25,r_g~Q^-0.5, resulting radius near Q^-0.95 for small delta1 up to log, potentially larger than older joint near radius. Scaling illustrations not dynamics predictions. Actual shell selection can be empty, no global closure. No change to physical reserve 3/4 D3.

## 4. Remaining obstruction
On actual untouched full-h mixed residual after these new allocations, r_j>R_nu,r_j<R_far, w<Wcrit_j and |d|²>w max(T_j,Tlog), outside all favorable local cones and prior exact source masks. In addition it fails direct/partner low-w subthresholds and reciprocal endpoint radius condition in section3. These conditions do not establish that the remaining source is zero or cumulatively finite; pressure and dynamic amplitude threshold crossing cost remain precisely as in original ledger. Never use these alternative square allocations in the full scalar viscosity removal representation that returns D3. All constants independent of number of time episodes and shell count for the selected sectors only. Global regularity remains open.
