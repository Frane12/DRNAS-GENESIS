# Regularized transverse curvature, exact internal exchange and actual packet loss

Status: PROVED full vector projection identities with no singular division at vorticity zeros, exact transverse high-source transfer into existing gradient covariance, weighted record endpoint bound, and short-time actual physical transverse curvature LOSS in the orthogonal positive J' packet. OPEN cumulative critical orientation/pressure source over one arbitrary history. No new J_E/A, no D3 allocation.

Notation: raw U,Z,A, q=Sω, k̄=Y/Z, normalized enstrophy density ρ=|ω|²/Z, f=(ω·q−ν|∇ω|²)/Z, g=f−k̄ρ. b=log(1+ρ/ε)≥0 with fixed ε>0 in normalized-density units, B=∫ρb, W=b−B (signed centered weight), v=log(ρ+ε). Distinguish the augmented vector below from W. Work on smooth finite prefixes with justified cutoff limits; no uniform future higher norms.

## 1. Exact regularized transverse/longitudinal split

Fix a_*>0 in physical vorticity-squared units, constant in time; not the normalized ε and not an adaptive amplitude floor. Append fourth component X=(ω,√a_*), r_*=|ω|²+a_*, N=X/√r_* ∈S³, Q=I−NNᵀ. This is an exact orthogonal projection in augmented four-dimensional value space. On physical 3-vectors its contracted quadratic form gives precisely regularized transverse norm without inverting a degenerating projection.

For each i,j let H_ij=(∂ijω,0), α_ij=N·H_ij, Z_ij=QH_ij. Then
 F_2=Σ|Z_ij|²=Σ[|∂ijω|²−(ω·∂ijω)²/(|ω|²+a_*)],
 L_2=Σα_ij²,
 F_2+L_2=|∇²ω|².
In particular no singular definition needed at ω=0. As a_*→0 this agrees with usual tangential split wherever ω nonzero, but no singular limit is taken in estimates.

Write ℒ=D_t−νΔ. Exact full PDE gives
 ℒH_ij=R_ij=(∂ij q−Σ_k[A_ki∂kjω+A_kj∂ikω+(∂ij u_k)∂kω],0),
 A_ki=∂i u_k.
Pressure is not prescribed: q=Sω, D_tS=−S²−Ω_rot²−H_p+νΔS, and ℒq=−div F_tensor with F_tensor=∇p⊗ω+2νΣ∂u⊗∂ω. Any derivative of R_ij in time must retain these exact pressure/strain/viscous sources. The vorticity Hessian equation itself depends on ∇²q rather than an independent pressure force.

Normalized augmented direction obeys exactly
 ℒN=Q(q,0)/√r_*+ν|∇N|²N+2ν∇log√r_*·∇N.
Hence ℒQ=−(ℒN)Nᵀ−N(ℒN)ᵀ+2νΣ_l N_l N_lᵀ and ∂lQ=−N_lNᵀ−NN_lᵀ, N_l=∂lN.
Applying to Z_ij and dotting with Z_ij uses N·Z=0 and N·∂lH=∂lα−N_l·Z. The projection derivative square terms cancel, leaving exact
 ℒF_2=2Σ Z·Q R−2Σ α Z·ℒN+4νΣ_{ij,l}(Z·N_l)∂lα−2νΣ|∇Z|².
Complementary longitudinal equation:
 ℒα=N·R−να|∇N|²+Z·ℒN−2νΣ_l N_l·∂lZ,
 ℒL_2=2ΣαN·R−2νΣα²|∇N|²+2Σα Z·ℒN
        −4νΣ_{ij,l}α N_l·∂l Z−2νΣ|∇α|².
The signed ±2α Z·ℒN are exact internal projection exchange. The mixed gradient terms reconstruct −2ν|∇H|² since H=αN+Z and N·∂l Z=−N_l·Z. Adding both equations recovers exact ℒ|∇²ω|²=2Σ H·R−2ν|∇H|², no manufactured separate dissipation. Unweighted transverse diffusion square is negative; its centered W-weighted contraction need not be.

For any smooth-prefix material mask ψ and scalar time weight c(t), the exact signed weighted evolution follows from d/dt∫c ψ W F_2/Z:
 = (c/Z)∫ψ W ℒF_2
   +(c/Z)∫[D_t(ψ W)+νΔ(ψ W)]F_2
   +(c'/Z−2k̄ c/Z)∫ψ W F_2.
Same formula for L_2. Here D_tW+νΔW=2νΔv+ν|∇v|²+2g/(ρ+ε)−B' from prior density law, and product adds W(D_tψ+νΔψ)+2ν∇ψ·∇W. All moving-mask/record terms actual; no reset. In material labels use true metric diffusion. Shared W,ψ,c makes internal transverse/longitudinal exchange cancel exactly in sum; distinct weights do not. Centered high source V_h=(2ν²/Z)∫W(F_2+L_2).

## 2. Transverse-specific transfer from first derivative storage

For H_i=(∂iω,0), α_i=N·H_i=∂i√r_*, Z_i=QH_i=√r_* N_i, F_1=Σ|Z_i|²≤|∇ω|², exact ℒH_i=R_i=(∂i q−Σ_k A_ki∂kω,0). Applying identical projection calculation,
 ℒF_1=2Σ Z_i·Q R_i−2Σα_i Z_i·ℒN+4νΣ_il (Z_i·N_l)∂lα_i−2νΣ_i|∇Z_i|².
But exact
 ∂l Z_i=Z_il−α_i N_l−N(N_l·Z_i),
 Σ_i|∇Z_i|²=F_2−2Σ_il α_i Z_il·N_l+Σ_ilα_i²|N_l|²+Σ_il(N_l·Z_i)².
Thus
 ℒF_1=−2ν F_2+R_⊥,
 R_⊥=2Σ_i Z_i·Q R_i−2Σ_i α_i Z_i·ℒN
       +4νΣ_il (Z_i·N_l)∂lα_i+4νΣ_il α_i Z_il·N_l
       −2νΣ_il α_i²|N_l|²−2νΣ_il(N_l·Z_i)².
All actual terms kept. The last two are unweighted nonpositive; after W they are signed. The two mixed terms are not presumed cancellation or independent forcing. This is an exact targeted transfer of second transverse curvature into the first transverse storage, rather than total gradient covariance.

Normalize f_i=F_i/Z, bar f_i=∫f_i, D_1=f_1−bar f_1 ρ, C_i=∫W f_i=∫b(f_i−bar f_iρ), i=1,2. Then
 ℒf_1=−2ν f_2+R_⊥/Z−2k̄ f_1,
 ℒD_1=−2ν(f_2−bar f_2ρ)+(R_⊥/Z−(∫R_⊥/Z)ρ)−2k̄D_1−2bar f_1 g.
Using raw B' (not frozen) yields exact
 C_1'=−2ν C_2+∫W R_⊥/Z−2k̄ C_1−2bar f_1 C
       +2∫b'D_1 g−ν∫b''D_1|∇ρ|²−2ν∫b'∇ρ·∇D_1,
 C=∫b g.
Consequently V_h,⊥=2ν² C_2=−ν C_1'+ν times the displayed remainder. Integrating an AC weight w gives actual −ν[w C_1]+ν∫w' C_1 and weighted remainder, no reset.

Endpoint/weight part alone has proven upper bound under same weakened record weight as prior gradient-density transfer: C_1=∫b f_1−B bar f_1≥−B A/Z because f_1≥0,F_1≤|∇ω|². On growing record M=Z,Z'≥0, B≤C(1+L), A/Z≤Cν^-4 M², L=log(M/M0), from actual Jensen, GN and growing enstrophy inequality. Thus with w=M^-2(1+L)^(-p), p>2, −ν w C_1 bounded above at growing record endpoints, and ν∫w' C_1≤ν∫(−w') B A/Z≤C∫₀∞(1+L)^(1−p)dL finite. w' supported only on actual growing record times. This uses no assumed positive or negative sign of C_1, no bound at arbitrary off-record endpoints, and DOES NOT bound remaining centered projection/strain/migration terms. It is not a new independent high-curvature budget nor critical I_b transfer.

## 3. Actual physical curvature loss during positive signed J' impulse

Take the actual orthogonal high-frequency construction of prior audited note 4473c37231a34c8142ee2025c54a0ddac4a2aa3d: fixed smooth compact active u0 with W0>0 on patch, β compact, β⊥ω0 and β⊥k, perturb v_K(0)=curl(K^-7/2 β sin Kk·x). For finite T, τ=K²t, 0≤τ≤T, earlier exact mild argument established
 ω_K(t)=ω⁰(t)+γ_K+e_K,
 γ_K=e^(-ν|k|²τ)K^-3/2|k|²β sin(Kk·x),
 e_K H²=O(K^-1/2), H¹=O(K^-3/2),
 uniform τ. Therefore ω_K−ω0 L∞=O(K^-3/4) and R_K→R0 H² as shown there. Full J'/K→c_W exp(−2ν|k|²τ)>0, χ,Z' and Fisher ratio remain active. Now compute actual physical transverse curvature sign, not just its centered contribution.

Extend mild difference estimate to H⁴: common u_K H² bounded, u_K H³=O(K^1/2); H³ algebra gives nonlinear difference RHS H³≤C K^1/2 ||v_K||H⁴+lower. Heat one-derivative convolution over T/K² has factor O(K^-1), so absorb and obtain sup||v_K||H⁴=O(K^3/2) (initial same order). Actual Duhamel H⁴ remainder O(K) (subleading versus K^3/2), Fourier heat envelope H⁴ error O(K^1/2). Hence ∇H (physical third derivative of ω) has leading −K^3/2 |k|² e^(-ν|k|²τ) β cos(Kk·x) k⊗k⊗k plus o(K^3/2) in L², uniformly τ. Base derivatives bounded. N_K→N0 uniformly since a_*>0 fixed and ω convergence; N0·(β,0)=0. Thus
 K^-1 ∫F_2→(1/2)|k|⁸ e^(-2ν|k|²τ)∫|β|².
Furthermore ∇Z=Q∇H+∇Q H. The second term has L² bound ≤C||∇N||₄||H||₄=O(K^5/4): ||∇ω||₄ bounded from explicit leading packet and H³ remainder, and ||H||₄≤C||H||₂^(1/4)||∇H||₂^(3/4) plus lower norm =O(K^5/4). First term retains leading because Q_K→Q0 uniformly and Q0β=β. Weak cos² averaging gives
 K^-3 ∫Σ|∇Z_ij|²→(1/2)|k|^10 e^(-2ν|k|²τ)∫|β|².
All nonviscous/exchange terms in integrated ℒF_2 are subleading at this scale. In detail ||R_H||₂=O(K^1/2) by ∂²q products (ω,S bounded, their first derivatives L4 bounded, ∂²S,∂²ω L2 O(K^1/2)) and other stated terms; ||Z||₂=O(K^1/2), so first contraction O(K). ℒN L² bounded by q and ∇N² on fixed a_*, αZ L²≤||α||₄||Z||₄=O(K^5/2). The projection gradient exchange is O(K^11/4) using Z L4=O(K^5/4),N_l L4 bounded, ∂α L²=O(K^3/2) (from ∇H and H∇N). All little-o of K³. Integrating ℒF_2 over space (material transport and spatial diffusion integrate zero) yields the actual derivative limit
 K^-3 d/dt∫F_2 → −ν |k|^10 exp(−2ν|k|²τ)∫|β|² <0
uniformly on 0≤τ≤T. Hence physical transverse curvature is strictly DECREASING on this scaled-time interval for large finite K, despite full signed J'>0 and positive centered T_h. Its weighted contribution to J' is not literal production of physical curvature; the curvature is above mean density and dissipating at a fast t~K^-2 scale, while the signed differentiated redistribution functional grows. This makes the distinction precise in actual full 3D dynamics, not a prescribed local model.

The signed positive J' impulse is O(1/K), while the absolute physical curvature store loss over the interval is O(K). These refer to different observables and normalization, not energy discrepancy. Donor transfer energy bounds do not directly control either curvature or its centered sign. Different K fields do not represent infinitely many recurrences of a single fluid. The general cumulative pressure/strain/migration coupling remains open; no universal reversal or self-braking asserted. GLOBAL REGULARITY — OPEN.
