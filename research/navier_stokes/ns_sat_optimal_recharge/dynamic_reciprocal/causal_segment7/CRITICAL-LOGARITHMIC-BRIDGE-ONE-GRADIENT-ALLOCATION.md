# Critical logarithmic bridge and exact Q^-1 alternative: one gradient allocation

25 December 2026. **Exact bound of the raw/modifed geometry difference from local velocity increments, optimized integrated-tail logarithmic exponents, and an alternative one-budget closure of the complete near/intermediate joint source out to a small fixed multiple of Q^-1.** The Q^-1 alternative uses a newly selected admissible weak-contraction envelope; it is not stacked on the earlier full envelope. Original 3/4 D3 reserve stays exactly 3/4. The genuine outer critical sector is still OPEN. Preserve the memory telescope, incomplete-cycle terminal law, previous unconditional sectors and all exact projection identities.

## 1. Audit raw-minus-modified, no separate estimate of its constituent angular terms

Same smooth unforced solenoidal R³ flow, E=||u||₂²/2, Z=||ω||₂²=||∇u||₂², A2=||Δu||₂², M=max Z, Q=M/Z0, L=log Q. ν>0. Let C_S be any fixed homogeneous Sobolev constant ||f||₆≤C_S||∇f||₂ (same constant or larger for vector/tensor fields). Original physical energy ∫Z≤E0/ν. Known record-dependent local smoothing G0=||u||∞≤C Q,G1=||∇u||∞≤C Q² is used for earlier endpoint estimates, not the new angular difference estimate.

Use actual centered pair d=δu,q=n·d,H=δh, h(u)=|u|u, J=H·d, κ=1/4, c=3/(8π), g=sqrt(2/3)|u|^1/2 u, Dg=ν||∇g||₂², D3=Dg+Dc. Previously proved J≥w|d|², |H|≤2w|d|, J≤2w|d|²≤3|δg|², w=(|U|+|V|)/2. Full current matrix K0=ρ^-3(κI+3nnᵀ), actual DK0 as in material ledger.
**Exact algebra:**
Hᵀ(DK0)d = ρ^-4[3(1−κ)qJ+3|d|²(n·H)−15q²(n·H)];
modified scalar separation =−3(1+κ)qJ/ρ⁴;
T[d,d,H]=ρ^-4[6qJ+3|d|²(n·H)−15q²(n·H)]
is their difference, where T=∇³(1/ρ). Thus raw geometry−modified geometry=T exactly, encompassing scalar pressure-kernel cancellation and anisotropic/angle terms. Current force and ordinary radial cutoff drift are unchanged. In a ring use only this difference, never add raw and modified as independent production.

At fixed y, by full local increments and Sobolev,
||d||₂≤ρ sqrt Z, ||d||₆≤2 C_S sqrt Z,
||d||₃≤sqrt(2C_S) sqrt(ρ Z);
||δg||₂≤ρ||∇g||₂, ||δg||₆≤2 C_S||∇g||₂,
||δg||₃²≤2 C_S ρ||∇g||₂².
Also |T[d,d,H]|≤24ρ^-4|d|²|H|≤72ρ^-4|d||δg|², by |H||d|≤2w|d|²≤3|δg|². Apply Hölder in X to the joint exact difference AFTER algebra. For any nonnegative radial shell allocation ξ(ρ,t),
**|(c/3)∫∫ ξ T[d,d,H]|≤(C_T/(2ν)) Dg ∫ ξ sqrt(ρZ) dρ/ρ, C_T=72(2C_S)^{3/2}.**
Indeed the X product is ≤(2C_S)^{3/2}ρ^{3/2}sqrt Z||∇g||₂² and angular measure 4π, so (72c/3)4π=36; integrating ρ^-1/2 over 0<ρ≤R gives C_T=72(2C_S)^{3/2} as the coefficient of sqrt(RZ). This is safe coarse constant, no global gradient maximum used. A signed angular covariance can of course improve the actual value; we do not assume it vanishes. It is an instantaneous estimate on existing smooth strips and uses no assumption ∫Dg finite.

## 2. Logarithmic exponents: pointwise, integrated and moving endpoint are different

Prior admissible weak contraction criterion on a shell: ρ(-q)_+≤ν η(ρ). Its entire upper cost is K_η Dg∫ η dρ/ρ, K_η=4πc(1+κ)=15/8; choose ∫η≤1/(4K_η)=1/[16πc(1+κ)] so total ≤Dg/4. This is one parameterized family of previously proved weak masks, not a fixed physical property. The integrated-tail method below preserves the explicit chosen profiles in this family; it does not assume all possible radial envelopes have the same tails.

For the previously discussed profile η=a/(1+log(R0/ρ))², a=1/(4K_η), pointwise domination (C_T/2) sqrt(ρZ)/ν ≤K_ηη is possible throughout ρ≤16r0 Q^-1(1+L)^-p when p≥4 and r0 sufficiently small. Put y=log(R0/ρ); e^-y/2(1+y)² decreases for y≥3. At outer boundary the bound is √(16r0 Z0) (1+L)^-p/2 [1+log(R0/(16r0))+L+p log(1+L)]², hence p≥4 sufficient with small r0. For Z=M and boundary ρ the scalar ratio grows like L^(2−p/2) for p<4. This is sharp for that *pointwise envelope comparison*, NOT sharp for NS or the integrated problem. CORE checked exact dyadic scalar powers in separate audit.

**Sharper integrated allocation (same complete weak envelope outside, no new draw):**
η_γ(ρ)=γ/[4K_η(1+log(R0/ρ))^{1+γ}], γ>0,
∫₀^{R0}η_γ dρ/ρ=1/(4K_η).
Let R_B=r0 Q^-1(1+L)^-p, with p>1/2 and p≥2γ, choose r0 small and 16r0<R0. For example γ=1/4, any p>1/2. Keep the previous bound with this same explicit admissible profile. The smooth dyadic selectors θ(r_j/R_B)=1 for r_j/R_B≤8,0 for ratio≥16 encompass **all separations ρ≤2R_B** (annuli r_j/4≤ρ≤r_j), with support ρ≤16R_B. Thus exterior weak compression spend is at most
Dg/4 [1−(1+log(R0/(2R_B)))^-γ].
The entire new ring difference cost is ≤(sqrt(32) C_T/ν) sqrt(R_B Z)Dg (use physical support ≤32R_B, conservatively). Put d0=log(R0/(2r0)); it fits within the remaining tail capacity Dg/4(1+log(R0/(2R_B)))^-γ as soon as
4 sqrt(32) C_T sqrt(r0 Z0)/ν ·(1+d0+p)^γ≤1,
since Z≤Z0Q, [1+d0+L+p log(1+L)]≤(1+d0+p)(1+L), and p/2≥γ. Such r0>0 exists (sqrt(r0)log^γ(1/r0)→0). No pointwise comparison required. This is a true integration improvement over p≥4. If choosing the earlier γ=1 profile it instead requires p≥2 for this tail method.

For the raw current stock, previous exact unfinished-cycle telescope has S_R≤C G0 Z R² and absolute moving-cutoff transfer ≤C∫Q²(−dR²). At R≤C R_B, integration by parts proves bounded transfer via ∫(1+L)^-2p dL, hence p>1/2. The borderline p=1/2 diverges in this scalar test, not a proof of PDE failure; an extra factor (1+log(1+L))^{-(1+ε)/2} in the radius gives the ordinary integrable iterated-log correction. At any Q for which R_joint is already bigger than R_B no new ring added; otherwise take max and apply this tail estimate only on the added ring, retaining all older completed source sectors. This yields a joint preferred-source expansion to Q^-1(1+L)^-p (p>1/2 with γ=1/4) **with the same entire exterior weak envelope**, and the single original Dg/4 allocation. It does not declare the remaining log interval insignificant.

## 3. NEW exact Q^-1 variant: explicitly reallocate one quarter, do not claim both envelopes simultaneously

We can go further without the Stieltjes logarithmic loss by charging the actual moving radial boundary with the **same Dg quarter** instead of requiring its energy-only absolute time action to be finite. This alternative keeps the desired 3/4 reserve, preserves all *unconditional* proved sectors, and uses a newly chosen admissible weaker outer weak-contraction mask (1/8 rather than 1/4). Do not combine with the full original weak mask of Section 2; that would be double use. Both are legitimate alternative ledger choices. No assertion that this extends every point of the old largest weak mask simultaneously.

Let R_c=r_c Q^-1. Current F_j=(c/3)∫χ_j HᵀK0d≥0. Since ||κI+3nnᵀ||=κ+3, |H||d|≤2w|d|²≤3|δg|², and spherical chord Jensen ∫Ω∫|δg|²≤(4π/3)ρ²||∇g||₂²,
**F_j≤(13/8)(Dg/ν)∫χ_j(ρ)ρ dρ.**
Use the same smooth shell-only θ, choose ||θ'||∞≤1/4 (transition ratio 8..16 of width 8). On the moving-cutoff transition, |θ_j'|≤4 L'. The nonnegative shell partition has ∑ transition χ_j≤1 and support within physical ρ≤32R_c (conservative for the actual annuli). Direct radial integration gives ∑ transition F_j≤(13/8)(Dg/ν)∫₀^{32R_c}ρ dρ=832R_c²Dg/ν. Its negative bookkeeping derivative B_c=∑θ_j'F_j therefore satisfies
**0≤−B_c≤C_B R_c² L' Dg/ν, C_B=4·832=3328.**
These constants use angular averaging of actual local increments; not a maximum of |u| or ∇u.

To control L' use the exact enstrophy law. P≤||∇u||₂||ω||₄²≤C_S^{3/2} Z^{3/4} A2^{3/4}. Maximizing a x^{3/4}−νx over x≥0 gives 27a⁴/(256ν³), so
H=P−νA2≤ (27/256) C_S^6 ν^-3 Z³,
Z'=2H, **L'≤(27/128) C_S^6 ν^-3 M²** a.e. (zero away from active new records). Thus
−B_c ≤702 C_S^6 r_c² Z0² ν^-4 Dg.
Choose r_c such that r_c≤ν²/(sqrt11232 C_S³ Z0); then this is ≤Dg/16. The exact geometric difference estimate from Section 1 on physical ρ≤32R_c gives ≤sqrt(32) C_T sqrt(r_c Z0)/ν ·Dg; choose also r_c≤ν²/(8192 C_T² Z0), and 32r_c<R0. This is ≤Dg/16. These are explicit sufficient constants (not empirical parameters).

The previous terminal bound using G0≤C Q still gives F_θc≤C G0 Z R_c²≤C even at Q^-1. Crucially its moving-cutoff derivative has now been estimated using actual Dg, not by an uncontrolled ∫L' term and not by assuming ∫Dg finite. The current material balance with this cutoff has A+G_raw = F_θc'−B_c. Replacing G_raw by G_mod requires exactly the one T-difference from Section 1. So the genuinely combined preferred pre-square current source through this near/intermediate region is bounded in the sense
R_inner ≤ F_θc' + Dg/16 + Dg/16,
with its correct geometric sign and no separate pressure/viscosity expenditure. For extension of the earlier R_joint region use only new ring between θ(R_joint) and θ(max(R_joint,R_c)), where ψ history is absent. Old cutoff transfer is already absolutely integrable; subtracting its exact derivative from new one gives finite known terms, and when R_joint dominates the additional ring vanishes. All prior conditional source bounds retain their own allocations; no previous square is counted twice.

## 4. Single physical dissipation allocation table

Physical D3=Dg+Dc in original Y identity. Current near joint material derivative is an endpoint/transfer representation, not an extra physical viscosity.

| Allocation | Integrated-tail log version | Alternative Q^-1 version |
|---|---:|---:|
| Previous unconditional microscopic, memory, low/far and other closed sectors | no new D3 | no new D3 |
| Old weak mixed-viscosity exterior, exact square retained there | ≤Dc/4 | ≤Dc/4 |
| New near-ring raw/modifed difference | subset of same Dg/4 radial tail | ≤Dg/16 |
| Moving near cutoff beyond already controlled joint radius | uniform endpoint/Stieltjes cost (zero new D3) | ≤Dg/16 |
| Remaining exterior weak compression | complement of same Dg/4 radial tail | ≤Dg/8, admissible eta integral ≤1/(8 K_eta) |
| Total grad + curvature used | ≤Dg/4+Dc/4=D3/4 | ≤Dg/4+Dc/4=D3/4 |
| **Single retained physical reserve** | **≥3D3/4** | **≥3D3/4** |

The old parameterized weak-mask lemma remains valid for any admissible eta. In the alternative we explicitly choose the smaller outer envelope; retaining the full earlier maximal envelope and adding the two 1/16 shares would consume extra Dg and is NOT asserted. For the integrated-tail version the chosen profile retains its full outer mask, with actual missing tail allocated once. In both versions the old original D3 is used only once; radial/record/angle interface bookkeeping does not generate dissipation.

When moving the new exact nonnegative current ring stock derivative to the left, its value is bounded on every prefix and is a part of F0, hence Ψ=S_net−F_ring≥Y. Current pressure/viscous/geometry on this ring is treated jointly before square; if expressed after square completion, only its net source MINUS the corresponding negative square is covered. This is explicit signed reallocation of that square, not dropping it and later claiming it again. Keep the complement's exact complete square and nonnegative history interface. Thus the alternative gives a true net inequality on each smooth prefix, with known integrable terms:
**Ψ' + (3/4)D3 + Q_exterior + I_transfer ≤ C0 S_net + C_known + R_outer,Q.**
Here ∫S_net is uniformly finite as proved, and C_known includes previously bounded signed derivatives/transfers. R_outer,Q consists of the still-uncontrolled high projected pressure outside the updated actual near region, the remaining adverse current mixed/curvature viscosity outside its established weak and favorable strong sets, and strong exterior compression outside the newly selected weak threshold. These are the ACTUAL residuals on radii beyond a small fixed multiple of Q^-1 (or larger old adaptive near region), not the formerly problematic log gap. An unconditional uniform upper prefix of their signed sum STILL is not established. The integrated inequality suffices for prior R³ continuation if that joint residual prefix can be bounded. No global proof.

## 5. Exact outer Hessian pressure-filter correlation (no new debit)

For any smooth radial nonincreasing cutoff χ_R(r)=χ(r/R), equal1 near zero, the bare Hessian kernel K_H=Hess(1/ρ) away from zero is traceless. Its increment multiplier M_H(k)=∫χ_R K_H (1−cos(k·y))dy has transverse eigen m_T and longitudinal eigen −2m_T. If g is solenoidal, integration by parts in y gives transverse multiplier m_T=(4π/3)∫χ_R'(ρ)[1−b_ρ(k)]dρ, where b_ρ is the normalized uniform ball multiplier 3(sin x−x cos x)/x³, x=ρ|k|. Indeed the full-sphere transverse second moment of cos is (4π/3)b_ρ(k); no isotropy of u is assumed. Thus m_T=−(4π/3)(I−ℬ_R), where ℬ_R is a normalized scalar convolution average, positive spatial kernel, mixture of ball averages with measure −χ_R' dρ. For signed radial ring differences the same representation is the exact difference of these operators.

Let a=−∇p+νΔu. The actual joint Hessian force is A_H=(2c/3)(⟨Dh a,M_H u⟩+⟨h,M_H a⟩). Split only the exact transverse/longitudinal action of the pressure projection and use symmetric Dh, Dh(u)u=2h(u). Then
A_H=(2c/3)(⟨a,[Dh,m_T]u⟩+3ν⟨h,m_T Δu⟩)
= **(1/3)⟨a,[Dh,ℬ_R]u⟩+D3+ν⟨h,ℬ_R Δu⟩**.
Here [Dh,ℬ_R]u=Dh(u)ℬ_Ru−ℬ_R(Dh(u)u); full actual pressure remains inside a. The local D3 cancels exactly when taking a difference between two radial cutoffs; the remaining difference is the true signed commutator and filtered gradient pairing, not a new supply of D3. The commutator can also be symmetrized with an even kernel: its pairing with a is half the integral of [Dh(U)−Dh(V)] against a_U,V and the cross velocities (a_U·δDh V−a_V·δDh U). This makes the outer angular/pressure correlation precise, but no uniform sign or full outer bound of that commutator has been proved. Do not mix this exact Hessian audit with a separately claimed full D3 reserve.

## 6. Which adversarial kinematic mechanism is genuinely excluded by full NS

For the previous disjoint dormant-block kinematic construction, each compact support has a fixed surrounding ball with zero velocity in a collar during recharge. The full **local** NS energy law ∂t e+div((e+p)u−ν∇e)=−ν|∇u|², e=|u|²/2, then requires E_B'+ν∫_B|∇u|²=0. An initially dormant isolated block cannot acquire energy. No distant scalar donor account can pay its actual local work, since pressure-work flux p u is zero in this collar. This directly excludes that proposed independent recharge mechanism, not every possible connected concentration.

Additionally full NS implies ∇p=0 in the zero collar during an interval. Green's formula with any harmonic quadratic h and the Poisson equation −Δp=∂i∂j(u_i u_j) implies ∫_B D²h:(u⊗u)=0; the compact block's integrated Reynolds stress must be isotropic. The previous radial-cutoff translated affine kinematic blocks have a strictly anisotropic quadratic stress (independent calculation in CORE note), giving a second exact full-pressure obstruction even during plateau. Local trace compatibility alone cannot detect this. For actual nonzero-collar trajectories both local energy and harmonic moments include physical boundary pressure/transport fluxes; they have no required sign. We have not proved connected outer concentration necessarily pays a divergent critical flux.

Independent exact full-pressure Fourier CORE panel includes actual H>0 examples with closing pairs and both reinforcing or opposing pressure; 792 rational rows, 8/8 native audited queries (7 SAT,1 finite UNSAT), no CDCL fallback. Example abc=(-1,-1,-1,0),h=-2,ν=.001 gives H=3933/4000>0, q=-1,q'=-997/750, pressure part -4/3 vs opposing visc +1/250; endpoint axial Hessians and actual full material gradient evolution verified. Other case H=3813/16000>0, speeds both declining, pressure and viscosity oppose compression yet weighted geometry grows. These are strict instantaneous witnesses, not cumulative or global. Archive https://github.com/Frane12/DRNAS-GENESIS/commit/b46e983e1229c0513edbf6c410d114ccf1ace1db and native artifact https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51798571296/artifacts/17853023348.

## 7. Actual NEMESIS evidence: delayed physical turn and subsequent discharge

On the ongoing same periodic row480 N64 pair (global H negative, not extreme positive-H global trajectory), both temporal lanes show accepted material weighted-stock increments switching from positive to negative across [1.020,1.021], discrete switch [1.0205,1.021]. At t1.021 S=274.8602246344 (half274.8602246359), actual full-force derivative −.502834698 (half−.502834711), actual Galerkin −.489776719/−.489776732. P−772.4031284, Vforce−524.5621637, geometry+1296.4624574; rho=.1444385321,q−.227096196 still compressing. b=1.572268789, Db≈−1.186697336, with actual full relative axial acceleration F/rho≈3.6587265. True longitudinal pressure/viscous-gradient combination, not individual pressure-Hessian terms (native arrays unavailable in the active read-only run). H−1.82614137, tail2.86323e−7. Both actual paired controls agree. Archive https://github.com/Frane12/DRNAS-GENESIS/commit/ee016557e27a5c862a262243207077146332e5af .
Post-turn accepted t1.1 S272.06767956, J_ex .17572764, q−.18926649, still compressing; P−758.1428236, ν−522.5488206, kernel+1206.4882708; material rate−74.20337337 (half−74.20337338); H−1.82341274, tail2.63774e−7. True local physical discharge; pressure and viscosity jointly 106.15% of positive kernel. Archive https://github.com/Frane12/DRNAS-GENESIS/commit/4b24821d7cd28d79258c1de55caece352551587d . The individual Dg,Dc,T budgets cannot be reconstructed from available scalar logs, so no numerical certification of the new allocation is asserted. Same process continues later dynamics. Positive-global-H N192/N224 earlier resolved gradient-tensor tests still show intense positive H and growing absolute viscosity feedback without takeover: not substituted for this pair geometry result.

## 8. Final scope

There is now a fully specified single-reserve log bridge and an alternative constant-times-Q^-1 bridge using the energy-record growth inequality once to control the moving geometric boundary. No proof that the entire outer force/critical stock is cumulatively bounded. Preserve the actual endpoint, the one physical D3, and all signed transfer correlations, and maintain unknown global regularity. Companion JS checks 512 rational exact raw-minus-modified tensor identity, optimized scalar Young factor and the single Dg allocation constants.

Independent audit of both exact allocations and the physical support factor, including derivation of 3328 from full transition partition (not shell-shape normalization), C_T, optimized Young constant and the p>1/2 integrated tail: https://github.com/Frane12/DRNAS-GENESIS/commit/ecb0b4a429664bf6e933733f73d9a95994d845e4 . This audit confirms the 1/16+1/16+1/8 shares. The Q^-1 alternative explicitly narrows the old permissible outer weak mask; the integrated-tail variant retains it. No unrelated native run was needed for exact scalar constants.

## 9. Terminal actual resolved discharge, archived independently

NEMESIS paired native adaptive periodic row480 both reached planned T=1.5, not a resource or spectral stop. Maximum S=274.8603733388 at 1.0205; paired finite-step turn verified. S(1.5)=158.5709963046/half158.5709963066, down 42.31%, rate−416.0771, Galerkin−416.2858, still q≈−.07166, b=.90695, Db=−1.58797 via actual relative material acceleration .19046775; pressure−501.36584, physical viscous force−346.15906, geometric+431.44781. Global H maximum across sampled trajectory −.034243, terminal H−1.145488. Terminal tail2.238e−7, maximum N64 tail4.519e−7 vs strict gate1e−4. All accepted sampled material rates after turn negative, no refill observed within T=1.5. This is actual local material weighted discharge during still compressive motion, one resolved observed cycle segment, not a complete radial return or proof of arbitrary later recurrence. Both 304-row N64 paired traces, N24 gated traces and native Fourier hashes preserved. Terminal SHA base 57a14c0c5c1b9ca8e9097bea3a1dfa5cf8ff3464615d747a5bb91d2530e15f9e; half 9ecdd31ac4174d05159a2750a91d93301d8a32c22177dcbcde3d98cb7a71992b. No actual terminal binary arrays were exported by the read-only run; additional Dg,Dc,T/Hessian evaluation requires deterministic replay with exact hash checks and export. No claims those numerical gradient budgets were measured. Verified full archive and reproduction instructions https://github.com/Frane12/DRNAS-GENESIS/commit/485752add9df2ab6ce3902cc419c266d904f22b4 .
