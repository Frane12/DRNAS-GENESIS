# Coupled isotropic–anisotropic pressure feedback: shared Poisson source and signed causal curvature

25 Dec 2026. **Exact decomposition of the same q=tr(∇u²) source into scalar and anisotropic pressure response, actual strongest-field signed curvature audit, exact causal event and record-action kernels.** No universal pressure sign, no new energy debit, 3/4 D3 untouched. Unweighted R_rem remains open.

## 1. One pressure equation and one vorticity geometry

Full incompressible NS, D_t=∂t+u·∇, G=∇u,S=sym G,Ω=skew G, ω=curl u. q=tr G²=|S|²−|ω|²/2, −Δp=q, K=∇²p=K⁰−(q/3)I, K⁰=ℒq with ℒ=(∇²−IΔ/3)(−Δ)^−1. On R³/full periodic mean-zero q, ∥K⁰∥₂²=(2/3)∥q∥₂², ∥−qI/3∥₂²=(1/3)∥q∥₂²; these parts cannot evolve as independently assigned pressures. Their pointwise contractions still depend on geometry.

Global enstrophy P′ pressure source **Π=−∫ω·Kω=Π_iso+Π_an**, with Π_iso=(1/3)∫q|ω|² and Π_an=−∫K⁰:(ω⊗ω). This trace does NOT cancel here (unlike relative-gradient tracefree δS pressure contraction). The isotropic term is explicitly
Π_iso=(1/3)∫|S|²|ω|²−(1/6)∫|ω|⁴.
D_tω=Sω+νΔω, D_tS=−S²−Ω²−K+νΔS. For ξ=ω/|ω| nonzero, D_tξ=(I−ξξᵀ)Sξ+ν(I−ξξᵀ)Δω/|ω|. Pressure has no direct curl forcing; it changes later vortex geometry through S. Along actual material ξ,
D_t[−ξᵀKξ]=(D_t q)/3−ξᵀ(D_t K⁰)ξ−2(D_tξ)ᵀK⁰ξ.
No unit ξ used at zeros. Orientation and eigenvalues of actual K⁰ may change, and same magnitudes can give changing contraction.

Exact trace equation by material derivative:
D_t q=−2tr G³−2S:K+2νtr(GΔG).
Since tr G³=tr S³+3tr(SΩ²), Ω²=(ωωᵀ−|ω|²I)/4, tr S=0, we get
**D_t q=−2tr S³−(3/2)ω·Sω−2S:K⁰+2νtr(GΔG).**
K⁰ and scalar q are therefore fed by the SAME deformation/vorticity/pressure interaction, not independently. Actual stretching ω·Sω>0 contributes negative to D_t q, which by itself tends to negative scalar pressure-curvature; trS³ and S:K⁰ terms can offset it. Viscous trace is not a Frobenius norm. Actual material K⁰ law (previous proof) D_tK⁰=ℒ(D_t q)+[u·∇,ℒ]q; do not omit transport commutator. Both parts integrate history of exact q.

## 2. Shared scalar/tensor contraction, no lost signs or duplicated projection

Let W=ω⊗ω and R(W)=|ω|²/3−ℒ^*W = −(∇²(−Δ)^−1)^* W. R is the same scalar longitudinal tensor contraction in Fourier, not an arbitrary new pressure. Then total Π=⟨q,R(W)⟩. Differentiate in Eulerian time:
**Π′=⟨q_t,R(W)⟩+⟨q,R(W_t)⟩** (R linear acting on tensor W). 
q_t splits exactly into q_S=−2trS³, q_ω=−(3/2)ω·Sω, q_K=−2S:K⁰, q_ν=2νtr(GΔG), q_adv=−u·∇q. For each q source compute combined contribution ⟨q_j, |ω|²/3−ℒ^*W⟩, not two unrelated bounds. W_t from actual ω_t=−u·∇ω+Sω+νΔω. 
Equivalently in material form,
Π′=∫ (D_tq) R(W)+q R(D_t W)+q[u·∇,R]W.
The scalar part of R acts on tensor trace and commutes with transport, so its q/W transport contributions cancel exactly globally; the anisotropic nonlocal commutator remains. This identity locates the actual physical redistribution, not additional dissipation. Direct q_ω contribution into iso derivative is −(1/2)∫|ω|²ω·Sω; even if global P>0 this quartic weighted stretch has no universal sign. Its aniso counterpart +(3/2)⟨ω·Sω,ℒ^*W⟩ is determined by same source and nonlocal projection. Preserve both before any estimate. 

Combine with known P′=∫|Sω|²+Π+2ν∫Δω·Sω (full-domain mixed strain diffusion zero, derivative exactly zero). P″=derivative of actual deformation +Π′+derivative of true νω source. D″ same full original enstrophy dissipation derivative and all nonlinear/ν terms. For reference exact source H″ (previous note):
P″=2⟨Sω,B⟩−2⟨Sω+νΔω,Kω⟩−⟨ω,(D_tK)ω⟩+2ν[⟨D_tΔω,Sω⟩+⟨Δω,B⟩], B=−Kω+ν(ΔS)ω+νSΔω, material Laplacian commutator retained. D″=2ν[⟨Au_t,AN⟩+⟨Au,AN_t⟩]−4ν²⟨Au_t,A²u⟩. Eulerian split by source and material split have same total, transport moved explicitly; no double counting cross contractions.

## 3. Actual exact strongest 3D seed: causal q-source and omega-source split

abc=(0,−1,1,−1),h=1,ν=1/46750, actual periodic CORE Fourier coefficients, full pressure tangent. H>0,H′≈4.83109,H″≈−2.666522466. Derivative deformation +85162223/35904000≈+2.3719424855. Derivative pressure iso +640641461/107712000≈+5.94773, aniso −1183089601/107712000≈−10.98382; net −27122407/5385600≈−5.0360975564. True νω source derivative −1391389963/1678512000000≈−.00082894. Mixed ∫ω·ΔSω derivative contributions exactly opposite, sum0. D″ nonlinear +2582329951/1678512000000≈+.0015384638, D″ visc −4674309/408700187500000≈−1.14e−8 (subtract their actual signed sum). Thus the initial positive acceleration H′ starts curving downward primarily through actual pressure, while scalar pressure and deformation reinforce growth.

CORE exact q_t split contributions (isotropic / anisotropic to Π′):
- deformation −2trS³: +1015/2048 / +26677/20480
- vortex stretching −(3/2)ω·Sω: +1161/2048 / −17069/20480
- S:K⁰ feedback −2 S:K⁰: +17759/5760 / −302953/57600 (≈+3.08316 / −5.25960)
- true ν trace: +811/816000 / −25897/23936000
- transport: −325/256 / −1837/1536
Actual ω_t contributions:
- stretch +2765/1536 / +1099/1920
- transport +325/256 / −1069/192
- viscosity +2819/2992000 / −72203/71808000.
Exact q and ω_t sums give the above pressure iso/aniso totals. **Isotropic transport −325/256+325/256=0; anisotropic transport −1837/1536−1069/192=−(6.76367...).** This is the global nonlocal pressure-work redistribution, not another kinetic sink. S:K⁰ feedback also drives strong aniso negative curvature. Positive local stretch within q source alone need not yield globally negative scalar contribution; in this seed its weighted iso contribution is positive, as explicitly shown. Negative curvature is not a universal sign theorem about these interactions. Exact derivation and data from actual full CORE coefficients; prior archive 1d166d16fa05bc3e23d149a35a898e187595b547, detailed q-source native audit to append.

## 4. Exact signed history trigger and record action connection

On a smooth interval starting a, define the actual complete curvature terms C_def=derivative deformation, C_iso=Π_iso′, C_an=Π_an′, C_visc=derivative ν term, C_D=−D″. Then 
**H(t)=H(a)+(t−a) H′(a)+∫_a^t(t−s)[C_def+C_iso+C_an+C_visc+C_D](s)ds.**
Full H′ history also H′(t)=H′(a)+∫curvature ds; these are exact signed feedback functionals starting from actual initial configuration and ν via the full pressure dynamics above. The kernel is physical elapsed time in Taylor-integral identity, not new dissipation. An actual H zero is when this net budget crosses zero, H′ turn when integrated curvature crosses −H′(a). Negative curvature on an isolated sample need NOT imply either event. The existing distinct Γ′ and S′ event functions and tangent sensitivity remain frozen for prediction; do not tune from this new decomposition. 

On each interval I=[a,b] of actual positive H (and when J_r target, additionally record-active), F=H/(2Z²) satisfies F′+2J′=H′/(2Z²), J′=H²/Z³. Inserting exact H′ history before any absolute estimate gives
**2ΔJ = F(a)−F(b)+(H′(a)/2)∫_a^b Z(t)^−2 dt + (1/2)∫_a^b H″(s)[∫_s^b Z(t)^−2 dt] ds.**
This is the actual signed two-stage history kernel connecting curvature sources (including both pressure parts) to critical RECORD action; keep all endpoint terms on disjoint or incomplete episodes, not an automatic telescope across gaps. Any claimed uniform upper of signed RHS must be proved under full same-solution dynamics. It is not a uniform bound of H″ or of unweighted R_rem. For original master using critical Y, pressure source P_Y=−∫h(u)·∇p has exact D_t derivative −∫Dh(u)a·∇p−∫h(u)·(∇D_t p−Gᵀ∇p), from same q and pressure law. This makes the common physical origin explicit, but weights differ; global curvature cannot simply substitute for the unweighted outer critical pressure/mixed/strong-compression remainder. Keep all earlier exact angular/clip geometry sectors, no reuse of 3/4 D3; the missing bound of actual R_rem remains open.

Frozen predictive law: previous commit e9f8a1db4132943c3740737fce949be1b201bd26 and tangent audit a12923339db1a4f9def25438b01e01959900b36b. Tangent numerical verification 5/5 initial seed actual: N64 full S′ root .35772102809, N80 .35772097135; N64 full Γ′ .38118619370,N80 .38118983245, native Γ′ distinct .38100781131 vs .38118685603. Numeric sensitivity dT/dlogν S'+3.68398018e-6 vs independent +/- .02 trajectory difference +3.68356705e-6; Γ′−1.06686774e-5 vs independent−1.06692314e-5. This predicts small parameter shifts of a known root in a resolved family, not event existence on arbitrary data or continuum root error. Blind unseen run 51816620362 and broader preregistered validation requested without tuning, no new predicted turn from the above curvature fit imposed. No global proof.
