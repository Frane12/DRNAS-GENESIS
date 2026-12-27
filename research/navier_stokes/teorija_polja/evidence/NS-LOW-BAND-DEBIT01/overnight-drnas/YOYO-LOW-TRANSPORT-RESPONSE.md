# YOYO — low-transport linear response: remove low-input recent forcing

Exact full unforced R³ proof on arbitrary compact smooth intervals. Independently audited by NEMESIS. It strengthens the heat-reference delayed-history lemma and must REPLACE its corresponding debit, never be counted in addition. This is still a partial K-only proof; no global regularity claim. Overnight local evidence for one consolidated PR519 commit after user wakes.

## 1. Exact reference and recent HH forcing

Use notation and A,B clocks of YOYO-DELAYED-HISTORY.md. For each endpoint t independently, fix R=M(t)/Z0≥1, h=h0 R^(-4/7), Λ=Λ0 R^(8/35), L=(νh)^1/2, s=max(0,t−h). Freeze Λ and h during that entire interval (not the flow). For σ∈[s,t], let U(σ)=P_{≤Λ}u(σ), H(σ)=u(σ)−U(σ), both divergence free. Solve the affine linear parabolic problem
v_σ−νΔv=−P[U·∇v+v·∇U−U·∇U], v(s)=u(s), div v=0,
where P is the Leray projection. No approximation of true u: U is its exact low projection on the interval. Standard linear smooth existence on the compact interval follows by the energy estimates below (or Fourier approximation and limit). The L² difference w=u−v exactly satisfies
w_σ−νΔw=−P[U·∇w+w·∇U+H·∇H], w(s)=0.
This follows from the literal expansion of (U+H)·∇(U+H). Thus w is the recent nonlinear high×high forcing propagated by the exact linear low-transport/stretching response. This includes all repeated low interactions in the propagator; it does not approximate their physical sign. Define b=P_{≤Λ}u(t)+P_{>Λ}v(t), c=u(t)−b=P_{>Λ}w(t). This is an exact instantaneous split of the true field, with arbitrary low transport and pressure projection retained. The reference depends on endpoint t, but NO derivative in t of b, Λ or h is taken anywhere in the K source ledger.

## 2. Uniform all-mode smoothing, from low input and full energy

Set θ=(σ−s)/h∈[0,1], E_j=L^(2j)||∇^j v||₂². All constants below may depend on ν,E0,h0,Λ0,fixed integer j≤5 and (only early) u0∈H^5. Observe hΛ^(5/2)=h0Λ0^(5/2) exactly, LΛ=(νh0)^1/2 Λ0 R^(-2/35) uniformly bounded. Bernstein for low U gives, for k≥1,
h L^(k−1)||∇^k U||∞ ≤ C_k√E0 hΛ^(5/2)(LΛ)^(k−1),
a uniform bound. ||U||∞ itself is not required uniform in scaled variables: the principal advection cancels in each differentiated L² energy since U is divergence free and the Leray projection commutes with derivatives and is orthogonal on divergence-free test fields.
For F=P(U·∇U), low-product output support |k|≤2Λ, so h L^j||∇^jF||₂≤C_j h E0Λ^(5/2)(LΛ)^j is uniform. Leibniz and integration by parts now yield
dE_j/dθ+c E_{j+1} ≤ C_j(Σ_{i=0}^j E_i+1), j=0,…,5 (constants independent of endpoint, scales, resolution).
To justify smoothing explicitly start j=0, Grönwall and integrate E1. Multiply j-th inequality by θ^j: derivative term jθ^(j−1)E_j is integrable by previous estimate, and for i≤j use θ^j≤θ^i on [0,1]. Induction (or decreasing positive coefficients in Σa_jθ^jE_j) gives sup θ^j E_j + ∫θ^j E_{j+1}≤C_j. When t≥h the endpoint θ=1, so E_j(t)≤C_j, without any bound on high derivatives of u(s). When t<h, s=0 and θ=t/h<1; sum unweighted inequalities using fixed finite initial H^5 and L≤√(νh0), giving E_j≤C_j on that shorter interval. Uniform E0(v) bound holds, but do NOT assume it equals original E0.

Fourier Cauchy/split/interpolation: for m>j+3/2, Fourier L¹ derivative norm g_j(v)=(2π)^−3∫|k|^j|vhat|≤C||v||₂^(1−a)||∇^m v||₂^a, a=(j+3/2)/m. Proof split radial Fourier integral at radius R*, apply CS lower part with ||v||₂ and upper part with ||∇^m v||₂, optimize (or zero case). Take m=5, j=2,3 to derive g_j(v)²≤C L^−2(j+3/2). Combine with current low U Fourier bounds (LΛ bounded) to obtain g_b²≤C_b R², g2_b²≤C_2 R^(18/7) just as heat reference. The Fourier definition also gives ||∇S_b||∞≤g_b/√2, ||∇curl b||∞≤g_b and ||Δcurl b||∞≤g2_b. All coefficients are paid by initial-data constants, not current unknown high norms.

## 3. Homogeneous derivative smoothing and all-window clock

The decisive second estimate pays the reference palinstrophy D_v=||∇curl v||₂², which cannot merely be asserted bounded by heat. For j≥1 the term with NO v derivative in ∇^j(v·∇U) is controlled by ||v||_6≤C||∇v||₂, ||∇^{j+1}U||_3≤C√E0 Λ^(j+3/2) (Bernstein L²→L³). Its scaled coefficient hL^(j−1)||∇^{j+1}U||_3≤C. All other terms have at least one v derivative and the previous positive-order U commutator bounds. Also
||∇(U·∇U)||₂≤C√E0 Λ^(5/2)√Z(σ)
from ||∇U||∞||∇U||₂ and ||U||∞||∇²U||₂. Higher j gain (2Λ)^(j−1) by low support. Hence h²L^(2j)||∇^j F||₂²≤C_j L² Z(σ), j≥1. Orthogonality/Young gives the stronger homogeneous inequality
dE_j/dθ+c E_{j+1}≤C_j(Σ_{i=1}^j E_i+L² Z(s+hθ)), j≥1.
No zero-order E0 term on the right, crucial for cumulative cost. Use Grönwall j=1, then multiply j=2 by θ, to get E2 at θ=1 ≤C L²[Z(s)+h^−1∫_s^t Z]. Since E2=L⁴D_v (incompressibility/Plancherel),
D_v(t)≤C/(νh)[Z(s)+h^−1∫_s^t Z] for t≥h.
Similarly Z_v(t)=||curl v||₂²/2≤C[Z(s)+h^−1∫_s^t Z]. For t<h, unweighted E1+E2 energy from u0 gives D_v≤C[D0+(νh)^−1(Z0+h^−1∫_0^t Z)]. (Early duration ≤h0.) Both estimates are on exact linear reference from actual u(s), not restart of a numerical trajectory.
As g_b² M^-4≤CM^-2, h^-1 M^-2 and h^-2 M^-2 uniformly bounded (R exponents −10/7,−6/7). Since s=t−h(t) increases with derivative ≥1 on the late interval,
∫ Z(s(t))dt≤C_E.
And for all t,
∫∫_{max(0,t−h(t))}^t Z(σ)dσdt ≤h0 C_E
by nonnegative Fubini, **even when the windows overlap arbitrarily often**: any σ is counted for at most h0 physical time. Early constant pieces paid over length ≤h0. Therefore ∫ M^-4 g_b² D_v dt≤C(u0,ν,h0,Λ0) finite uniformly up to arbitrary time. This is not a claimed ∫D_v bound for adaptive h; it is the actual weighted clock needed for K.

## 4. Genuine removal from existing gradient K budget (same reserve, not another charge)

Exact K gradient decomposition T_b=T−T_c and Q_b=G_b∂S+G_c∂S_b still holds, with G_c=P_>(G−∇curl v), ||G_c||₂≤√D+√D_v. All IBP against FULL ω, positive-part chain and exact Young algebra of YOYO-DELAYED-HISTORY.md Lemma A apply unchanged with D_v replacing D_d. In particular
closed debit ≤δ^-2 ∫ M^-4[(101/3)νg_b²∫|S|³+96ν²g_b²D+32ν²g_b²D_v+(400/9)ν²g2_b² Z]dt.
First, second, fourth paid by prior B,AD,Z clocks; third paid by Section 3. Retain the same W4/24 stock loss and half actual angle-gradient dissipation, not double use. This removes every gradient pair with ≥one input from the low-or-linear-response reference b. Exact remaining gradients T_c,Q_c have TWO high components created by the recent **high×high** source through the low-linear propagator. This is stronger than the old heat reference, which left even recent low-containing direct forcings in c. No smallness or negative sign of the HH source has been proved.

## 5. Fixed-lag pressure/turn reference also strengthened

Independently fix h0,Λ0 for I, use same v construction (at t≥h0 interval length h0; early s=0). Then ∫Z_v dt and ∫D_v dt are separately finite using Z(s) shift and h0-window Fubini above, plus early finite bounds. B_b=||∇b||∞ bounded by fixed energy and smoothing, no unknown high derivative of u. ∥c∥₂²≤C_ref (constant, not assumed 8E0 because v includes affine forcing), ∥∇c∥₂²≤4(Z+Z_v). Exact q_bb+q_bc+q_cb Hessians and b-containing turning as previous Lemma C:
K physical debit ≤C B_b M^-4/3 D^(1/3)[Z^1/12D^5/12+Z_v^1/12D_v^5/12].
Current part paid by B. Second ≤C Z0^-5/6 (AD)^(1/3) Z^(1/6) Z_v^(1/12)D_v^(5/12), and time Hölder reciprocals 1/3+1/6+1/12+5/12=1. Hence finite separately. No W4/angle use. All prior low and enlarged output bounds plus exact remote-input pressure wedge in YOYO-HIGH-OUTPUT-WEDGE.md apply with C_ref instead of 8E0 and Z_v replacing Z_d, same proof/no overlapping split. Remaining signed I is from recent HH-driven c only (high-output pressure complementary wedge, upper/ mixed turning).

## Scope and next obligation
This gives an exact delayed-feedback source reduction: the old history AND all direct low-containing nonlinear forcing during the recent lag are absorbed into a bounded linear low-transport response, including incompressibility and low stretching. The irreducible remaining calculation is the nonlinear high×high forcing and its recent, mutually reinforcing or compensating interactions. Prove its signed cumulative contribution; do not infer such cancellation merely from the proven reference estimates. No per-record reset, all-window Fubini explicitly controls overlaps, no time derivative of the moving endpoint reference, no new assumed bound. Constants may depend on H^5 initial norm (standard smooth rapidly decaying class), ν,h0,Λ0,E0,Z0,δ; not on max Z, time horizon/resolution/number of records. Independent audit verified both gradient and fixed pressure/turn versions. No global proof.


### Preserve larger output band (independently checked refinement)
Distinguish Λ_in=Λ0 R^(8/35), used ONLY to fix U through the entire endpoint window, from Λ_grad=Λ0 R^(2/7)≥Λ_in, used ONLY for the last output split b=P_{≤Λ_grad}u(t)+P_{>Λ_grad}v(t), c=P_{>Λ_grad}w(t). This preserves the previously established larger gradient output band while all direct mixed INPUT recent forcing with one frequency ≤Λ_in is contained in the linear response. The Fourier low-output g²≤CΛ_grad⁷=C R² and g2²≤CΛ_grad⁹=C R^(18/7) still hold, and ∥G_c∥₂≤√D+√D_v. All proofs and reserves unchanged. No numerical resolution introduced. For fixed lag pressure-turn choose the fixed input and output split as in Section 5. On each compact smooth interval the endpoint parameters continuous (M continuous, Fourier projections continuous in cutoff in H^m by dominated convergence), and linear parabolic solution continuous in initial data/coefficient bounds locally, hence the endpoint maps measurable. No claim for merely smooth finite-energy initial fields lacking the stated Sobolev hypotheses.
