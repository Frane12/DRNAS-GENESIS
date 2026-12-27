# CORE — low H⁻¹ storage and high receiving band coexist at fixed energy, bounded K

27 Dec 2026. **DOKAZANO**: a family of actual real compact C∞ solenoidal R³ initial fields at fixed viscosity ν>0 and fixed energy U_*>0, with actual positive product/enstrophy growth and uniformly bounded instantaneous K=UA/Z², possesses simultaneously: almost all H⁻¹ centered stretching storage at squared frequencies o(c), and almost all centered stretching w and vorticity L² mass in the genuine high band [c/2,4K_*c]; their dimensionless quotient μ_H/c tends to zero. The actual stretching production in that high band outweighs viscosity. This disproves a naive instantaneous spectral incompatibility, even without requiring K unbounded. It does NOT realize the historical HHHH renewal condition on disjoint late records, or one fixed fluid with infinite regeneration. No extra J_E/A or ¾D₃.

## 1. Definitions and desired simultaneous properties

Raw U=||u||²,Z=||ω||²,A=||Lu||², P=⟨ω,q⟩, q=Sω=(ω·∇)u, Y=P−νA=Z'/2. Let c=Z/U, K=UA/Z², χ=UY/(νZ²). Set L_op=−Δ (below L is a large positive scale, not the operator), G=∇L_op⁻¹ω, W_q=∇L_op⁻¹q=−Q_grad(u⊗ω). Define C=⟨G,W_q⟩, w=q−(C/U)ω and H=∇L_op⁻¹w=W_q−(C/U)G. Then H⊥G exactly, ||G||²=U. When H≠0 the actual quotient is μ_H=||w||²/||H||².

We construct L→∞ with fixed U_*,ν, K≤K_* for a fixed finite K_*, Y>0 and χ>1, and characteristic high wave number k=L^r for any fixed

    7/6 < r < 5/4.

The two-scale geometry will give

    c∼const k², ||w||²∼_cmp k⁶, ||H||²∼_cmp L⁵,
    μ_H/c∼_cmp L^(4r−5) →0.

Here ∼ denotes asymptotic ratio where a constant is specified; ∼_cmp means two-sided positive comparability with constants independent L. All comparisons are across different actual data, not times of one fluid.

## 2. A high nearly plane-shear wave with exact self-stretch cancellation

Choose real nonzero smooth compact f∈C_c∞(R²), h∈C_c∞(R), and form their support inside a fixed ball in dimensionless y coordinates. Define the actual streamfunction

    ψ(x)=(a_L/k) h(L x₃) f(Lx₁,Lx₂) sin(k x₁),
    u_h=(∂₂ψ,−∂₁ψ,0),
    a_L=A_h L^(3/2).

A_h>0 is a fixed constant chosen so U_h^0=(A_h²/2)∫ h²f² is a small positive fraction of U_* (choice below). u_h is exactly smooth compact and divergence-free, not an arbitrary Fourier stress. Oscillatory averaging (or Fourier packet rescaling) gives as k/L→∞

    U_h→U_h^0,
    Z_h/k²→U_h^0,   A_hh/k⁴→U_h^0.

Here A_hh=||L_op u_h||² is distinguished from the amplitude A_h. Indeed high vorticity is along e₃ to leading order, with dominant term a_L k hf sin(kx₁) and lower errors O(a_L L) in amplitude. Its Fourier packets are near ±k e₁ with widths O(L); normalized L² mass outside fixed neighborhoods (radius k/4) tends to zero at arbitrary algebraic rate from the rapid decay of the smooth envelope transform. The same holds for derivatives and the order-zero tensor G_h. 

The self-stretching q_hh=(ω_h·∇)u_h is **not** of naive high-frequency size a_L² k² or even a_L² k L. Separate ψ=h_L(x₃) φ(x₁,x₂), with φ=(a_L/k) f(Lx₁,Lx₂) sin kx₁. Direct differentiation gives ω_h=(h_L'φ₁,h_L'φ₂,−h_L(φ₁₁+φ₂₂)), and the two exact nonzero components

    q_hh,1=h_L h_L' (φ₁ φ₁₂−φ₂ φ₁₁),
    q_hh,2=h_L h_L' (φ₁ φ₂₂−φ₂ φ₁₂),
    q_hh,3=0.

The leading k contributions cancel. Bounds |φ₁|=O(a_L), |φ₂|=O(a_L L/k), |φ₁₂|=O(a_L L), |φ₁₁|=O(a_L k), |φ₂₂|=O(a_L L²/k), |h_L'|=O(L) yield

    |q_hh|=O(a_L² L²),   ||q_hh||₂=O(U_h^0 L^(7/2)),
    ||W_hh||₂=||q_hh||_{Ḣ^-1} ≤ C||q_hh||_{6/5}
             ≤ C L^-1 ||q_hh||₂=O(U_h^0 L^(5/2)).

The homogeneous negative norm estimate is Sobolev duality; the support has volume O(L^-3). No low-frequency gap. Constants may depend on fixed cutoffs, not L, k.

The q_hh Fourier packets have centers 0, ±2k e₁ exactly, since products of the sin/cos terms have only those harmonics, with fixed smooth rescaled envelopes and coefficients bounded by the above estimates. Hence the pairing ⟨G_h,W_hh⟩ is o(s_str), where s_str=O(k²) below. To justify this quantitatively, split into the union of balls of radius k/4 about ±k e₁ and its complement. In those balls ||P W_hh||₂≤(4/(3k))||P q_hh||₂, and the latter is O_N(U_h^0 L^(7/2)(L/k)^N) for all N by packet separation. Outside them G_h has norm O_N(√U_h^0 (L/k)^N), since curl/inverse-gradient multiplier is bounded order zero. Use the already bounded whole ||W_hh||₂ for that second pairing. Choose fixed N sufficiently large since r>1. This explicitly handles the zero-centered q_hh contribution without any R³ inverse bound at zero.

## 3. Compact strain supporter creates genuine high-band positive growth

Let D=diag(−1/2,−1/2,1), trace zero. Construct an exact compact smooth solenoidal B(y) equal to Dy on a ball containing the high envelope support. An explicit vector-potential construction is

    A_p(y)=−(1/3) y×Dy,   curl A_p=Dy,
    B=curl(κ A_p),

where κ is a smooth compact cutoff identically 1 on that ball. The curl identity follows from div(Dy)=0 and homogeneity degree 1. Let

    s_str=C_ν ν k², with fixed C_ν>1 (e.g. 2),
    u_s(x)=(s_str/L) B(Lx).

This physical supporter has S_s=s_str D and ω_s=0 everywhere on the high packet support. At every x the exact combined stretching of u_h+u_s is therefore

    q_hs=q_hh+s_str D ω_h+q_ss,

with q_ss=(ω_s·∇)u_s. The missing S_hω_s term is genuinely zero by the support arrangement. The mixed s_str Dω_h is nearly s_str ω_h in L², with error O(s_str L√U_h^0), because ω_h mainly e₃ and D e₃=e₃. All high-source tensors are from this same velocity, not separately assigned.

The supporter satisfies by elementary scaling

    ||u_s||₂≈const s_str L^(-5/2)=o(1),
    ||ω_s||₂=O(s_str L^(-3/2))=o(k),
    ||L_op u_s||₂=O(s_str L^(-1/2))=o(k²),
    ||q_ss||₂=O(s_str² L^(-3/2))=o(s_str k),
    ||W_ss||₂=O(s_str² L^(-5/2))=o(s_str)=o(L^(5/2)).

The inequalities follow from r<5/4 for energy and inverse q, and r<3/2 for other terms. The supporter pressure is not approximated by a linear pressure ansatz: only its exact initial strain and vorticity are used here; the true pressure later is determined by the full initial field. Both q_hh and q_ss are o(s_str k) because 7/2<3r and r<3/2, respectively. Their H⁻¹ contributions need not individually be dissipative or vanish.

## 4. Low H⁻¹ reservoir with no mean projection C

Choose a fixed real compact smooth even solenoidal v_l≠0 with q_l^base=(curl v_l·∇)v_l not identically zero. This can be made from any earlier real compact solenoidal seed with nonzero q (e.g. the CORE P4 localized seed), translated so its support and its reflection are disjoint, then summed with its reflection v(x)+v(−x). Divergence-free and compact support remain exact; on original support its q is unchanged. For even velocity, ω and S are odd, q even. Then P=⟨ω,q⟩=0 and C=⟨∇L_op⁻¹ω,∇L_op⁻¹q⟩=0 by parity (G even, W_q odd). H⁻¹ q norm is strictly positive by q≠0, with no arbitrary mean-force assignment.

Scale this profile mass-preservingly at L, and translate far from high+supporter:

    u_l(x)=a_{l,L} L^(3/2) v_l(L(x-d_L)).

Choose a_{l,L}>0 so that U_l=U_*−||u_h+u_s||², hence U_total=U_* EXACTLY by disjoint supports. Since ||u_h+u_s||²→U_h^0<U_*, the amplitude tends a positive finite constant. Thus

    U_l→U_*−U_h^0, Z_l=O(L²), A_l=O(L⁴),
    ||q_l||₂=O(L^(7/2)), ||W_l||₂²∼const·L⁵>0,
    P_l=C_l=0 EXACTLY.

The latter C is invariant under translation, even though parity is then centered at d_L rather than zero. All inverse-gradient tensors are in L². For each fixed finite L choose d_L large enough, after constructing the two profiles, that their supports are disjoint and every needed finite cross L² pairing of translated G/W tensors has magnitude at most 1 (or any smaller requested tolerance). Such translation pairings tend to zero by compact approximation/density in L², even if the tensor itself has noncompact tails. In particular choose ⟨G_h+G_s,W_l⟩, ⟨G_l,W_hs⟩ and ⟨W_hs,W_l⟩ this way. Local U,Z,A,P,q are exact sums where supports are disjoint; no false locality for the inverse operator. Nothing in this choice alters any initial local moment or energy.

## 5. Exact control of C and noncancellation of the high centered stretching

Write the actual W_hs=W_hh+s_str D G_h+W_ss, because constant matrix D on the vorticity component commutes with the inverse-gradient multiplier and ω_h supported where exact strain holds. The only potentially leading C cross terms are

    |⟨G_h,s_str D G_h⟩| ≤ s_str U_h,
    |⟨G_s,W_hh⟩| ≤ ||G_s||₂ ||W_hh||₂ ≤ C_* s_str U_h^0.

Here ||G_s||₂=||u_s||₂ by solenoidality, and C_* depends only on fixed supporter and high cutoffs, not U_h^0 or L. All other terms are o(s_str):

- ⟨G_h,W_hh⟩ by the explicit harmonic separation in section 2;
- ⟨G_s,s_str D G_h⟩ by ||G_s||₂=o(1);
- pairings with W_ss by ||W_ss||₂=o(s_str) and bounded ||G_h||₂,||G_s||₂;
- low reservoir self C_l=0 and cross pairings controlled by chosen d_L.

Thus |C_total|≤(1+C_*+o(1))s_str U_h^0+o(s_str). Choose U_h^0>0 sufficiently small fixed relative to U_* (after fixing cutoffs), so |C/U_*|≤s_str/2 for all sufficiently large L. This allows K_* large but finite and independent of L. The estimate does not require C positive nor a sign of its time derivative.

Since actual q_total=s_str ω_h+o(s_str k) in L² by earlier bounds, and ω_total=ω_h+o(k), we obtain

    w=q_total−(C/U_*)ω_total
      =(s_str−C/U_*) ω_h+o(s_str k),
    s_str/2 ≤ s_str−C/U_* ≤ 3s_str/2.

Hence ||w||² is two-sided comparable to s_str² k², equivalently k⁶. All but a vanishing relative fraction of this L² mass is in the high ±k e₁ packets. Actual q_total has the same high mass property.

## 6. Bounded actual K, active record growth, and true high band

High contributions dominate the enstrophy and palinstrophy:

    Z/k²→U_h^0,  A/k⁴→U_h^0,
    P/(s_str k²)→U_h^0,

by the support/bounds above and P=⟨ω,q⟩. Therefore

    c/k²→θ=U_h^0/U_*∈(0,1),
    K→1/θ (finite),
    Y/(ν k⁴)→(C_ν−1) U_h^0>0,
    χ→(C_ν−1)/θ>1

for C_ν=2 and θ<1. Set K_*=2/θ, a fixed finite bound (for all sufficiently large L). Each actual field is a nontrivial smooth compact solenoidal NS datum and its full pressure/viscosity dynamics has a genuine local solution. At initial t=0, M=Z (running record); positive Y and χ>1 give genuine increasing Z and UZ on a nonempty local interval by continuity, and K remains ≤K_* there, for each fixed L. No assumed global K bound or repeated record behavior.

The actual band of squared frequencies [c/2,4K_* c] contains the ±k e₁ packets of radius k/4 for all large L: their squared frequencies range [(3/4)²k²,(5/4)²k²], whereas c/(2k²)→θ/2<1/2 and 4K_*c/k²→8. Consequently both w and ω have relative L² mass tending 1 in this genuine band. q likewise, and their actual signed stretching contraction in that band is P(1+o(1)), with P−νA>0. This is instantaneous actual high-band production, not a pure/renewed quartic temporal decomposition. The whole high wave is part of the one full initial field; there is no replacement or filtering of its subsequent NS trajectory.

## 7. Low H⁻¹ storage and small μ_H/c

The total homogeneous H⁻¹ tensor before projection obeys

    ||W_q||² = ||W_hs||² + ||W_l||² + 2⟨W_hs,W_l⟩
              ≥ c_* L⁵−2,

with c_*>0 from the low reservoir and chosen separation. Its upper bound is O(L⁵), since W_hh=O(L^(5/2)), W_cross=s_str D G_h=O(s_str)=o(L^(5/2)), W_ss=o(s_str), W_l=O(L^(5/2)). Also C²/U_*=O(s_str²)=O(L^(4r))=o(L⁵). Hence H=W_q−(C/U_*)G has norm squared two-sided comparable to L⁵, by the exact Gram subtraction.

Let ρ_L=L^((1+r)/2), so L≪ρ_L≪k. The high-frequency part of H (|frequency|≥ρ_L) is small relative to L^(5/2):

- W_l is a fixed rescaled-profile tensor on scale L, so its relative Fourier L² tail at ρ_L/L→∞ is o(1), unaffected by translation;
- ||P_{≥ρ_L} W_hh||₂≤ρ_L^-1||q_hh||₂=O(L^(7/2)/ρ_L)=o(L^(5/2));
- W_cross,W_ss and (C/U_*)G are all o(L^(5/2)) in whole L².

Thus ||P_{<ρ_L}H||²/||H||²→1, and ρ_L²/c→0. All the projected H⁻¹ storage is asymptotically at squared frequencies negligible relative to the actual c, while high w and omega L² production remains within the bounded-K band above. Finally

    μ_H/c = ||w||²/(c||H||²)
           ∼_cmp k⁶/(k² L⁵)=L^(4r−5) →0,

since r<5/4. The estimates use the actual centered projection C, not unprojected H^-1 variance alone.

## 8. Exact scope

This construction is a true counterexample to any proposed **instantaneous** incompatibility asserting that bounded K, actual χ>1 and high receiving-band stretching force μ_H/c bounded below or force H storage in that same high band. All inequalities can be made strict enough to persist on a short true local NS interval by smooth Sobolev continuity, including the homogeneous inverse quantities which are order-zero tensor products. The interval length, initial profile and size of K_* are data dependent. The construction uses fixed U_*,ν and a finite K_* but no assertion of a uniform bound along arbitrary future histories.

It does not demonstrate old-field quartic renewal, ever-growing record layers of a single fluid, cumulative absorption failure, or singularity. A time-compatible HHHH renewal estimate may still exploit actual temporal evolution beyond these instantaneous tests. The missing argument cannot be supplied by a static spectral incompatibility alone. Full J_E/A and ¾D₃ unchanged. **GLOBAL REGULARITY — OPEN.**