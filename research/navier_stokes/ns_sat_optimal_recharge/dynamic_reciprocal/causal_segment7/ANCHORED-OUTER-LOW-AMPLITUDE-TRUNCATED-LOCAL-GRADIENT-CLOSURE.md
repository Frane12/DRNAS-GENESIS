# Actual outer low-speed mixed viscosity: localized gradient action and net partner audit
25 Dec 2026. **New rigorous source subshares only; no global closure.** This note uses the same original full-h K0, Z=||∇u||₂², A=A₂=||Δu||₂², M running maximum of Z, a=A/M² and finite time integrals of Z and a as cef42ea9... and c82badcf.... No D₃ or previous square is consumed. Assume smooth finite energy H² on each prefix, not uniform H² up to a putative singularity. Zero datum trivial.

## 1. Sublevel truncation (independently checked)
For a scalar velocity component v and T_L(v)=max(−L,min(v,L)), integration by parts gives
∫_{|v|<L}|∇v|³ = −∫ T_L(v) div(|∇v|∇v).
The divergence is bounded by 2|∇v||D²v|. Smooth cutoff at spatial infinity has vanishing boundary error since T_L is bounded and |∇v|² is integrable. The gradient vanishes almost everywhere on level sets, and Lipschitz truncations are obtained by smooth approximation. Thus ∫_{|v|≤L}|∇v|³≤2L||∇v||₂||D²v||₂. Summing components using (sum x_i²)^(3/2)≤√3 sum |x_i|³ gives
∫_{|u|≤L}|∇u|³≤2√3 L √(ZA).
This is a spatial identity at each actual time, requiring neither a time derivative of the moving L nor pressure nor a new dissipation estimate.

## 2. Original residual with fully retained matching Q
From the existing original h(v)=|v|v expansion, |Γ−L_i|≤C |d| (|G_U|²+|G_V|²), including at w=0. Here d=U−V, w=(|U|+|V|)/2; L_i is the earlier square-completion contraction, distinct from the scalar cap L. Select only still-untouched full Γ−L_i and matching Q on dyadic shells r_j. Let mask w≤L. Both endpoints obey |U|,|V|≤2L. At fixed displacement ρ~r_j, by Hölder and the sublevel estimate,
∫mask |d||G_U|²≤ ||1_mask d||₃ (C L√(ZA))^(2/3).
A: translation estimate ||d||₃≤C r_j (ZA)^(1/4), yields C r_j (ZA)^(7/12) L^(2/3).
B: ||1_mask d||₃≤(2L)^(1/3)||d||₂^(2/3)≤C L^(1/3) r_j^(2/3) Z^(1/3), yields C L r_j^(2/3) Z^(2/3) A^(1/3).
Same for V. Annular kernel chi_j ρ^−3 has uniform mass. No change of Q, no |d|²/w division and no pointwise upper bound on the solution.

## 3. Geometric summability
Let Rν=(Z+a)/(ZA)^(3/4), x=r_j/Rν>1 and choose δ=1/3 (any strictly positive fixed δ works).
The respective bounds divided by Z+a are exactly, up to fixed constants,
x [L/(ZA)^(1/4)]^(2/3) and x^(2/3)L/[(Z+a)^(1/3)(A/Z)^(1/6)].
Set L1=(ZA)^(1/4)x^−2; L2=(Z+a)^(1/3)(A/Z)^(1/6)x^−1.
Apply only on the remaining original low-w mask w<Wcrit_j and w≤max(L1,L2). Choose the estimate belonging to the larger cap. Each shell contributes at most C x^−1/3(Z+a). The dyadic sum is ≤C/(1−2^−1/3)(Z+a), independent of the smallest radius, number of shells, moving caps or reactivation count. Integrate over every prefix using the existing finite clocks. Source selection is algebraic, not differentiation of a stock; no mask derivatives. All earlier paid sectors excluded by their original ownership coefficients. Matching Q stays wholly retained on this new share.

## 4. Explicit whole-shell implication
Denote K_geom=Z^(5/4) A^(1/4)/(Z+a); it is not the previous record Q nor the common viscous square. r_g=√(Z/A), r_g/Rν=K_geom. On outer x≤K_geom (small-r branch) the preceding Wcrit threshold equals (1+a/Z)x^(7/3). Hence Wcrit/L1=x^(13/3)/K_geom. When K_geom>1 and 1<x≤K_geom^(3/13), every remaining low-w pair on that shell is controlled by estimate A (only untouched ownership). Together with previously closed high-w sectors this gives an enlarged sufficient full mixed-radius criterion. The numerical size of the newly covered share must still be measured. No universal claim that K_geom is bounded, that it recovers, or that the surviving outer interval is empty.

## 5. True net partner excess, not separately spending O and P
The fresh half-matching-Q decomposition from c82badcf... gives G−Q/2≥cO−CP, O=|U||G_U|²+|V||G_V|², P=|V||G_U|²+|U||G_V|². Consequently the required debit for this representation is (CP−cO)_+, not CP on every pair. On its positive set a sufficient local bound is the partner convolution. For w≤L, both speeds≤2L. With K_j(y)=chi_j(y)|y|^−3,
∫mask K_j |V||G_U|² dxdy≤||K_j*(|u|1_{|u|≤2L})||₃ ||∇u 1_{|u|≤2L}||₃²
≤ C min(r_j^−1/2 √E, E^(1/4)Z^(1/4)) L^(2/3)(ZA)^(1/3).
Young uses K_j in L^(6/5) and u in L², or K_j in L¹ and u in L³. E=||u||₂²/2. For the sole remaining shells r_j<R_far, choose C_j=min(r_j^−1/2√E,E^(1/4)Z^(1/4)), Lp=[(Z+a)(r_j/R_far)^(1/3)/(C_j(ZA)^(1/3))]^(3/2). On w≤Lp after excluding §3 and all earlier allocations, the net positive excess is bounded by C(r_j/R_far)^(1/3)(Z+a). Sum geometrically inward from R_far. This partner estimate is deliberately an upper bound on only the positive net set; it does not assert O or P are individually controlled on every shell. On this fresh exclusive share retain Q/2 and the signed remainder as permitted by the original lower bound; no new use of old replacement squares or 3/4 D₃.

The companion independently archived at c545fdda0f90914e14455ec80ec069acf0b610aa is the same partner-local allocation, not an additional debit or a second retained square.

## 6. Status
All additions are uniform finite source debits on explicitly specified subsets of the original remaining full-h sector, not on all its complement. No borrowing between pressure and viscosity. The exact signed partner evolution and weighted-log clipping can be audited separately. Remaining outside these caps, prior radius and cone sectors the positive net defect is not yet bounded. No singularity or regularity declaration.
