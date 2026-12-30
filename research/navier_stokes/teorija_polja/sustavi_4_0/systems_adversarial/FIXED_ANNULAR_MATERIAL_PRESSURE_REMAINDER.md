# DRNAS — fixed annular material-pressure remainder
30 December 2026. **Conditional necessary condition in bounded J; GLOBAL REGULARITY OPEN.** Follow-up to public main 1aee6033 and 49c506dc. No new energy reserve, no use of protected 3/4 D3, no double accounting of the Γ, fixed-heat and material ledgers.

## 1. Fixed similarity radius and removal of the core's bulk motion
Use ν=1, smooth finite-energy R³ history up to a hypothetical first singular T, fixed actual singular point x_*, τ=T−t, H=log((T−a)/τ), J=sup √τ Z<∞. From 49c506dc the same history satisfies ||u||∞≤C_J τ^(-1/2), ||∇u||∞≤C_J τ^(-1) (the same rescaled homogeneous Sobolev bootstrap), and true material pressure Q_b≥cH(b)−C, c>0. Keep terminal detector cutoff L fixed, with actual adjoint w=w_b, constant global mass m_b≈L², and mean c_b. For late t≤b we have w≤C_J/(r+√τ), w≥c_J/(r+√τ)−1/L, r=|x−x_*|. Constants are uniform in b.

Set R=K√τ, K≥1 FIXED before b→T, and B=B_R(x_*). Write m_R=∫_B w and c_R=m_R^(-1)∫_B wu. For sufficiently late t (depending on K), m_R≈_J R², ||w||_(6/5,B)≤C_J R^(3/2), ||w||_(3,B)≤C_J(1+log K)^(1/3). Thus
|c_R|≤C_J √(Z/R),
∫_B w|u−c_R|≤2∫_B w|u|≤C_J √Z R^(3/2).

The exterior receiver bound from 1aee6033 is now C_J Z^(3/2)/√R+C_L Z(1+H)^(1/3); the second term is integrable, the first integrates to at most C_J H/√K. This is a relative log-slope bound, NOT finite absolute error. The same bound holds for the separated remote pressure donors outside B_(2R). For the exact near pressure gradient G_R=∇R_iR_j(1_(B_2R) u_i u_j) use full ||∇p||_(3/2)≤CZ and the separated remote estimate ||∇p_far||_(∞,B)≤CZ/R²:
|∫_B w G_R|≤C_J Z(1+log K)^(1/3).
Consequently the exact bulk exchange
−(c_R−c_b)·∫_B wG_R
has integral at most C_J H(1+log K)^(1/3)/√K+O_(J,L,K,data)(1) in absolute value. The term containing c_b is integrable (|c_b|≤C_L √U(a)). It is not dropped or identified with the global Γ translation. Moving storage is never differentiated in this proof.

Define C_K(b)=−∫_a^b∫_B w(u−c_R)·G_R. Then
limsup_(b↑T) |Q_b−C_K(b)|/H(b) ≤ C_J (1+log K)^(1/3)/√K.
At each t C_K's rate equals −m_R/2 times the expectation of the inner product of velocity and pressure-gradient increments between two independent receivers drawn from w 1_B/m_R. This verifies fixed-radius centered covariance in its own exact ledger. Choose K finite and sufficiently large to retain positive logarithmic slope. The early smooth prefix contributes only O_K(1); no uniform-in-K early bound is required.

## 2. NEW: remove both very small and very large donor separations
There is a second, increment-based exact split which removes the kernel singularity itself. Use the same w,c_R,B. For z≠0 write
K_ij(z)=∂_i∂_j(1/(4π|z|)), L_lij(z)=∂_l K_ij(z).
Explicitly L_lij=(3/(4π))[(δ_li z_j+δ_lj z_i+δ_ij z_l)/|z|^5−5 z_l z_i z_j/|z|^7].
For any smooth solenoidal finite-energy velocity on this prefix, canonical pressure gives the absolutely convergent identity
∂_l p(x)=∫_(R³) L_lij(z) [u_i(x−z)−u_i(x)] [u_j(x−z)−u_j(x)] dz.   (A)
Proof: distributionally ∂_l p=∂_l R_iR_j(u_i u_j). Subtract both linear cross terms with u(x) held FIXED during convolution: the sums vanish by ∂_j u_j=∂_i u_i=0. The constant term vanishes. At z=0 the increment product and its first z-derivatives vanish; therefore neither the delta derivative in the distributional pressure kernel nor the small-ball Taylor boundary terms survive. Equivalently evaluate the distributional kernel on the increment product with a smooth cutoff, integrate outside a ball of radius η, and let η→0. The remaining singular integral is absolutely convergent since product O(|z|²) and L=O(|z|^(-4)); the error is O(η). At infinity boundedness of u and |L|=O(|z|^(-4)) ensure absolute convergence, and cutoff boundary terms vanish. This proof uses full solenoidality, not a separately divergence-free truncated stress.

Use pressure from (A) with donor separation band ε√τ≤|z|≤R for fixed ε>0. Denote the vector integral G_ann, with G_short and G_long the complementary sectors. These sum to the exact full gradient. This is an alternative pressure partition to §1's spatial source split, not extra pressure. In particular do NOT replace the near source stress by increments without the cross-term correction.

Short separation:
|G_short(x)|≤C ||∇u||∞² ε√τ≤C_J ε τ^(-3/2).
Thus |∫_B w(u−c_R)·G_short|≤C_J ε K^(3/2)/τ.

Long separation: the kernel L is odd, so the constant u(x)⊗u(x) contribution integrates to zero on the exterior |z|>R. The quadratic source term is bounded by C Z/R², using ||u⊗u||_3≤CZ and ||L||_(3/2,|z|>R)≤CR^(-2). Each cross term is bounded by C|u(x)|√Z R^(-3/2), using ||u||_6≤C√Z and ||L||_(6/5,|z|>R)≤CR^(-3/2). Also
∫_B w|u−c_R||u|≤∫_B w|u|² + |c_R|∫_B w|u|≤C_J Z R
by ||w||_(3/2,B)≤C_J R and the mean estimate. Consequently
|∫_B w(u−c_R)·G_long|≤C_J Z^(3/2)/√R≤C_J/(√K τ).
All retained donor points x−z now lie in B_(2R). Short separations are paid at arbitrarily small log slope by reducing ε after K is fixed. This is stronger than merely specifying the radius of a pressure source.

For the full gradient on B the exact exchange between c_R and c_b is controlled directly by ||w||_(3,B)||∇p||_(3/2)≤C_J Z(1+log K)^(1/3), as in §1. Define the signed remainder
A_(K,ε)(b)=−∫_a^b∫_B w(u−c_R)·G_ann.
Exterior receivers, this full-gradient exchange, and the short and long separation terms yield the exact integral partition and bound
**limsup_(b↑T) |Q_b−A_(K,ε)(b)|/H(b) ≤ C_J[(1+log K)^(1/3)/√K + ε K^(3/2)].**  (B)
Choose one fixed finite K sufficiently large, then one fixed ε sufficiently small. On the hypothetical singular history, **liminf A_(K,ε)(b)/H(b)≥c/2>0**. No assertion that this band is positive instantaneously or that the lower coefficient is universal. All estimates use only the bounded-J branch. No such removal of short separation follows from ordinary energy alone in unbounded J.

## 3. A finite-scale observable in rescaled coordinates
For s=H(t), y=(x−x_*)/√τ define V=√τ u(t,x), W_b=√τ w_b(t,x), C_R=√τ c_R, and
g_(ε,K)(s,y)=∫_(ε≤|ζ|≤K) L(ζ):[V(y−ζ)−V(y)]^⊗2 dζ,
f_(b,K,ε)(s)=−∫_(|y|<K) W_b(V−C_R)·g_(ε,K) dy.
Then A_(K,ε)(b)=∫_0^(H(b)) f_(b,K,ε)(s) ds exactly. The measure factor is dt=τ ds; the original rate scales as τ^(-1). For fixed K, the late-time |f| bound is finite uniformly in b and ε since V and ∇V are bounded, the kernel times the increments is integrable at zero, and W_b≤C_J/(1+|y|). The smooth early interval is harmless. Hence the positive limiting log average forces a positive fraction of log-time measure with genuinely positive signed f (e.g. f≥c/4, using the bound and average ≥c/2 up to arbitrarily small error). This is only an average occupation requirement for each late terminal b. It is not a statement of positivity on every log window or of simultaneous Γ sign. The adjoints depend on b; do not identify their weights across terminal times.

**Remaining target:** prove a nonpositive subsequential log average for this actual centered, finite-separation observable at every possible singular center and every fixed K,ε; by (B) this suffices to exclude bounded J. Alternatively bound the original Q_b directly. The unbounded-J signed R_Γ excess remains open, as does the universal fixed-heat route. The above removes transport of bulk velocity and arbitrarily remote/short separations at the relevant relative log slope. It does NOT show the remaining true finite-scale deformation/pressure interaction is small. 

## 4. CORE/NEMESIS audit prescription
- CORE: verify distributional cancellation in (A) on the full R³ operator, with explicit kernel and exact constants/contact terms. Verify exponent −3/2 for exterior L^(6/5), R for weighted ∫|u|², and the order of quantifiers K then ε then b→T.
- NEMESIS: for each genuine single history and fixed terminal point/time, solve the actual adjoint. Measure centered full pressure, exterior receiver, full-gradient core-mean exchange, short/annular/long pressure terms, and actual log-time f. Reconstruct the unprojected pressure gradient as a baseline; retain all signs and the pressure kernel correction. Finite periodic geometry requires its own periodic kernel correction; do not use (A) as an exact torus kernel. Use fixed radii in rescaled coordinates, not radius chosen after inspecting the future signal. Verify time, space and adjoint errors separately. A finite run cannot certify limiting averages.
- This is an analytical follow-up audit only; no new numerical run or continuum PASS is claimed.
