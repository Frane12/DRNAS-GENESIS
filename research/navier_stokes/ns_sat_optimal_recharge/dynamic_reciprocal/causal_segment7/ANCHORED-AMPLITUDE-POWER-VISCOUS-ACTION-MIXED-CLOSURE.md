# Convex amplitude POWER viscosity action and improved critical mixed-gradient sector
A further true, uniformly finite physical amplitude viscous response on high actual power excess, and its use to bound a larger actual mixed-gradient subset of the auxiliary q² excess stock. This is not a D3 debit or full tensor critical source closure.

## 1. Fixed cap convex power and actual higher threshold
Use exact convex W_n=(κ+3)∫ f_n((1−θ)V+θU)dθ from ANCHORED-CAPPED-AMPLITUDE-CONVEX-VISCOUS-FEEDBACK.md, fixed soft CAP=1 (homogeneous also works), W≥0, ||endpoint D W||≤C, W≤Cw, orientation derivative ≤C W |Dn|. Fix 1<p<3/2, choose q_m with p<q_m≤5/3, and β=1/[2(2−p)]∈(1/2,1). Use actual threshold L_p,j=L_* s_j^-δ Q^β ≥ previous Q^1/2 threshold L_1,j (choose constants accordingly), δ>0. Define E_p=(W^p−L_p,j^p)_+. At fixed n, cap and threshold, W convex nonnegative, E_p convex in endpoints (nondecreasing convex composition). On high W>L_p,j its exact Hessian is
H_Ep=p W^(p−1) H_W + p(p−1) W^(p−2) ∇W⊗∇W,
plus PSD threshold measure. This gives a true amplitude-gradient weighted viscosity, not product q²E convexity.

## 2. Absolute pressure/orientation terms and signed material transport
Actual high pressure amplitude rate satisfies
∫_X 1_high p W^(p−1)|D_p W|≤C||W^(p−1)1_high||₂||g||₂
≤C L_p,j^(p−2)√E Z^(3/4) A2^(1/4),
because W^(p−1)≤L^(p−2) W on W≥L, and full true pressure Poisson L² estimate as previously. A2=M² a_clock, M=Z0Q. By choice β(2−p)=1/2 exactly, this is ≤C s_j^[δ(2−p)]√E Z^(3/4) a_clock^(1/4). Integrate shared clocks after shell sum. No pointwise bounded W, pressure sign or high maximum velocity assumption.

Orientation rate is bounded by C W^p |Dn|, radial flux by C W^p |b| on high. Same estimates as prior signed amplitude moment:
||W^p1_high||₂≤L_p,j^(p−q_m)||W||_(2q_m)^q_m ≤C L_p,j^(p−q_m) E^((3−q_m)/4) Z^((3q_m−3)/4).
Both |Dn| and |b| have chord L² bound ≤√Z at fixed y. Thus flux time factor Z^((3q_m−1)/4) integrable q_m≤5/3 and shell factor positive δ(q_m−p). Actual endpoint ∫ E_p≤C E L_p,j^(p−2), shell sum finite; original monotone exterior selector ζ_j derivative cost TV≤1. Threshold derivative in D E_p contributes p L_p,j^(p−1)L_p,j' 1_high; after active measure ≤CE/L², integral ≤CE L_p,j^(p−2)|L_p,j'/L_p,j|. Since L_p,j exponent β>0, record Stieltjes ∫Q^[β(p−2)] dlogQ finite. All actual material/cutoff derivatives retained as in preceding amplitude proof. No division by q, angle or σ.

## 3. Uniform full physical power amplitude viscous action
For fixed y and n, common X translation and actual viscosity at endpoints give exact convex chain D_ν E_p=ν Δ_X E_p−νΣ_i H_Ep[ξ_i,ξ_i], ξ_i=(∂_i U,∂_i V), including threshold Hessian measure. Integrate X with original radial shell-only kernel and ζ_j: Laplacian vanishes, viscous term nonpositive. Apply exact material transport identity of ∫ζK E_p with all terms in §2 and bounded endpoints. The only remaining viscous integral has uniformly bounded two-sided prefix; sign from convexity yields
∫₀ᵗ Σ_j ∫ ζ_j K_j ν 1_{W>L_p,j} W^(p−2) |∇_X W|² ≤ C_{p,T}.
In fact full convex Hessian dissipation is bounded, dividing by fixed p(p−1)>0 for displayed term. This is a genuine amplitude-gradient action using actual full cap and actual thresholds; no critical q² weighting, no D3 allocation or pressure sign assumption. It need not imply absolute D_t W.

## 4. Improved actual q²-excess mixed viscosity sector
Return to previous auxiliary longitudinal critical stock q² E_1 with high E_1=(W−L_1,j)_+, fixed cap, where L_1,j∼Q^1/2. On W>L_p,j≥L_1,j, ∇_X E_1=∇_X W. Its actual mixed product-Hessian viscosity is −4ν q ∇q·∇ W. Exactly factor
|q||∇q||∇W| = [W^((p−2)/2)|∇W|] [|q| W^((2−p)/2)|∇q|].
On the actual additional near-small-q sector
|q| W^((2−p)/2)≤K_* s_j^δ,
bound its absolute mixed integral by Cauchy with the newly finite power amplitude viscous action and
∫ν Σζ K_j s_j^(2δ)|∇_X q|²≤C ∫Z Σs_j^(2δ)≤C E0/ν up to constants.
This is valid on all receiving pair shells and independent of A≤CZ³ or adaptive pair radius. At p close to 3/2 the exponent (2−p)/2 approaches 1/4, substantially weaker high-amplitude small-q requirement than earlier cap Hessian inverse bound |q|(1+w)^2≤s^δ. If combining earlier mixed sectors, restrict this one to their exact complement (or use as alternative bound of overlap); all displayed absolute/positive estimates remain valid on further subsets, no X integration by parts of the new mixed selector. Term is actual mixed derivative of q²E_1, not a local model. Using a previously proved finite amplitude Hessian norm in Cauchy is not adding it again as dissipative debit; no part of ¾D3 is spent.

All other terms of q² product Hessian, threshold measure and actual pressure/gap/radial/orientation/stock endpoints retained as in ANCHORED-CRITICAL-LONGITUDINAL-AMPLITUDE-CONVEX-VISCOSITY.md. This does not prove product convexity or bound the complement with large q; does not establish a uniform full tensor R_rem bound without exact matching to original stock and common-square allocation. No global proof.