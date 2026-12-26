# YOYO B-stock: further exact high-frequency slice closures

a1a6a9c0904498c632ac816a17297c432a3bed7376f3468032ca2220fe0dd05c
# Endpoint B ledger: transfer of pressure-input wedge bounds

For actual solenoidal recent velocity c, pressure source is q_cc=tr((∇c)²). Write k=ξ+η≠0 and Q(ξ)=|ξ||ĉ(ξ)|. The vector pressure-gradient convolution amplitude, up to Fourier normalization, is bounded per input by
Q(ξ)Q(η) min{|k|/(|ξ||η|), sin²∠(ξ,η)/|k|}.
Indeed |η·ĉ(ξ)||ξ·ĉ(η)| is bounded by |k|²|ĉ(ξ)||ĉ(η)| using each solenoidal relation or by |η||ξ|sin²(angle)|ĉ(ξ)||ĉ(η)| by projecting into the respective tangent planes; ∇(−Δ)⁻¹ divides by |k|. At each k, Cauchy gives ∫Q(ξ)Q(k−ξ)dξ≤||Q||²₂≤C Y with Y=Z+Z_b≤C M.

First exclude the already-paid fixed low output |k|≤Λ, Λ>0. Within high output split disjointly: far wedge, angular wedge minus far, remaining complement (and, if needed, further masks minus all earlier ones). The masks preserve reality if invariant under sign reversal of both inputs. Apply the absolute Fourier integral to each weighted convolution before summing; no output mask is used as an Lp multiplier. More generally, if any independently proved wedge Fourier-L¹ bound for its Hessian is ≤C Y, its high-output pressure gradient Fourier-L¹ bound is ≤Λ⁻¹ C Y, since pointwise Fourier vector/Frobenius norm ratio is exactly 1/|k|. The Fourier proof above directly gives the same implication with integrated multipliers and remains valid when masks select a smaller measurable subset.

For explicit power examples, split on |k|>Λ with a fixed positive reference k0. If min(|ξ|,|η|)≥L0 (|k|/k0)^a on the far region, its radial multiplier is integrable when a>2. If sin(angle)≤L1 (|k|/k0)^(-b) on the angular region, its radial multiplier is integrable when b>1. Thus either region, or any of their disjoint subsets, contributes ∥∇p_wedge∥∞≤C Y. These power examples are sufficient conditions on a definition, not an assertion that all omitted interactions satisfy them. When using named existing wedges, use their actual bounded Fourier-L¹ Hessian multiplier or check their exponents.

Add the paid wedges linearly to historical pressure and low-output recent pressure BEFORE the existing single pressure Young step. Global spatial integration by parts of the source −∫|B|B_i ω_j ∂ij p_paid uses divω=0 and gives the same |B||∇B|r|∇p_paid| integrand, spending the same one-quarter vector heat. The squared sum of gradient sup norms is at most the number of paid components times the sum of their squares (only the numerical debit constant changes). For the wedges the post-Young rate is ≤Cδ^-1 M^-3 Z^(1/2)D^(1/2)Y²≤Cδ^-1 (AD)^(1/2) Z^(1/2), using Y≤CM and Z≤M. The previous all-phase A·D and energy clocks pay it uniformly. No additional reserve, no masking derivatives, and no payment claimed on complementary pure recent high-output pressure or high–high viscous terms.

---

1212b9a699c1141268eb418315ee56e881edd9bb02fd4721d0ed32e36a730725
# Endpoint B ledger: exact pure-recent high-high low-output viscous closure

This removes a disjoint additional part of the only remaining viscous input piece C(c_H,c_H), without spending any heat. Use the same fixed clip and q=1/2, K_B=c0 M^-3/2 W^(1/3), and recent field c=u−u_b from the established history clocks. Write Y=Z+Z_b≤C M, N=D+D_b, so ∫Y dt and ∫M^-2 N dt are finite.

For v,w divergence-free, C(v,w)_a=Σ_ij (∂j curl(v)_i)∂i∂j w_a = Σ_ij ∂i[(∂j curl(v)_i)(∂j w_a)] since div curl(v)=0. Thus with v=w=c_H, letting Q_{ia}=Σ_j(∂j curl c_H)_i(∂j c_H)_a, ||Q||_1≤C||∇curl c_H||₂ ||∇c_H||₂≤C√(NY), hence ||Q̂||∞≤C√(NY). Choose a smooth physical output cutoff P_≤L. Fourier Plancherel bounds ||P_≤L C(c_H,c_H)||₂≤C L^(5/2)√(NY), because the divergence multiplier |k| has L² norm O(L^(5/2)) on its bounded support. Bernstein gives ||P_≤L C(c_H,c_H)||₃≤C L³√(NY). This bound is valid for sharp output balls too by smooth larger support Bernstein; no spatial Lp bound for a moving input mask is needed other than their L² derivative bounds.

The normalized source is −2ν C_B∫|B|B·P_≤L C(c_H,c_H). Hölder removes W^(2/3) from C_B exactly, yielding an absolute debit ≤Cν M^-3/2 L³ √(NY) = Cν L³ M^-1/2 (M^-2N)^(1/2)Y^(1/2). Therefore this term has uniformly finite integral for fixed L (and even L=L0(M/Z0)^s, s≤1/6). No reserve from old K or vector heat consumed; normalization unchanged.

The actual disjoint high-output piece (I−P_≤L)C(c_H,c_H) remains, to be assessed jointly with the unpaid pressure high-output complement. This is separate from the previous low-INPUT closure, which has already paid C(c_L,c)+C(c_H,c_L). It does not claim that high-high output is predominantly low or that cumulative growth of the total residual is controlled.

---

e88c19740547024165895288727978fe697bcb5aa727f0d908cc7116a504611f
# Endpoint B ledger: exact angular slices of recent HH high-output viscosity

In the pure recent high–high viscous term, use actual solenoidal c_H. Its convolution symbol for ξ+η=k is, up to complex sign, (ξ·η)[(ξ×ĉ_H(ξ))·η]ĉ_H(η). In absolute value, with derivative amplitudes Qξ=|ξ||ĉ_H(ξ)|, the first bound is |ξ·η| |sinθ| Qξ Qη. If one derivative amplitude is √N-weighted, Aξ=|ξ|²|ĉ_H(ξ)|, the normalized symbol is bounded by |η||cosθ sinθ| Aξ Qη. Solenoidal curl is orthogonal to ξ; using η=k−ξ gives the alternative |k||cosθ| Aξ Qη. For a symmetric mask one may choose the domain |ξ|≥|η| and symmetrize the pair, applying the corresponding derivative weights to the reversed term. The L² convolution bound at fixed k is C√(NY).

Exclude all already-paid outputs |k|≤L with a fixed L>0, and restrict to a measurable symmetric high-output region on which |cosθ|min{|k|, |η|sinθ}≤m(k) for the symmetrized symbol, with m∈L^{3/2}(R³). Then |Ĉ_mask(k)|≤Cm(k)√(NY) and Hausdorff–Young yields ||C_mask||₃≤C||m||_{3/2}√(NY). The normalized B-stock source ≤CM^-3/2√(NY)=CM^-1/2(M^-2N)^1/2Y^1/2 is uniformly integrable. This uses no additional vector heat. Explicit examples: for comparable/noncancelling frequencies |ξ|,|η|≤C|k|, |sinθ|≤C(|k|/k0)^(-b) with b>3; or for any input ratios |cosθ|≤C(|k|/k0)^(-b), b>3, via the output |k| bound. Choose constants with fixed physical reference k0 and disjoint masks if multiple sectors are paid. Thin exact null slices are not the generic region; ordinary fixed-angle input pairing remains unbounded by this method.

Independent proof audit verified symbol, angular estimates, and low-output split. This is a genuine positive-measure frequency-slice estimate, not a bound for full HH. It adds no unrelated open assumption: the remaining complementary actual forcing remains precisely the original open debit on a smaller mask.

---

