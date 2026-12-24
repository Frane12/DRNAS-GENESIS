# Whole-domain joint T1,T2,W on same low-ν rank3 fields

No NS integration. Verified source .10 N192 and accepted .11 N256 native checkpoints in artifact 17764305825, ZIP sha256 cedcd737f5a52cbe7c48b7235f07e6e75fb041bd486c6f85962191d7e1a68040. Source b3ebb797... and accepted c4044b4f... exact checkpoints. Native retained support and Fourier normalization same as previous audit. Low-half job still running, no paired N256 endpoint available at check.

Define G_ij=∂_jω_i, S=sym∇u, W=||Δω||². Independently directly evaluate W from ∑|k|⁶|u_k|² and ∑|k|⁴|ω_k|² (Hermitian weights). Two routes agree relative 2.1844e−16 at .10 and zero at .11. Define X=∫∑ₖ∂ₖω·S∂ₖω, Y=∫∑ₖ∂ₖω·(∂ₖ S)ω, U=∫∑ₖij∂ₖω_i∂ₖu_j∂ⱼω_i. On whole-domain incompressible periodic/decaying fields Y=0 exactly: −2Y=∫ω·ΔSω=∫ω·(ω·∇)Δu=∫curlω·(ω·∇)ω=0 (IBP, Δu=−curlω, (ω·∇)ω=∇|ω|²/2−ω×curlω). This uses whole-domain integration, not valid automatically on masks. Thus T1=X=∫S:GGᵀ and T2=U=∫S:GᵀG. No sign assumed.

P′visc=−2νT1, D′/(2ν)=T1−T2−νW, H′visc=−4νT1+2νT2+2ν²W. First imply T1/T2 values from logged signed full tangent; separately evaluate X,Y,U from direct gradient and second-derivative fields. Native quadrature alias-free for cubic spatial means (3K<n, n192 cut63 and n256 cut85); not exact real-arithmetic certification.

| quantity | .10 | .11 |
|---|---:|---:|
| W | 4263462.370682571 | 12091974.876054317 |
| W/A | 101.221259322 | 180.072281721 |
| T1 direct | 434866.209446883 | 713476.774105141 |
| T2 direct | −518453.454501713 | −912918.136488208 |
| Y numerical | −1.57e−11 | +1.34e−10 |
| T1−T2 | 953319.663948596 | 1626394.910593350 |
| T1+T2 | −83587.245054830 | −199441.362383067 |
| −4νT1 | −998.664474137 | −1638.489935391 |
| 2νT2 | −595.310736103 | −1048.252187570 |
| 2ν²W | +2.810608292 | +7.971409596 |
| combined H′visc | −1591.164601948 | −2678.770713365 |
| nonviscous pressure | +1986.895528668 | −2021.282179072 |
| nonviscous strain | +204763.241318052 | +252188.615114875 |
| full H′ | +205158.972244772 | +247488.562222438 |

Direct and tangent-inferred contractions agree absolute <5e−10. Full joint viscosity residual <5e−13. W grows 2.83619×, T1 grows1.64068×, |T2| grows1.76085×, T1−T2 grows1.70603×, negative combined response magnitude grows1.68353×. Opposite signs of T1/T2 are actual measurements on these fields, not universal constraints. Positive high derivative +2ν²W is relatively small in these two finite states and cannot be dropped generally. The direct full viscous block strengthens while raw H′ remains positive and increases. Thus no actual shutdown, no proof of universally favorable gradient geometry.

## Causal whole-D′ block (sampled illustration)
Use exact record kernel w(s)=(M(s)^−2−M(t)^−2)/4. On actual advancing records the −D′ block has exact integration by parts:
∫ w(−D′) ds=w(s0)D(s0)−∫ D/(2M²)dL, including all intervening time. No H+ cutoff, no double spending of D′. For sampled rising .10→.11 data with M=sampled Z, direct trapezoids: strain +1.331398243e−5; pressure +5.21377329e−8 (earlier positive contribution outweighs late negative within this kernel); P′visc −3.5603068e−8; −D′−7.88560451e−8. D-initial term3.051455154e−7 minus sampled record debit3.847947432e−7 gives −7.964922775e−8, two quadratures differ7.9318e−10. Total signed ≈+1.325166105e−5, not a shutdown. Sparse sample record measure and quadrature not continuum-certified; no assertion of unsampled maxima. The cumulative source still requires mathematical control.
