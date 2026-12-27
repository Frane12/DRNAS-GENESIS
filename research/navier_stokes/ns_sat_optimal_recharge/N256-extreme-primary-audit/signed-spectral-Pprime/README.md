# Signed spectral output P′ and coupled P′−D′ on two accepted low-ν rank3 fields

No NS evolution. Verified .10 N192 source and .11 N256 accepted state, same exact checkpoints b3ebb797... and c4044b4f... from artifact 17764305825. Same velocity Fourier convention over (2π)^3 spatial mean. N256 half-step still in-progress, absent artifact at last check. This is a same-field derivative diagnostic, not numerical trajectory convergence or lifecycle proof.

## Exact decomposition

For q²=|k|², b=P_L(u×ω) explicitly Leray projected, P=Σ q² Re(ū·b) with Hermitian weights. Full tangent w=b−ν q²u. Split w_N=b and w_ν=−νq²u, b′_j=P_L(w_j×ω+u×curl w_j), j=N,ν:
P′_j(k)=q² Re(w_j*·b+u*·b′_j).
The contraction with solenoidal u removes the second explicit Leray projection exactly; b itself and w_N remain fully projected. P′_N first term q²|b|²≥0 across **all** generated output frequencies, including outside retained support. P′_ν first term −νq⁴ Re(ū·b) is signed. Both feedback terms computed from actual same field. Padded grid m256 and m360 >4K, includes all quadratic generated |k|∞≤2K and no cubic aliases into original |k|∞≤K pairing with u. Full cubic frequencies outside u-support need not be represented because their u multiplier is zero; no generated quadratic output filter used, numerical leakage beyond exact quadratic support measured 5.42e−32 / 2.01e−31 relative. This is output-shell signed derivative, **not an antisymmetric shell energy flux or proof of transfer direction**.

Totals .10 P′_N=206750.136846719 (self +938226.377320035; feedback −731476.240473316), P′_ν=−499.3322370684 (self −547.321486586; feedback +47.9892495173). .11 P′_N=250167.332935803 (self+1550265.62353628; feedback−1300098.29060048), P′_ν=−819.244967695704 (self−933.748577633; feedback+114.503609937). Negative nonlinear feedback/self ratio increases 77.964%→83.863%, but the raw net nonlinear P′ increases. Sum matches independently logged P′strain+pressure and P′visc within8.45e−10. Positive contribution P′_N from generated outputs outside retained cube is10.4505253947 at .10 and9.61098019695 at .11; not discarded.

## Signed dyadic output shells

| radial shell | P′N .10 | P′ν .10 | P′N .11 | P′ν .11 |
|---|---:|---:|---:|---:|
| [1,2) | +23465.8143 | +5.162585 | +21251.5363 | +2.705037 |
| [2,4) | −73338.1227 | +29.607688 | −39353.7448 | +36.041501 |
| [4,8) | +58820.8937 | −99.019113 | −8334.0264 | −68.898496 |
| [8,16) | +144036.1881 | −249.268954 | +176223.6793 | −317.130150 |
| [16,32) | +50232.0134 | −162.562161 | +86246.5508 | −348.253914 |
| [32,64) | +3513.3197 | −23.007232 | +13773.3776 | −117.543903 |
| [64,128) | +20.03031 | −.245050 | +359.96017 | −6.165042 |

All higher shells and zero shell retained in JSON, including generated outside cube. P′_ν positive on both low shells in both states; not globally positive. [4,8) changes nonlinear P′ sign from +58820.89 to −8334.03. [2,4) negative at both. Higher shells remain strongly positive and much of their net positive contribution increases. These are signed derivative patterns, not necessarily causal shell-to-shell transfer.

## Coupled per-shell D′ and H′

D′_N(k)=2νq⁴ Re(ū·b)=−2 P′ν_self(k), D′_ν(k)=−2ν²q⁶|u|². Native W shell moments independently summed, total W4263462.370682568→12091974.8760543. H′_N=P′_N−D′_N, H′_ν=P′_ν−D′_ν. This tangent split is distinct from grouping P′visc−ALL D′, because D′_N follows nonlinear tangent but has explicit ν factor.

.10 D′N=1094.64297317148, D′ν=−2.81060829216, D′=1091.83236487932; H′N=205655.493873548; H′ν=−496.52162877624; total H′=205158.972244771. .11 D′N=1867.49715526571, D′ν=−7.97140959632, D′=1859.52574566939; H′N=248299.835780537; H′ν=−811.27355809938; total H′=247488.562222438. Both match full logged H′ to roundoff.

The coupled [4,8) H′ changes sign +58415.57→−8737.70; [2,4) remains negative −73330.58→−39333.73. [8,16) H′ increases143299.92→175174.21; [16,32)49818.15071→85292.82885; [32,64)3459.82335→13487.58631. Positive viscous tangent remains on lower two shells (coupled H′ν). Thus intermediate output bands exhibit actual negative net tangent while higher bands grow; full H′ positive and increasing. No automatic temporal recurrence, one-way cascade, eventual dominance or universal cumulative bound.

Source scripts signed-shell-pprime.py and native-shell-moments.py; shell derivatives and coupled H′ JSON with signed terms preserved. Native same-field readout peak RSS2.03/5.52 GB; no new evolution.
