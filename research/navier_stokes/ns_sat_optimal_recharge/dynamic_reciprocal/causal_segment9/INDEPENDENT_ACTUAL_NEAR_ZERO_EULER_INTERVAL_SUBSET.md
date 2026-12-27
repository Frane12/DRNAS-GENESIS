# Rigorous actual near-zero subset of frozen CORE512 — Euler raw only

Actual frozen field near_helical_stealth_63, manifest36f1eeaf2347c334c19e0a43479d3da0df5b222d, chunk core512_f5.json, exact hash 6c29584a8ef82c2c23eabeb1f08bfd06521f1372d917863dd8586e7a36db41f5. Chosen by pre-existing smallest perturbation family metadata, not candidate diagnostic outputs. This is true rank3 periodic Fourier data, not manufactured single mode. No PDE step. All calculations rational BigInt, actual exact_modes, normalized periodic measure, ε=1/16, ν=0. No ν-divided quantity. Only this explicitly proved subset is certified; general blind panel numerical only.

Form ordered finite Fourier convolutions:
ω_k=i k×U_k;
q_k=Σ_(m+n=k) (ω_m·i n)U_n (same as Gω);
Z=Σ|ω_k|²; ρ_k=Σ_(m+n=k)ω_m·ω_n/Z;
j_k=Σ_(m+n=k)ω_m·q_n/Z; p=j_0;
v_s=q−pω, d_j=j−pρ.
Exact reduced rational results from independent JS BigInt complex convolution:
- Z=64000000000000000021/64000000000000000000.
- δ=Σ_(k≠0)(|Re ρ_k|+|Im ρ_k|)=112000000024/64000000000000000021 <2·10^-9. Thus ρ_0=1 and |ρ−1|≤δ everywhere, no trig evaluation needed.
- p=0 exactly (no nonzero triple sum here).
- V=∫|v_s|²/Z=16800000000000000001/102400000000000000033600000000000000000.
- D=∫d_j²=1075200000000000002528800000000000000021/52428800000000000034406400000000000005644800000000000000000.

Let r0=17/16, r±=r0±δ. b=log(1+ρ/ε), b0=log17 in exact interval [2833213344056216080/10^18,2833213344056216081/10^18] (atanh256 integer proof a830e976). Mean value theorem |b−b0|≤e_b=δ/r−. Since ∫ρ=1 and ρ≥0, B=∫ρb lies in same b interval. C0=1−ε∫b. Therefore b−C0 in [r0(b0_lower−e_b)−1,r0(b0_upper+e_b)−1], and |b−B|≤2e_b. Multiply by nonnegative |v_s|²/Z, integrate using exact V. Directional Euler h=d_j, and 2D/r+≤2∫d_j²/r≤2D/r−. All other five Q numerator entries and all five viscosity-weighted components are exactly 0 because ν=0 (unscaled Fisher diagnostics not asserted zero). Signed sums use exact interval addition. Integer outward floor/ceiling with denominator 10^30 gives:

| Raw contraction | lower numerator | upper numerator |
| --- | ---: | ---: |
| Qsp centered_variance | 329813067988 | 329813068563 |
| QKsp centered_variance | -541 | 541 |
| physical_directional (both) | 38602941112 | 38602941241 |
| Qsp total | 368416009101 | 368416009803 |
| QKsp total | 38602940572 | 38602941781 |

Each bound denominator 10^30 (e.g. QKsp raw total about 3.86·10^-20, strictly positive). QKsp centered variance interval genuinely contains zero; its sign not forced. All remaining raw terms singleton [0,0]. These are rigorous absolute intervals for tiny ACTUAL frozen field signals, not relative errors or a full arbitrary-panel cubature. Exact coordinatewise mutation tests can use these intervals; no claim to detect mutations below interval width. In particular swapping/zeroing a strictly positive directional coordinate is excluded, while sign flip of zero-containing QKsp centered term is unresolved by this certificate. No normalization at ν=0.
