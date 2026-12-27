# Independent exact Euler center/directional quadrature — all 512 analytic grid plans

This is **DOKAZANO analytic grid-vs-continuum tail bound**, not measured integration or floating arithmetic certification. Actual CORE512 frozen manifest36f1eea, all512 field exact modes, periodic normalized measure, ν=0 raw (no viscosity division). Planner exact functional moments and all polynomial weight integrals; not a theorem about NS trajectories or full 7+5 panel. Target is a conservative quadrature sub-budget 10^-12 per listed raw coordinate, stricter than original ABS1e−10, not a change of acceptance gate. Measured values and arithmetic error still needed to accept actual continuum intervals/signs.

## Exact positive polynomial moments and signed weights

Let q=Sω=Gω, p=⟨ω·q⟩/Z, ρ=|ω|²/Z, j=ω·q/Z, h=d_j=j−pρ at Euler, V=|q−pω|²/Z≥0, H=h²≥0. Their means exact nonnegative polynomials (V degree≤4K, H≤6K in each periodic coordinate). h and centered moment include full signed p, not dropping cross terms. Physical raw Euler Qsp and QKsp reduce to two actual terms:
Qsp_center=⟨(b−C0)V⟩, QKsp_center=⟨(b−B)V⟩, directional=2⟨H/r⟩. Here b=log(1+ρ/ε), r=ρ+ε, B=⟨ρb⟩, C0=1−ε⟨b⟩ using exact ⟨ρ⟩=1. Center weights may be signed; positivity is ONLY V,H,ρ. These are exact raw formulas; ν-weighted other coordinates identically zero at Euler but not their unscaled diagnostics.

For ρ≤R, Chebyshev degree m polynomial for b with uniform tail δlog≤2q^(m+1)/[(m+1)(1−q)] and for 1/r tail δ1≤2q^(m+1)/[S(1−q)], S=√(ε²+εR), q=(R/2)/(ε+R/2+S). b differs from log r by constant, same tail. Root-of-unity periodic integration: weight approximant degree m in ρ has degree≤2Km per coordinate. Therefore N>2Km+6K integrates all needed polynomial products exactly, also exact low moments U,Z,p,Vmean,Hmean,⟨ρ⟩ and B/C0 approximants. Finite grid nonnegative V,H,ρ have same exact means as continuum. For each product, using |b−b_m|≤δlog and V≥0, both grid and integral errors ≤δlog⟨V⟩ individually. Their difference ≤2δlog⟨V⟩. B/C0 errors similarly use ⟨ρ⟩=1 or constant. Crucially grid p and Z agree exactly at this N, so no p normalizer perturbation in exact-grid derivation. Thus
|Qsp_center_grid−Qsp_center|≤2(1+ε)δlog⟨V⟩,
|QKsp_center_grid−QKsp_center|≤4δlog⟨V⟩,
|directional_grid−directional|≤4δ1⟨H⟩.
No supremum of product needed; use actual nonnegative moments, handles arbitrarily small near-zero signals. At ν>0 same directional formula with H=(d_j+νmρ)² and exact mean including cross; other viscous contractions need separate proof. No division at zero. To enclose whole Euler numerator add both coordinate radii; do not infer centered sign from nonnegative V alone.

## Independent exact common-denominator Fourier planner

Algorithm pin aecd4cc79e378efeb9915b90ceb95584b6e19d30. For each exact rational input choose integer common denominator D across all real and imag Fourier coefficients; store complex integer vectors Û=D uhat. Derivative coefficient i k_j integer, exact ω integer W=i k×Û; actual ωhat=W/D. Let Z_int=Σ|W|², q_int=Σ_(m+n=k) (W_m·i n)Û_n (actual qhat=q_int/D²), J_int=convolution W·q_int (actual ω·q coeff /D³) and P_int=real zero mode of J_int. Then p=P_int/(D Z_int), ρhat=Rho_int/Z_int with Rho_int=W·W convolution, jhat=J_int/(D Z_int). Exact centered coefficients:
v_s_hat=(Z_int q_int−P_int W)/(D² Z_int);
hhat=(Z_int J_int−P_int Rho_int)/(D Z_int²).
Parseval yields Vmean=Σ|Z_int q_int−P_int W|²/(D² Z_int³), Hmean=Σ|Z_int J_int−P_int Rho_int|²/(D² Z_int⁴), both exact nonnegative. All cross terms present via coefficient subtraction; no cancellation loss. R=1+Σ_{k≠0}(|Re Rho_int|+|Im Rho_int|)/Z_int (since ρ_0=1), uniform pointwise upper. All 512 metadata K independently match max actual coordinate frequency.

Slo=floor(2^64 sqrt(S²))/2^64 via integer square root of rational scaled floor numerator, strict positive lower. qhi=ceil(2^48 (R/2)/(ε+R/2+Slo))/2^48, <1 for all tested. Tail majorants rational increasing in q, decreasing S, exact. Binary search smallest common nonnegative degree m for these *particular conservative rational bounds* all≤10^-12; monotone tails, last previous fails when m>0. N_min_sufficient=2Km+6K+1. This is minimum in this common-degree sufficient-bound recipe, NOT mathematical minimum actual grid, optimal separate-degree grid, measured needed N, or proof grids smaller fail. Separate log/inverse degrees and sharper approximants can improve. No accepted precision at output changes thresholds.

## Executed all 512 exact plans

Input family / sufficient N range / m range / count N≤160:
- generic_rank3: 613–1633 /149–205 /0
- helical_near_collinear:977–2049 /118–126 /0
- wide_shell_concentration:1889–2593 /115–159 /0
- paired_triad_cancellation:1137–2609 /138–160 /0
- near_laplacian_gram:211–247 /102–120 /0
- near_helical_stealth:7–63 /0–28 /64
- low_U:13–721 /0–117 /42
- chi_threshold:129–1209 /13–148 /9

All512 exact evaluated, overall N7–2609. Only115 sufficient N≤160; the others need larger analytic bound or different method, not declared fails at smaller measured grids. Outputs shards with full exact moments, rational Slo,qhi, degree and outward 10^-18 bound previews:
F0 02ab8108ddca1cdf2664db61b20b048f6f995520
F1 d3582eb3df892b012f81ae852e8123e3abb26647
F2 4d64bcc6810ffa29480124f6778431fa25e5a35e
F3 95240e3286a8c39dcc8038a8bc1ac7b0565b9b81
F4 54529a3dc3cc32919192d2e0ecc1e3aa897f1b40
F5 ab53ed9f5750c0d30afb3a57c86cf0d188bb0944
F6 b57d8ac617c7c1e0442bd61133fff882e1b802fa
F7 79a110badb7d9685419a9e5d82026a3ad9dcc662.

Representative actual near_laplacian_gram_00: exact R=98110344901794000000000000/23500018999999994987457259, Vmean=9376522070340784987808422869211299157884850289440259/318096514368207800300333201112499464336804682632814656, Hmean exact in F4. m114, N235, center Qsp bound ≤3238/10^18, QKsp≤6094/10^18, directional≤958873/10^18. Previous m113 fails common prescribed sub-budget. Independent generic rational convolution reproduced same moments earlier.

**No measured or arithmetic certification from plan alone.** A grid N235+ or N2609 may exceed resource budget. Need explicit implementation and arithmetic interval budget plus evaluated coordinate to certify actual value. Existing original FAILs remain, no all-panel PASS inferred. Exact near-zero field interval method earlier does not require grid and remains rigorous independently. This is a true observable analytic quadrature forecast, no global regularity result.
