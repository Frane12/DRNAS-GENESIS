# Intermediate fresh Gram: exact lag telescope, paid low temporal difference and full relative NS coupling
28 Dec 2026. **PROVED partial telescopic gates and exact relative equations.** No new viscosity or J_E/A debit; 3/4 D3 untouched. From independently audited 2816550, ce39dab. The signed high relative response and the critical subsequence deficit remain open.

## 1. Exact lag-preserving telescope and its common-transport commutator

On an original complete first passage I=[a,b], M=M_j, Δ=b−a, a_j=M/(4U_j), use f(s) of 2816550, with its true fresh Fourier mask and source-side projection Q_s*. Its physical receiver support B has λ=|k|²>a_j. It vanishes when s≤b−2L_j/(νa_j), so let
T_f=min(Δ,2L_j/(νa_j)), a_f=b−T_f.
Anchoring an estimate at the actual a_f does not restart the NS trajectory or regenerate e with a different endpoint.

For ℓ=s−r>0 define the real self-adjoint Fourier multiplier M_ℓ with symbol m(Mλℓ/Λ_time), where m=0 below 1 and =1 above 2, smooth, 0≤m≤1, sup x|m′(x)| finite. This is a smooth intermediate-lag selector; the difference from a sharp selector is supported in the already paid wider near strip (constant 16Λ_time). Λ_time has units [M][λ][t]. It is independent of the midpoint time at fixed ℓ. Let G_ℓ(s,r)=<M_ℓ f(s),f(r)>.
With f_s+u(s)·∇f=R_s, all R terms from 2816550 retained, exact two-time differentiation at fixed lag gives
(∂s+∂r)G_ℓ
= <M_ℓ f(s),(u(s)−u(r))·∇f(r)>
 − <[M_ℓ,u(s)·∇] f(s),f(r)>
 + <M_ℓ R_s,f(r)>+<M_ℓ f(s),R_r>.
Derivation: expand M_ℓ(u(s)·∇f(s)), integrate the common div-free transport by parts; sign of commutator as displayed. The lag selector does not move along this diagonal. Actual fresh mask and rank projection derivatives stay in R. If sharp or changing projections are used, retain their jumps in the diagonal integration; the estimates below bound physical integrands without differentiating singular quotients.

For each fixed lag 0<ℓ<T_f, with r=t, s=t+ℓ, integration by parts gives
∫_{a_f}^{b−ℓ} G_ℓ(t+ℓ,t)dt
= (b−ℓ−a_f) G_ℓ(a_f+ℓ,a_f)
 +∫_{a_f}^{b−ℓ} (b−ℓ−t)(∂s+∂r)G_ℓ(t+ℓ,t)dt
on smooth pieces, with the corresponding signed interior jumps in distributional versions. This retains the real terminal/start boundary, not a purported zero endpoint. For stages whose fresh cutoff sets the beginning a_f, f(a_f)=0 by actual heat age; otherwise start term may remain. The full intermediate signed Gram has factor 2/M integrated in ℓ (symmetry and the time diagonal has measure zero). This is an exact telescope, not summability by itself.

## 2. Absolute cumulative control of the low spatial part of the actual two-time velocity difference

Let v_ℓ(t)=u(t+ℓ)−u(t) on the same history and project only the difference to |p|²≤K_j. By the actual Fourier mild momentum equation,
|N_hat(p,t)|≤C_F U_j |p|, C_F=(2π)^−3/2, and
|u_hat(p,t)|≤|u_hat(p,a_f)|+C_F U_j |p|T_f for t∈[a_f,b].
Thus for almost every frequency (with the actual mild representative) and all pairs in the recent window,
| (u(s)−u(r))_hat(p) | 1_{|p|²≤K_j} ≤ |s−r| D_j(p),
D_j(p)=1_{|p|²≤K_j}[C_F U_j|p|+ν|p|²|u_hat(p,a_f)|+ν C_F U_j T_f |p|³].
By ordinary integration and Fourier Cauchy,
||D_j||_{L¹(dp)}≤C[U_j K_j²+ν√U_j K_j^(7/4)+ν U_j T_f K_j³].
This keeps the full pressure-projected force and actual viscous time change, with no U floor.

Consider the actual low-difference term in the lag telescope of section 1, normalized by 2/M and weight b−s. Take absolute values only for this paid portion. Let n_s(k)=widehat(Q_s*N)(k), τ_s=b−s. Fourier convolution/Parseval bounds the pointwise absolute transport using |u_diff_hat(p)|≤ℓ D_j(p) and
|f_hat(s,k)|≤√λ exp(−νλτ_s)|n_s(k)|,
|∇f_hat(r,k′)|≤λ′ exp(−νλ′τ_r)|n_r(k′)|, k′=k−p.
Both actual receiving factors are supported in B, λ,λ′≥a_j. The multiplier M_ℓ is a contraction. Since s≥r, ℓ=τ_r−τ_s≤τ_r, the two real time factors (b−s)ℓ are ≤τ_s τ_r. Upper-bound the resulting nonnegative ordered-pair integral by the full independent time square. Fourier-frequency Cauchy separately in the two times is legitimate with no assumption their phases are independent:
∫ τ_s √λ exp(−νλτ_s)|n_s(k)|ds ≤ [1/(4ν³λ²)]^(1/2) (∫|n_s(k)|² ds)^(1/2),
∫ τ_r λ′ exp(−νλ′τ_r)|n_r(k′)|dr ≤ [1/(4ν³λ′)]^(1/2) (∫|n_r(k′)|² dr)^(1/2).
These constants use ∫₀∞ τ²e^(−2νλτ)dτ=1/(4ν³λ³). Let h(k)=(∫_{a_f}^b |n_s(k)|²ds)^(1/2); ||h||²≤4M² A_clock,j by Z≤2M and the actual projection contraction. Fourier Young ∫dp D_j(p)∫dk h(k)h(k−p)≤||D_j||₁||h||². Hence the absolute low-difference part of the **original lag telescope**, including the 2/M normalization, is bounded by
2 C_F ||D_j||₁ M/(ν³ a_j^(3/2)) A_clock,j.
All actual heat factors used, no uncontrolled future norm. Since M/a_j^(3/2)=8 U_j^(3/2)/√M and T_f≤2L_j/(νa_j), choose K_j=K_* (M/Z₀)^(1/4) for a fixed dimensional squared-frequency scale K_*>0. The coefficient is bounded uniformly in j: K_j²/√M constant, K_j^(7/4)/√M scales X_j^(-1/16), and T_f K_j³/√M≤C (1+log X_j) X_j^(-3/4). Use U_j≤U₀; no positive lower energy. Consequently the **unweighted absolute cumulative low temporal difference term** is ≤C(u₀,ν,K_*) Σ A_clock,j<∞. This is a new piece of the exact common-transport telescope, not a control of the full high spatial velocity difference or its other terms.

For completeness a fixed-low-frequency part of the lag-multiplier transport commutator can also be paid. For p in |p|²≤K with fixed K and all sufficiently late j (√K≤√a_j/2), the smooth log-derivative of m gives |k′||m(Mλℓ/Λ_time)−m(Mλ′ℓ/Λ_time)|≤C|p|. Use the actual envelope |u_hat(s,p)|≤|u_hat(a_f,p)|+C_F U_j|p|T_f. Its |p|-weighted L¹ norm on the fixed low band is ≤C(√U_j K^(5/4)+U_jT_f K^(5/2)). In the time-weighted telescope, the s-factor has τ_s√λ′ heat, the r-factor √λ heat: their time Cauchy constants are 1/(2ν^(3/2)λ′) and 1/√(2ν). Young convolution and ∫||Q*N||²≤4M² A_clock,j give |commutator_low|≤Cν^−2 (M/a_j)[√U_j K^(5/4)+U_jT_f K^(5/2)] A_clock,j, summable since M/a_j=4U_j. Finitely many earlier stages are smooth finite prefixes. This covers the smooth-lag multiplier's low spatial commutator only, not the entire R_s pressure/transport commutator. It is an alternative ownership within the same intermediate telescope; no additional physical energy allowance claimed.

## 3. Exact coupled relative and mean Navier–Stokes equations

Fix any lag τ≥0 with both times in an actual smooth prefix. Use u_+=u(t+τ), u_−=u(t), v=u_+−u_−, a=(u_++u_−)/2; π=p_+−p_−, pbar=(p_++p_−)/2. Both a and v divergence-free. The exact quadratic identities give
v_t+(a·∇)v+(v·∇)a+∇π=νΔv,
a_t+(a·∇)a+(1/4)(v·∇)v+∇pbar=νΔa.
Full pressures:
−Δπ=∂i∂j(a_i v_j+v_i a_j),
−Δpbar=∂i∂j(a_i a_j+v_i v_j/4).
No equation for a different fluid has been introduced. The actual relative deformation response in gradient form retains every term:
(∂t+a_j∂j−νΔ) ∂_k v_i
=−(∂_k a_j)∂_j v_i−(∂_k v_j)∂_j a_i−v_j∂_j∂_k a_i−∂_k∂_i π.
Thus the high relative gradient pressure couples to the same original mean deformation, not an independent arbitrary pressure Hessian.

Integrating the two exact energies with S_a=(∇a+(∇a)^T)/2:
(1/2)(||v||²)' +ν||∇v||² = −∫ v·S_a v,
(1/2)(||a||²)' +ν||∇a||² = +(1/4)∫ v·S_a v.
The mixed exchange cancels **exactly** in the nonnegative storage
E_relmean=||a||²+||v||²/4=(||u_+||²+||u_−||²)/2,
(1/2)E_relmean′+ν(||∇a||²+||∇v||²/4)=0.
This is the average of the two actual energy balances; not a new independent dissipation budget or monotone ||v||². It has no sign forcing separate deformation exchange. Pressure cancels only in these divergence-free global energy contractions; pressure inside the full Gram generator remains.

For variable lag τ(t), the exact equations acquire τ′ u_{+,t} in the v equation and τ′ u_{+,t}/2 in the a equation (actual u_t at the shifted physical time, including N−νLu). The corresponding joint energy equality has right side −ντ′ Z(t+τ)/2; the relative energy's extra term is τ′<v,u_{+,t}>. Do not ignore these terms or assume a sign. Actual changing spatial or temporal masks also retain their derivatives and moving window endpoints; the lag-diagonal calculation uses a fixed τ parameter to avoid falsely setting a variable lag derivative to zero.

## 4. Relative field inserted into the same signed Gram

For fixed lag ℓ, define the real tensor pair
B_i(t,ℓ)=Σ_α (M_ℓ f(t+ℓ))_α ∂_i f(t)_α,
where α indexes the gradient-vector components. The remaining transport term of section 1 is exactly <v_ℓ, B>=<v_ℓ,ΠB>; no longitudinal pressure work survives this contraction. With any smooth solenoidal actual test ψ=ΠB, or a suitably regularized frequency part of it, the full relative equation gives
d<v,ψ>/dt = <v, ψ_t + a·∇ψ − (∇a)^T ψ − ν Lψ>.
Here ψ_t uses the full two-time f tangents, including real pressure/Leray commutators, projection/activation derivatives, and shared transport; replacing ψ_t by an independent estimate would lose their possible cancellations. The pressure in the v equation cancels against the solenoidal test, but not the pressure in ψ_t. This insertion establishes the exact mathematical route for a joint response: neither the relative deformation nor the high relative transport is assumed favorable. The nonnegative E_relmean identity controls only the original energy and cannot by itself pay ψ's high derivatives.

An additional actual time-continuity consequence of the same original clocks (no new dissipation):
||v(t)||_{dot H^-1} ≤ C U_j^(1/4) τ^(1/4) (∫_t^{t+τ} Z)^(3/4)
 +ν τ^(1/2)(∫_t^{t+τ}Z)^(1/2).
Indeed ||N||_{dot H^-1}≤C U^(1/4)Z^(3/4), ||νLu||_{dot H^-1}=ν√Z; integrate u_t, Hölder. For all t,t+τ in a fixed stage, use Young in time with _zero extensions of the actual source on the stage only_: ||v||_{L²_t dot H^-1}≤C U_j^(1/4) τ^(3/4) Eclock,j^(3/4)+ν τ Eclock,j^(1/2) (kernels 1_{[0,τ]} in L^{4/3} and L¹ separately). Also ∫||∇v||²≤4 Eclock,j by the exact stage translation bound. By spatial interpolation and time Cauchy,
∫_{a}^{b−τ} ||v(t)||²dt ≤ C U_j^(1/4) τ^(3/4) Eclock,j^(5/4)+ Cντ Eclock,j.
This is a genuine relative translation cost from the previous energy clock, uniform for finite horizon; no hidden regularity or assumption that the moving high-frequency pair ψ is bounded. The high relative transport, deformation and commutator in the *same* Gram still require joint high-frequency compensation. A small negative-Sobolev or time-integrated L² difference does not control its high frequency derivative dual.

## 5. Remaining obstruction and subsequence target

By independent stagewise lemma ce39dab, hypothetical infinite same-fluid first passages necessitate intermediate signed Gram ≥κ²−o(1) on every late complete stage. The new low temporal difference and low lag-commutator sectors are paid absolutely in its actual lag telescope; no repeat of the old/low-vector or near-lag costs. CORE's explicit admissible scalar/heat/Gram countermodel in 29587a3 shows finite clocks, even the proposed stronger inverse sum, do not imply a weak subsequence on their own (not NS). CORE's genuine local coherent witnesses retain constructive signs. Thus the needed independent high relative response must use the actual coupled full dynamics; the exact identities here do NOT establish its uniform harmonic upper or a fixed deficit below κ² on any infinite subsequence. GLOBAL REGULARITY — OPEN.
