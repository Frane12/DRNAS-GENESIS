# Spectral tail preserving recentering: exact heat and forced exponential center, actual initial threshold audit
25 Dec 2026 21:42 CET. Preserve physical same-history residual, no artificial resetting, no new physical dissipation allocation. Global fifth-order original exact result through .05187 remains unchanged. This note gives rigorous *representation and residual* formulas and actual threshold classification on exact original degree2 approximate center. It does NOT certify a new longer adaptive trajectory until all slabs pass.

## 1. Tail is state, not repeatedly charged jump
At any accepted recenter, let approximate Fourier state v0=c0+b0, real solenoidal, disjoint conjugate-symmetric core and retained sparse tail at the chosen classification threshold. This split is exactly an identity; no loss debit for merely relabeling modes. Carry actual error E,X and material-position uncertainty into next slab. If choosing a new rational center from exact old endpoint, charge actual difference ||v_new−v_old||₂ and H1 once, including any dyadic roundoff, projection, or genuine omitted modes; never charge the same retained tail as a fresh discarded error. If retaining true interval coefficients, propagate interval widths instead (not also debit the same difference). Update tail coefficients at recenter from exact old state, including damped/forced modes and all generated modes retained in approximate representation.

## 2. Exact semigroup tail and full residual
For local τ write v(τ)=c(τ)+b(τ), c rational Fourier polynomial on active core, b_k(τ)=exp(−ν|k|²τ)b_{0,k}. Then b′−νΔb=0 exactly. Full projected residual
r=c′−νΔc+P div(c⊗c+c⊗b+b⊗c+b⊗b).
Every core-tail and tail-tail term is in the true signed full residual and all generated modes retained in its evaluation. Choose core Taylor coefficient c_{n+1} from full physical NS (including Taylor derivatives of b) projected on core only; outside-core nonlinear forcing is actual residual, never assumed zero. Heat-only tail may severely underestimate nonlinear refeeding even if tail amplitude is tiny.
Tail heat identity (for approximation tail, NOT physical energy allocation):
||∇b(h)||₂²+2ν∫₀ʰ||Δb||₂²=||∇b0||₂² exactly with actual retained Fourier support. This records the actual viscous factor once. Repartition at endpoint does not change stock.

A stronger representation retains also known nonlinear tail forcing. Given full polynomial force q_p(s) assembled from actual full Taylor coefficients (q_p=Π(−v·∇v) coefficients through order p−1, no missing generated output in computed q coefficients), define
v(τ)=e^{ντΔ}v0+∫₀^τ e^{ν(τ−s)Δ} q_p(s) ds.
Then v′−νΔv=q_p exactly, so the **whole residual is r=P(v·∇v)+q_p** (if q_p represents negative projected advection). All nonlinear output beyond support of v or q remains in full residue by construction. This exponential-integrator center propagates every known tail mode and its known generated forcing; it is not the true NS solution unless residual vanishes. No error reset. For mode λ=ν|k|² and force monomial q_n s^n:
∫₀^h exp(−λ(h−s))s^n ds = n!h^{n+1}∑_{m≥0}(−λh)^m/(n+m+1)!.
Truncation after m=q has rigorous Lagrange error ≤ n!h^{n+1}(λh)^{q+1}/(n+q+2)! for λ≥0, by integral of pointwise heat Taylor remainder. Test 1536 exact rational Beta coefficient/remainder/sign assertions. For exact heat exponent interval use even/odd Taylor bounds (or scale to small x and outward interval repeated squaring), no float equality claim. 

## 3. Full computable residual via polynomial proxy and rigorous tail error
Let b_q finite time polynomial expansion of actual exponential b. Uniform Fourier moment error over 0≤τ≤h:
M_j(b−b_q)≤h^(q+1)/(q+1)! ∑ |k|₁^j(ν|k|²)^{q+1}|b_{0,k}|.
Similarly for forced exponential kernels using above integral remainder, including known full force modes. No bound on a hidden true-solution tail is inferred from this; the proxy error is only for approximate v representation. For proxy v_q, compute signed polynomial residual r_q using exact Fourier products with ALL generated modes and Bernstein coefficient cancellation; in pure heat-tail representation r_q=c′−νΔc+Pdiv(v_q⊗v_q); in forced exponential case r_q=q_p+Pdiv(v_q⊗v_q). **Do not differentiate truncated proxy tail and count heat derivative residual as if it were the exact exponential.** Actual residual correction is
r−r_q=Pdiv[v_q⊗d+d⊗v_q+d⊗d], d=v−v_q.
For j=0,1, full Fourier convolution gives
||Pdiv(a⊗b)||_{dot H^j}≤∑_{r=0}^{j+1} binom(j+1,r) M_r(a)M_{j+1-r}(b),
since |k+l|₂≤|k|₁+|l|₁ and ℓ²≤ℓ¹; no hidden cutoff. Apply to the three difference products, add to signed r_q upper norm once, and integrate. This is a conservative but genuine correction for all core-tail/tail-tail and generated modes, including any uncomputed approximation tail IF rigorously bounded in those moments (otherwise not allowed). True e still controlled with full historical signed H1 recurrence9788965d..., analytic smoothing bc97107c..., no shortcut to pointwise pressure error. 

## 4. Actual threshold audit, no dropped Fourier coefficient
Original axial exact degree2 center evaluated at τ=.001 (same exact rational approximate polynomial already H1 certified from t0). All 308 nonzero Fourier coefficients retained. Classify by actual vector coefficient magnitude, conjugate pairs preserved. Exact L2/H1 tail norms and full projected nonlinear source outside core evaluated by complete rational convolution, including newly generated modes. 
|threshold|core|retained tail|tail H1 upper|outside-core nonlinear forcing H1 upper at center| 
|---|---:|---:|---:|---:|
|1e−7|116|192|1.872e−6|.003750798|
|1e−9|292|16|1.9e−8|.000041817|
|1e−11|308|0|0|.000017441|
|no-drop all currently nonzero modes|308|0|0|.000017441|
The last forcing survives because FREEZING the current core support does not contain all new nonlinear output. A true unlimited-support polynomial or forced exponential center includes generated modes; no-drop classification is not automatically zero residual. The source values are actual exact RATIONAL U0 polynomial forcing, not true fluid pressure or event data. Explicit signs preserved for calculated source; table reports norm. 
For retained tail alone, heat factor at ν=.001 with local h=.001 decreases its H1-square by relative ≈2.30556e−5 (threshold1e−7) or ≈4.39990e−5 (1e−9), certified outward intervals from e^(−2λh) order4/5. For h=.004 ratios ≈9.22192e−5,1.75985e−4 respectively. Thus at this EARLY modest-frequency approximate state, viscous damping is much weaker than potential nonlinear tail creation; do not infer general high-frequency behavior. Degree2 heat-proxy error moments at h=.004 for 1e−7 are bounded ≈[2.099e−19,1.212e−18,7.151e−18], demonstrating exponent evaluation is not the dominant error on this particular early state. All exact fractions archived.
The above classifies and propagates the actual retained approximation tail analytically; no full adaptive new accepted interval reported. Agent preparing actual no-drop/threshold pilots. Memory/cost comparison only upon actual validated runs. Original global p5 success retained. R_rem open; 3/4 D3 untouched.
