# DRNAS — exact intersection of gradient and mixed L²/H¹ source bounds
26 Dec 2026. **Exact crossover and conditional selectors, no proof of full coverage.** Original ν>0 unforced incompressible R³ NS on smooth prefixes; fixed actual history, U=2E, Z=||∇u||²,A=||Lu||²,B=||∇Lu||²,L=−Δ,N=−𝓟(u·∇u),P=<N,Lu>,GA=<N,L²u>. m=A/Z,c=Z/U, Δ=m−c,V=B/A−m, C_N=GA/A−P/Z. Existing all-record Ω_K={K_rec=UA/M²>1}; K_rec>1 includes every increasing record but is not equivalent to active growth. All source-only masks acted on current common input, all prior J_E/A and physical ¾D3 allocations retained. 
## 1. Same exact source, same time units, no new physical account
Gradient-only Bessel (CORE a8d988...):
 F_N=||∇N||₂, r_g=√(V/A)√(F_N²−P²/Z), b_g=P/Z+r_g.
Then GA/A≤b_g and (GA/A)_+≤(b_g)_+. Actual P sign preserved. 
Mixed W=I+θL, θ>0 e.g. θ=Z/A, n=W^.5N,a_j=W^−.5 L^j u (j=0,1,2). Define weighted spectral moments M_i=<u,W^-1 L^i u>, i=0..4, and Dθ=M0 M2−M1², Fθ=M0 M3−M1 M2.
M_i+θ M_{i+1}=(U,Z,A,B)_i for i=0,1,2,3. M4≤B/θ; no actual C4 bound. a0,a1,a2 Gram entries M_{i+j}. Exact energy cancellation <n,a0>=0, <n,a1>=P,<n,a2>=GA. Orthogonalized b1=a1−M1/M0 a0, b2=a2−M2/M0 a0−ℓθ b1, ℓθ=Fθ/Dθ. 
||b1||²=Dθ/M0, ||b2||²=Rθ=M4−M2²/M0−Fθ²/(M0 Dθ)≥0. 
r_m=√Rθ/A ·√(||N||²+θ||∇N||²−P²M0/Dθ), b_m=ℓθ P/A+r_m.
Exact common input GA/A≤b_m. Use actual finite nonnegative Gram/roots, or direct near-degenerate no-D estimate |GA|≤||n||√(M4−M2²/M0), no division by small D. On nonzero R³ Dθ>0 by spectral variance (weight positive, Fourier sphere has zero Lebesgue measure); no uniform lower assumed. On exact monochromatic periodic support energy cancels GA=P=0 without dividing. If θ positive, these are legitimate pointwise source representations; no time variation of a mask or physical dissipation.
Joint positive source bound is **min((b_g)_+, (b_m)_+, prior valid common source envelopes)**. Same units GA/A (inverse time). Actual total signed source and normalized viscosity in all-record identity remain unchanged. For exact two-sided interval, apply also to −GA with signs reversed, then intersect valid enclosures, not subtract positive-part upper as if exact. If choosing a source-only paid sector (b_g or b_m)_+≤T on actual Ω_K, only that actual signed input is charged once. Mixed no-new-credit scope independent CORE fcde188... gives strict improvement in actual periodic broad fields, localized actual R³ limits, and other fields where old is stronger. 
## 2. Analytic comparison: common coefficient premium
Using m=A/Z and above recurrences,
 M2−m M1+θ(M3−m M2)=0,
 Fθ−mDθ = (U/θ)(m M1−M2)≥0,
because m M1−M2=θ(M1 M3−M2²)/(M1+θM2)≥0 by spectral moment Cauchy. Thus λmix=ℓθ/m≥1 for nondegenerate spectral measure. At P≥0, mixed common coefficient can only increase, not diminish. Improvement then requires a **smaller residual allowance that offsets that premium**. On P<0, coefficient premium is favorable but may be overcome by r_m. Exactly
 b_m−b_g=(λmix−1) P/Z +r_m−r_g.
For positive source caps, if b_g≤0 old bound already zero; if b_g>0 mixed strictly improves exactly when r_g−r_m>(λmix−1)P/Z. The same relation on actual values, not independently boxed variables. Sufficient rigorously certified improvement uses a positive lower bound on RHS difference over the whole slab (or upper of b_m strictly below lower b_g), otherwise undecided, not false. 
At increasing record P/Z≥ν m>0; therefore necessary for strict improvement on such records is r_m<r_g and its decrease larger than premium. No claim that this always holds or either root monotone. 
## 3. Exact failure intersection and explicit necessary inequalities
Let T(t)≥0 denote an actually paid source-only threshold, e.g.
 T_clk=C τ′ z(1+H)/X_rec or T_cost=L τ′ H(v_s+1+γ)/X_rec
with τ′=M²/ν³,z=Z/M,X_rec=M/Z0,H=ν⁴A/(M²Z),v_s=V/m,γ=c/m, fixed actual finite constants. Known integrals of these clocks over true Ω_K finite from previous exact laws, not new physical credit. Choose T=max(T_clk,T_cost) only if both valid and integrable; max≤sum does not spend physical viscosity anew, assign fresh disjoint owner where each smaller upper is paid. 
An actual point NOT covered by either joint positive bound on this threshold (also remove all previously valid source-only owners) necessarily has b_g>T **and** b_m>T. Because T≥0, equivalence for actual evaluated bounds, not for uncertain numerical interval classification. 
Let p=P/Z, λ=ℓθ/m≥1. Then conditions are p+r_g>T, λp+r_m>T. Piecewise explicit:
- If p≤T, then V>0 and (V/A)(F_N²−P²/Z)>(T−p)², including equality p=T needing strict nonzero r_g. If p>T, this first inequality is automatic, no residual lower inferred.
- If λp≤T, then Rθ>0 and (Rθ/A²)(||N||²+θF_N²−P²M0/Dθ)>(T−λp)²; otherwise second is automatic, no residual lower inferred.
- If p≤0, both residual inequalities necessary simultaneously; if p≥0 and λp≤T both necessary; if p>T neither gives a necessary positive residual. Thus simply having large V or positive Γ is not equivalent to failure.
- At growing records p≥νm. Intersect with true Ω_K and all prior masks: Ω_K∩D_old^c∩{b_g>T}∩{b_m>T}. If any denominator/threshold enclosure undecided, retain unresolved in numerical audit. No unweighted uniform upper for fresh complement shown by this characterization. No assumption of finite V or bounded M.
## 4. Time evolution of lower mixed moments without demanding C4
θ=1/m>0, θ′=−2θ(C_N−νV) by exact full moment dynamics. For j=0,1,2,3 write spectral Q_θ=(I+θL)^−1, Q_θ′=−θ′ L Q_θ². On smooth prefixes exact
 M_j′=2⟨N,Q_θ L^j u⟩−2νM_{j+1}−θ′⟨u,L^{j+1} Q_θ² u⟩.
All pressure projected, derivatives of θ kept with actual sign, all actual moments here finite using B and θ>0. No monotonicity of θ, Gram or correlations. θ′ actual dependence may feed or brake the common projected regime. For j=4 derivative would introduce M5, not controlled by B alone; do not silently use as a no-C4 bound. The actual source envelope is algebraic on each time, so no need to differentiate M4 to apply it; any proposed cumulative control of its full derivative requires a rigorous new cancellation, not assumption. Can integrate lower j weighted moment laws on actual history, but existing budgets do not automatically bound time spent in the precise failure intersection. This is the explicitly open uniform cumulative obligation; no renamed lemma claimed solved.
 
## 5. Numerical validation
M0θ must come from actual true field/resolvent enclosure (or justified spectral measure interval); derive other weighted moments by recurrence while preserving common correlations; no invented M0 from only U,Z,A,B. Exact stored center Fourier coefficients allow M0θ for rational θ, with true-to-center errors via bounded W^-1, actual θ interval. If older center maps absent and only scalar moment boxes exist, provide honest conservative bounds or leave mixed gate undecided; do not identify periodic constants with R³. On real NS stored full extreme fields, use actual n norms and moment sums and label sampled vs continuum. Compare both exact same-time caps and their minimum, not a combination of two physical dissipations. 
No universal dominance: CORE fcde188... strict actual periodic example upper .447558482 gradient vs .412708311 mixed, true .4, and counterexample to universal domination; exact rational comparisons and localized R³ actual fields in independent archive. All proposed gates a priori source-only and no extra D3 reserve. Full R³ complement remains open.
