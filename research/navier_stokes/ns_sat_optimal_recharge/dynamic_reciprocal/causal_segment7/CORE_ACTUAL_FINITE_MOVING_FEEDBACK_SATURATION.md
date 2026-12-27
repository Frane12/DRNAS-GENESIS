# CORE — actual finite moving-feedback saturation, with exact quantifiers

27 Dec 2026. **DOKAZANO**: along a family of actual finite classical NS histories of different compact solenoidal R³ data with the same U₀ and positive viscosity, the moving signed integral approaches full saturation of its exact storage-plus-residual W, W→∞, for every fixed nonnegative integrable envelope locally AC at the initial clock. This is not a fixed-initial-data infinite path. No new J_E/A or ¾D₃.

Use the actual concentration-plus-reservoir construction in CORE_SIGNED_ALPHA_FINITE_HISTORY_FIXED_ENERGY_OBSTRUCTION.md (commit 5d04e710fa941e4fe85676b3da1fd77072dff4ed): for each sufficiently large λ, the genuine solution u_λ exists smoothly on [0,T_λ], T_λ=t₁/λ², with fixed initial energy U_* and fixed ν, χ_λ(0)≤1 and χ_λ(T_λ)≥c_*λ (eventually). Also U_λ(T_λ)=U_*+O(1/λ) from the exact high/reservoir energy scaling and chosen separation error. Its original energy identity gives positive clock s_λ(t)=log(U_*/U_λ(t)) which increases continuously, and s_λ(T_λ)→0. All moment errors refer to the full true solution; no later field is prescribed.

Let b(s)=1+f(s), f≥0 fixed, f∈L¹(0,∞), locally absolutely continuous on some [0,s₀] (or directly assume b≥1 bounded on a fixed initial interval with finite variation there). For every λ large choose a time t̂_λ in [0,T_λ] at which χ_λ attains its maximum on this compact interval. Write x_λ=χ_λ(t̂_λ)≥c_*λ, S_λ=s_λ(t̂_λ)≤s_λ(T_λ)→0. Then all prior χ≤x_λ. Let B_* =sup_{0≤s≤s₀} b(s)<∞, V_* =∫₀^{s₀}|b_s| ds<∞. These constants depend on the fixed b only, independent of λ.

For G_b(χ)=χ−b−b log(χ/b) on χ>b and 0 otherwise, define the actual

    W_b(S)=G_b(χ(S))+R_b(S),
    R_b(S)=∫₀^S(χ−b)_+ ds,

    I_b(S)=∫_{[0,S]∩{χ>b}}(χ−b)(α−2)dlogZ.

As χ_λ(0)≤1≤b(0), G_b(0)=0. The exact moving identity gives

    I_b−W_b = ∫₀^S1_{χ>b} b_s log(χ/b) ds.

At S_λ, x_λ→∞, so for large λ

    W_b(S_λ) ≥ G_b(x_λ) ≥ x_λ−B_*−B_*log x_λ,
    |I_b(S_λ)−W_b(S_λ)| ≤ V_* log x_λ.

Hence W_b(S_λ)→∞, and

    |I_b(S_λ)/W_b(S_λ)−1|
        ≤ V_* log x_λ/(x_λ−B_*−B_*log x_λ) → 0.

For constant b=1 it is exact equality on each such finite trajectory (a tautological consequence of the identity); varying fixed AC b still has asymptotic saturation at these genuine finite NS states. For any prescribed θ<1,

    I_b(S_λ)−θ W_b(S_λ)
        ≥ (1−θ) W_b(S_λ)−V_*log x_λ →∞.

Thus no C depending only fixed U₀,ν,f and a prescribed positive finite horizon T can make that strict fractional bound hold uniformly over all initial data with these fixed parameters, even though all solutions in this construction are smooth up to the test time T_λ≤T. This conclusion would remain true if the universal θ is fixed by those same quantities. It does NOT disprove C depending on the entire initial field u₀ (or θ depending on u₀), which is precisely the actual project target. In particular no infinitely regenerating fluid, blowup or universal failure of an initial-data-dependent cumulative estimate is demonstrated. This is a genuine physical finite-family saturation obstruction to any universal scalar estimate, not a proof of failure of the original regularity strategy.

**GLOBAL REGULARITY — OPEN.**