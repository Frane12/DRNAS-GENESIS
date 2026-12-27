# GENESIS — exact running signed alpha budget and log-log threshold

27 Dec 2026. **DOKAZANO** sharper implication of the order-independent signed alpha identity, without extra dissipation. **OTVORENO** actual uniform bound or suitably sub-log-log upper bound of that signed integral, and global regularity. This is a quantitative refinement of the continuation criterion, not a proof of its premise.

Use raw U,Z,Y and ν, c=Z/U, χ=UY/(νZ²), B_c=UZ as in EXACT_ALPHA_PHYSICAL_NET_AND_ENERGY_DINI_PRODUCT_SECTORS.md. Write F(t)=log max(1,χ(t)), a(t)=2ν∫₀ᵗ1_{χ>1}c ds, and I(t)=∫₀ᵗ1_{χ>1}(α−2)dlogZ. Each is locally AC on smooth nontrivial prefixes; a is nondecreasing. Exact identity F(t)+a(t)=F(0)+I(t). Let I*(t)=max_{0≤s≤t} I(s) (I(0)=0), D(t)=F(0)+I*(t)≥0. Then for every s≤t,

    0≤F(s),a(s),   F(s)+a(s)≤D(t).

The exact positive variation V(t) of log B_c is
     
    V(t)=∫₀ᵗ2νc(χ−1)_+ ds
        =∫₀ᵗ(exp F(s)−1) da(s),
        
using the AC clock a, with no derivative or switching cost outside the mask. Thus, for fixed t and keeping the *same* accumulated budget a rather than bounding F and a independently,

    V(t) ≤ ∫₀ᵗ(exp(D(t)−a(s))−1) da(s)
         = exp D(t) [1−exp(−a(t))]−a(t)
         ≤ exp D(t)−1−D(t).

The equality in the second line follows by the chain rule on locally AC a, also valid on plateaus. The final function of v=a(t) increases on 0≤v≤D(t), since its derivative is exp(D(t)−v)−1≥0. This is stronger than the coarse product bound (exp D−1)D, and includes arbitrary reactivation, tangencies and accumulations. Moreover the middle expression preserves the actual terminal a(t) if separately known.

Let L_B(t)=log(max_{0≤s≤t} B_c(s)/B_c(0))≥0. Since cumulative positive variation dominates running growth, exactly

    L_B(t) ≤ V(t) ≤ exp(F(0)+I*(t))−1−F(0)−I*(t).

Thus unbounded B_c necessarily implies D(t)→∞, with D(t)≥Ψ^{-1}(L_B(t)), Ψ(d)=exp d−1−d on d≥0 (continuous, strictly increasing for d>0, Ψ(0)=0). In particular

    I*(t) ≥ log(1+L_B(t))−F(0),

strictly sharper implicit form above for L_B>0. This is a *running supremum*, not a claim that I itself tends to infinity at every time. The implication requires no assumption that B_c grows persistently, that U stays positive at terminal, or that individual α−2 contributions have any sign. Uniform bounded I* suffices as before. Even a hypothesized eventual upper bound I*≤log(1+L_B)−F(0)−ε for any fixed ε>0 along a sequence L_B→∞ would contradict this necessary bound. More generally a sub-log-log bound liminf I*/log(1+L_B)<1 is impossible on an unbounded-product trajectory. These are sufficient targets only if actually proved from full NS on the true complement; no such general upper estimate follows from the budget identity.

Bounded B_c gives uniform L³ velocity norm via Sobolev interpolation and then the known endpoint continuation criterion; see the independent preceding analytical notes. The above bound merely sharpens the exact sufficient criterion and necessary singularity cost. It does not pay any previously open pressure, strain, Fourier or higher-memory term. Full J_E/A and ¾D3 remain untouched.

**GLOBAL REGULARITY — OPEN.**
