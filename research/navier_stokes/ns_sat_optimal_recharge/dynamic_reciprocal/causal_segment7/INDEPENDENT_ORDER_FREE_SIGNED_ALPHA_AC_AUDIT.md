# Independent order-free signed alpha AC audit

27 Dec 2026. **DOKAZANO**: exact signed mask identity for arbitrary entrances, exits, tangencies and accumulations; explicit sharp-in-the-account sufficient bound for the positive variation of the critical product and standard endpoint continuation. **OTVORENO**: uniform upper bound for the signed alpha source for arbitrary full NS histories. No fresh debit of J_E/A or ¾D3.

## 1. Definitions, exact scalar laws, domains

Use real, unforced, incompressible R³ NS with ν>0 and classical smooth finite-energy solution on preterminal [0,T*). All differentiations on compact smooth prefixes, with sufficiently regular admissible data. Use raw U=||u||₂²=2E, Z=||∇u||₂², Y=Z′/2, c=Z/U, B=UZ. On a nontrivial singular candidate U>0 on every preterminal compact prefix (if U reaches zero at a smooth time, the field is zero and continues). Also Z>0 since a nonzero constant cannot be in L²(R³). Separate identically zero solution.

Set χ=UY/(ν Z²); this χ is real and locally AC, with χ>0 iff Y>0. Define α=ZY′/(2Y²) only where Y>0. No division at Y=0, χ=0 or χ<0 required. From U′=−2νZ and Z′=2Y,

    (log Z)′=2ν cχ,
    (log B)′=2ν c(χ−1),
    χ′= UY′/(νZ²)−2ν cχ(1+2χ).

When Y>0 the last becomes

    χ′=2ν cχ[(α−2)χ−1].

In particular the entire positive variation of log B, not just its running records, is supported on Ω={χ>1}.

## 2. Absolute continuity and exact masked identity

Let F=f(χ), f(x)=log(max{1,x}) for all real x. This composition is well-defined even if χ≤0. The scalar map f is globally 1-Lipschitz: it is constant on x≤1 and on x≥1 has derivative 1/x≤1. Therefore F is AC on each compact preterminal time interval, regardless of the number of components of Ω. Its a.e. derivative equals f′(χ)χ′ away from χ=1. On {χ=1}, χ′=0 a.e. (standard AC level-set property; at density points of that level set where χ is differentiable, a sequence of distinct same-level times forces derivative zero), and the Lipschitz bound gives F′=0 where χ′=0. Thus

    F′=1_Ω χ′/χ  a.e.

Rearrange the signed χ law only on Ω, where χ>1 and Y>0:

    (α−2)(log Z)′=χ′/χ+2νc.

Define I(t)=∫₀ᵗ1_Ω(α−2)dlogZ using dlogZ=(Z′/Z)dt; the integrand is zero off Ω, requiring no evaluation of α there. On a compact smooth prefix it is integrable (on Ω the identity above controls it by continuous χ′ and c; 1/χ<1). Set C(t)=2ν∫₀ᵗ1_Ω c(s)ds≥0, nondecreasing AC. Exactly,

    I(t)=F(t)−F(0)+C(t).                                    (1)

No summation of open episodes or finite partition is needed. The level χ=1 causes no atom: even if crossings or tangencies accumulate infinitely, this is a direct AC chain rule, and incomplete terminal episodes have the actual F(t) endpoint. On Ω, dlogZ is positive. Its α−2 integrand remains signed; replacing α−2 by its positive part is not necessary.

## 3. Uniform signed upper bound and sharpened exact variation estimate

For a fixed t define A_t=F(0)+sup_{0≤s≤t} I(s)≥0 because I(0)=0 and F(0)≥0. Equation (1) gives at every s≤t

    0≤F(s), C(s),   F(s)+C(s)≤A_t,
    χ(s)≤exp(A_t),   C(s)≤A_t.

A uniform upper bound I(s)≤M for all s<T* thus gives A=M+F(0)≥0, supχ≤e^A and ∫_Ω c≤A/(2ν). On Ω, χ=e^F≤e^(A_t−C(s)). The true total positive variation of log B satisfies

    V_+(logB;[0,t]) = ∫₀ᵗ[(logB)′]_+
                     = ∫₀ᵗ (χ−1) C′(s) ds
                     ≤∫₀ᵗ (exp(A_t−C(s))−1) C′(s) ds
                     = exp(A_t)(1−exp(−C(t)))−C(t)
                     ≤ exp(A_t)−1−A_t.                       (2)

The equality in the middle is the AC chain rule for a primitive of exp(A_t−v)−1. The final function is increasing in C∈[0,A_t], hence its maximum is at C=A_t. This improves the simple bound A_t(exp(A_t)−1), while using only the same exact account. It is not asserted that an actual NS field attains equality.

For A finite, all t<T* satisfy

    B(t)≤B(0) exp(exp(A)−1−A).

Indeed log B(t)−log B(0)≤V_+. Interpolation with the homogeneous Sobolev inequality gives ||u||₃≤C_S^(1/2)(UZ)^(1/4), so the bound implies u∈L∞(0,T*;L³(R³)). The classical endpoint continuation/regularity theorem of Escauriaza–Seregin–Šverák (2003, DOI https://doi.org/10.1070/RM2003v058n02ABEH000609) then rules out a finite maximal singular time for this admissible NS solution. This continuation uses an established theorem, not a proof of uniform I for arbitrary initial data.

## 4. Necessary singularity statement, precise limsup

If a finite singular T* exists, endpoint continuation implies sup B=∞ on its smooth prefix. Consequently V_+(logB;[0,t])→∞ as t↑T*. From (2), writing g(a)=e^a−1−a increasing from zero on a≥0,

    A_t≥g^{-1}(V_+(logB;[0,t])) →∞.

Therefore limsup_{t↑T*} I(t)=+∞. This necessary condition is independent of whether U→0 or has a positive limit, and independent of the order, number or persistence of the episodes of B growth. It is stronger than requiring a positive value of α−2 at a time: the signed cumulative source must be unbounded above along the same fluid history.

One must not replace limsup by an ordinary limit without further proof. Specifically:

- If C(t)→∞, I(t)≥C(t)−F(0)→∞.
- If C(t) has a finite limit but the solution is singular, F(t) must be unbounded above, hence limsupχ=∞; F can drop, so only limsup follows from this identity.
- If lim U(t)>0 then ∫₀^{T*} c dt=log(U0/U*)/(2ν)<∞, in particular C is bounded. Thus this positive-energy singular alternative requires unbounded χ, not merely a prolonged moderate positive product-growth rate.
- B bounded alone has not been used to deduce I bounded; (1)–(2) are a sufficient continuation gate, not a claimed equivalence with global smoothness.

## 5. Scope

All constants above use the original kinetic-energy identity and exact normalized derivative laws. Neither c nor χ is assumed bounded before deduction. No new J_E/A or reserved ¾D3 is charged; the same signed source is tracked under its true mask. Remaining decisive analytical problem: bound I(t) uniformly from full NS on arbitrary f.i. histories or find a genuine dynamical incompatibility for singular candidates. This proof establishes the new sufficient criterion without replacing that missing bound by a claim of closure.

**GLOBAL REGULARITY — OPEN.**
