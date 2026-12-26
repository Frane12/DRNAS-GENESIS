# Stress-memory selected energy floor with arbitrary switches

26 Dec 2026. Addendum to independent explicit low-frequency stress audit c966ff97a54ea812fa25798cedcefa9570b6afd0. Same exact unforced smooth R³ NS prefixes, fixed Schwartz data, ν>0 and finite upper horizon T. Preserve full J_E/A and ¾D3.

Notation as there: U=||u||², A0=D_k û0(0) skew imaginary, c_F=(2π)^(-3/2), W(t)=∫₀ᵗ∫ u⊗u dx ds, W° trace-free. Explicit data-based remainder satisfies uniformly in n, t<T:
    || û(ρn,t)/ρ − A0 n + i c_F Π_n W(t)n || ≤ L1 ρ+L2ρ²,
with L1=c_F(I2/2+T M1), L2=νT||A0||_F+c_Fν U0 T²/2 and M1 from actual weighted local kinetic law in base audit (coefficient 3K6, direct L² pressure bound).

Angular orthogonality gives exact squared leading L²(S²) norm
    4π[ ||A0||_F²/3 + c_F²||W°(t)||_F²/5 ].
Thus for any fixed threshold a_*>0 define actual measurable mask
    M_a={t: ||A0||_F²/3 + c_F²||W°(t)||_F²/5 ≥ a_*²}.
Freeze R_a=min(1,a_*/(4L1),√(a_*/(4L2))) omitting zero denominators. For all t∈M_a and 0<ρ≤R_a, angular L² error ≤√(4π)a_*/2; hence angular energy ≥π a_*² times ρ². Integrating radius gives

    U(t) ≥ U_a = (π/5) a_*² R_a⁵ > 0  on M_a.

In particular works even when A0=0: on actual stress-memory mask {||W°(t)||_F ≥ w_*>0}, choose a_*=c_F w_*/√5, giving explicit U_a=w_*² R_a⁵/(200π²). No assumption W° nonzero globally or that it must return to this mask.

Energy is monotone, U′=−2νZ≤0. For earlier c=Z/U, on any prefix and arbitrary switched subset of M_a,

    ∫_{M_a∩[0,t]} ν c ds ≤ (1/2) ∫₀ᵗ 1_{U≥U_a}(−U′/U) ds
     = (1/2) [log(U0/U_a)_+−log(U(t)/U_a)_+]
     ≤ (1/2) log(U0/U_a)_+ .

Exact AC positive-part chain rule at threshold; derivative zero a.e. on equality. This handles arbitrarily many visits, including incomplete intervals, not a sum of endpoint bounds over episodes. Once U<U_a monotonicity of actual energy prevents reentry to M_a; no monotonicity of W°, r or other sources is asserted. This bound transfers to the previous fresh sufficient source-only gate n_+≤Cνc on M_a with n=G_A/A−νc(3−γ), γ=c/m, since F=G_A/A≤(C+3)νc there. No new physical debit and full J_E/A remains. Outside this intersection no conclusion on unweighted F.

Necessary condition for possible vanishing U(T−)=0 at finite T: A0=0 by base audit. W(t) is uniformly Lipschitz (||T||≤U0) and has a limit W(T−); if W°(T−)≠0, a fixed w_*>0 mask contains every sufficiently late t, forcing U≥U_a>0, contradiction. Thus U(T−)=0 entails BOTH A0=0 and W°(T−)=0. Not a universal proof U(T−)>0, and not a criterion excluding finite-time singularity with positive energy. No GA/A bound on all remaining owners, no forced anisotropy, no global regularity claim.
