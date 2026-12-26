# CORE final quartic regeneration: exact permutation law, same-history repeated renewal, near-equal receiver gain

This note uses the same primary full feedback target D=L−I_rem. No proof of D≥Φ(F+)−C, no new formal positive viscosity, no use of J_E/A beyond protected exact identity, 3/4 D3 untouched.

## Complete paired triad / zero-sum quartet history
Fourier N_k=−i P_k Σ_(p+q=k)(u_p·q)u_q, where P_k exact Leray projection. The receiving energy contraction T(k,p,q)=−Re[i(u_p·q)(u_q·conj u_k)] already eliminates P_k against divergence-free u_k. Reality, p·u_p=0 imply T(q,−p,k)=−T(k,p,q): replacing q by k in the advective factor changes it by u_p·p=0. So
    S_w=1/2 Σ_(k=p+q)(w_k−w_q)T(k,p,q).
Integral instead of sum on R³, whenever smooth. Differentiating paired triple by full equations gives
    T′=−ν(λ_k+λ_p+λ_q)T+Q_p+Q_q+Q_k,
where Q_j is EXACT replacement of slot u_j (conjugate if appropriate) by full N_j, including Leray in that inner output; no nonlinearity discarded. Each replacement sums zero-sum four-mode products (replace p by a+b, q or −k similarly); all permutations of the same four signed wavevectors are grouped by this equality. These are signed quartic, and a common constant multiplier weight cancels algebraically. There is NO general negative sign for variable receiving weight; actual explicit examples below check all terms including newly generated modes. Exact Duhamel of each paired transfer:
    T(t)=e^(−νΣλ(t−t0)) T(t0)+∫_(t0)^t e^(−νΣλ(t−s))(Q_p+Q_q+Q_k)(s) ds.
Combine with Δw(t), NOT falsely frozen Δw(s); moving normalization contributes Δw′T in temporal derivative. Receiver heat factors at fixed output time have exact difference gain
    |w(λ_k/R)−w(λ_q/R)|=R|λ_k−λ_q|/[(R+λ_k)(R+λ_q)]
for w=x/(1+x). With heat e^(−νλτ), derivative magnitude ≤e^(−νλτ)[R/(R+λ)²+ντ λ/(R+λ)]. Same owner and equal λ cancels; distinct owners keep actual signed boundary/mask motion. Absolute gain alone does not determine quartic sign or its cumulative magnitude.

## Actual independent finite same-fluid repeated quartic renewal
Exact periodic unforced 2D3C shear family as previous dossier: b(t)=e^(−9νt); C_(m,j)′=mb(C_(m,j−1)−C_(m,j+1))−ν(m²+9j²)C_(m,j), m=1,2. Real e3 passive modes i C, advector mode i b e1 at (0,3,0). All generated j modes are retained; this is true solution, not a closed Galerkin finite truncation.
Freeze ν=3/1000,b0=1:
    C_(1,−2…2)=(−3,−2,0,−2,1)
    C_(2,−2…2)=(−3,0,4,1,1)
all other initial modes zero. Signed edge F_j=2mb C_j C_(j+1) and full quartic derivative from previous dossier. For w=λ/(λ+c), quartic sum Q_w=Σ F_j′quartic (w_(j+1)−w_j), S_w′ total includes true viscous and moving weight. Define g=Z′/Z, protected excess n−νj−g=GA/A−ν(B/A+c)−g, T_w=S_w/U.

Verified 470 successive dyadic polynomial local centers, from original t=0 to .94, h=1/500, order10, active J=20. Exact full projected (here scalar shear) residual including immediately generated ±21 modes and every temporal polynomial degree through20; historical weighted ℓ¹(2^|j|) error propagated without reset. Final error E1<6.60e−13,E2<4.508e−7. See executable JavaScript checker and exact fixed-point time boxes alongside this note.

Verified actual records: on [0,.12] Z<1873.905, on [.12,.94] g>.03599, and on [.234,.244] Z>1875.64. Therefore Z is strictly increasing and exceeds ALL prior history by .234; M=Z on [.234,.94]. All w computations there use true M/U, not merely assumed c. Before .234 the diagnostic w=λ/(λ+c) is not asserted to be record multiplier.

Exact rational/dyadic bounds on three **disjoint intervals of ONE trajectory**, with low and high records strictly ordered:
- [.234,.244]: Q_w/U>.05210, (T_w)′>.01592, S_w′/U>.00785, n−νj−g>.46708, T_w>.06353.
- [.35,.45]: Q_w/U<−.04632, (T_w)′<−.05331, S_w′/U<−.06316, yet n−νj−g>.37575.
- [.65,.85]: Q_w/U>.04537, (T_w)′>.05085, S_w′/U>.04147, n−νj−g>.05869, T_w>.05177.
Thus actual same-fluid signed quartic dynamics regenerate after negative quartic phase while moving source is still positive, and protected deficit decreases on both renewal regimes and the intervening brake. The second regime is genuinely at larger records (first Z≤1900.36, latter Z≥2541.81). Integrate lower bounds conservatively: quartic normalized positive action ≥.000521 on first and ≥.009074 on second; protected deficit adverse contributions ≥.0046708 and ≥.011738 respectively; intermediate negative quartic integral at most −.004632 while adverse protected excess remains≥.037575. Thus no instantaneous mandatory quartic brake or automatic positive deficit from actual negative quartic interval. These are fixed-data finite repeated episodes, NOT an infinite sequence or global singularity.

### Checker validation details
Use exact integers with D=2^80 and outward interval rounding. b(t) directly enclosed by alternating exponential Taylor series (24 terms at t≤.94; tail<<D^-1), local order10 b polynomial true error≤128/D (each dyadic recurrence truncation <1/D; sum <64/D; remaining tail <<D^-1). For each m center polynomial in s∈[0,1] recurrence matches h times exact shear ODE with dyadic rounding. Actual residual formed as common integer numerator H V D² (H=500,V=1000), including derivative, every nonlinear convolution and viscosity, all degrees n=0..20 and j=−21..21. Weighted coefficient sum controls residual R; effect of b polynomial mismatch ≤(4m/H)(128/D) weighted polynomial norm. Exact mild stability in weighted ℓ¹ (heat contractive, shifts norm≤4) transports E_out ≤ (E_in+R+err_b)/(1−4m/H). No reset at centers; new initial center is exact dyadic sum of coefficients. Actual time box polynomial interval from signed coefficient sums plus E_out/2^|j|; tail moments through B and signed edge source/derivative use geometric ratio≤2/3 (J≥20). Integer inequalities, not floating signs, verify 17 thresholds. Exact time boxes and final errors stored for independent replay.

## Near-equal receiver layers: gain retained but quartic action need not vanish
For comparison use true shear with step p=(0,1,0) (replace 9 by1 throughout), one passive x-frequency m→∞, C0=a,C1=d, all others zero, b>0. λ0=m² and λ±1=m²+1, λ2=m²+4. Adjacent relative receiver difference →0. At d=0 the full weighted quartic source is exactly
    Q_w=4 m² b² a² [w((m²+1)/c)−w(m²/c)]
because both generated ±1 edges contribute. With θ=(a²)/(a²+b²), c/m²→θ, so limit 4 b² a² θ/(1+θ)²>0. Relative spectral gain does not by itself imply negligible full quartic action: exact differentiation of receiving amplitudes carries m². This respects the absolute |λ difference| gain, which is not small here (=1).
For d>0 fixed small, signed initial T_w=2mbad Δw1/U>0, P=2mbad, A≈2m^4(a²+d²), choose ν_m=κ/m³ with 0<κ<bad/(a²+d²) to ensure active record at large m. Complete quartic sum is
    2m²b²[(2a²−d²)Δw1+d² Δw3],
where Δw1=w(m²+1)−w(m²), Δw3=w(m²+4)−w(m²+1) with common c scaling. Limit =4b²(a²+d²)θ/(1+θ)²>0, now θ=(a²+d²)/(a²+d²+b²). Viscous and moving terms O(m^−2) (g,c′/c=O(m^−1)); S′>0 at actual record. This is a true finite-history family (strict short signs by continuity), not a fixed-data cascade. Large separated receiver bypass previously proved, hence both comparable and separated interactions must remain in actual joint ledger.

## Pressure/R³ transfer and U→0 scope
Tiny full 3D pressure-bearing Fourier perturbation of fixed periodic history preserves strict finite interval signs by smooth PDE dependence. Slow-envelope flat-core localization at fixed ν to actual R³ retains normalized finite-history diagnostics in limit (full Leray residual, previously audited); choose transition relative volume tiny and large core to make signs strict, including record comparison margin. No torus decimal claimed on R³. For instantaneous compact Fourier packet localization, quartic amplitude factor after cubic normalization is C2 C4/C3²≥1; it must not be silently treated as one (prior note).
For any actual finite-energy R³ history, fixed-ν parabolic scaling u_λ=λu(λ²t,λx) gives U→λ^-1 U,Z→λZ,c,R→λ²(c,R), S_w→λS_w,S_w′→λ³S_w′, T_w→λ²T_w. Signed normalized energy transfer action ∫T_w dt and protected excess integral ∫(n−νj−g)dt invariant, absolute dissipated kinetic energy scales λ^-1. Thus even a genuine finite pressure-bearing repeat can occur at arbitrarily small absolute U across DIFFERENT data. This does not realize same-data U→0 infinite sequence, and does not invalidate data-dependent C.

## Conclusion
The full quartet permutations and true heat memory support signed regeneration, not universal negative feedback. Same-history repeated signed quartic renewal established over a finite increasing record interval. Existing weighted clocks do not exclude an infinite same-fluid hierarchy; previous moving Duhamel cost lower bounds are summable at geometric records. Required harmonic cumulative margin remains open. No replacement open inequality claimed proved.
