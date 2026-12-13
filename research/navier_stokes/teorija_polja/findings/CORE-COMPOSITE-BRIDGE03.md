# CORE-COMPOSITE-BRIDGE03 — critical balance, complementary signed bounds and RAW reserve
13.12.2026. Research only; R³ OPEN. Sources: [CLOCK05](CORE-MEMORY-CLOCK05.md), [RAW-ANGULAR34](RAW-ANGULAR34.md), [RAW-RESTART37](RAW-RESTART37.md). No proof admission. Earlier chat pilot numbers are not independently archived here and are not accepted as evidence.

## 1. Exact bridge and bookkeeping
For smooth unforced solenoidal NS on R³ (unitary Fourier) or T³ (normalized Fourier sums), E=||u||²/2, Z=||curl u||²/2, A=||u||_{Hdot^1/2}²/2, B=||u||_{Hdot^3/2}²/2, N=-P_Leray div(u tensor u). E'=-2νZ, A'=Pcrit-2νB, Pcrit=Re <|D|u,N>. Set H_K=||P_{>=K}curl u||²/2, P=Re<curl u,curl N>, P_K=high-high-high stretching and J_K=Re< P_{>=K}curl u,curl N>-P_K. Then
A=∫_0^∞ (Z-H_K) dK/K²,
Pcrit=∫_0^∞ (P-P_K-J_K) dK/K².
Tonelli for energy; absolute integrability of work on sufficiently smooth finite-energy prefixes follows from ∫ |k| |uhat||Nhat|. No zero-mode contribution. Viscosity integrates to 2νB exactly.

CLOCK05 gives J4=<ζ,f>, Mm=∫|ζhat||Fhat|, Mj=∫|ζhat||Fhat+fhat|. In addition to its upper bound, a valid lower bound is L_K=max(J4-Mm,-Mj,-B5) when B5 is valid (or omit -B5). Thus P-P_K-J_K <= P-P_K-L_K. Never substitute the upper bound for the lower bound. Keep the high/low complement sign and the physical viscous budget.

## 2. Low-cut estimate on R³
|Nhat(k)| <= (2π)^(-3/2)|k| ||u||² by Cauchy-Schwarz, projection contraction and stress convolution. Hence |P-P_K-J_K| <= (2E)^(3/2)(2π)^(-3/2)(4π K^9/9)^(1/2) = 2 E^(3/2) K^(9/2)/(3π). Integration for 0<K<L gives |Pcrit_low| <= 4 E^(3/2) L^(7/2)/(21π). On T³ replace the integral of |k|^6 by the actual lattice sum, not the R³ constant. In particular Pcrit_low = Σ_{0<r<L} (r-r²/L) Re(conj(uhat)·Nhat). A valid T³ bound is 2E sqrt(2E Σ_{0<r<L} [r(r-r²/L)]²). The complementary Pcrit_high = Σ r²/max(L,r) Re(conj(uhat)·Nhat) is still open a priori. Low-cut estimate alone is not a closure.

## 3. RAW branch
V_K=W_K-U_K/16, W_K=clip((r²/K²-1)/3), U_K=W_(K/2). X_K=<u,V_K u>/2, λ_K=19νK²/8, R_K=<u,(r²-19K²/16)V_K u>≥0. Exact X_K'+λ_K X_K=J_a+J_b-νR_K, with a=P_<Q u, b=u-a, Q≤K/4, J_b=<V_K b,N(b)>, J_a=<V_K u,N(u)>-J_b. For H=18K/5, h=P_>=H b, z=P_[H-2K,H)b, c=P_<H b, S=sym∇[(15/16-V_K)b], D=νR_(h+z)+<h,Sh>+2<h,Sz>. Exact X_K'+λ_K X_K=J_a+J_c-νR_<H-2K-D. Only discard D when D≥0 has been established; a positive sampled D is not a PSD operator certificate. Keep all other terms.

Direct integration of W over dK gives (2/3)r and over K²dK gives r³/9; U gives (4/3)r and (8/9)r³. Thus ∫X_K dK=(7/12)A and ∫λ_K X_K dK=(19ν/144)B. After multiplication by 12/7, allocated baseline is 19νB/84 and remaining reserve 149νB/84. Exact S=Pcrit-(149ν/84)B; any usable upper envelope must retain the uncaptured signed RAW terms and the bad-PSD intervals. Do not mix the separate CLOCK enstrophy reserve with the RAW energy reserve. Do not integrate a lower bound for J_K over all K without checking integrability near zero; use exact low complement or split at positive L.

## 4. Energy clock, continuation target
BE≥ZA, BE²≥A³ (positive Fourier moment inequalities). With p=19/168 and E>0,
A'+(19ν/84)(Z/E)A≤S,
A(t)≤(E(t)/E(0))^p A(0)+∫_0^t (E(t)/E(s))^p S(s) ds.
If ∫_0^t S/A is uniformly bounded above on smooth prefixes, the corresponding log estimate yields uniform A; sufficient but not proved: S_+≤C Z A with C depending only on allowed initial norms, ν and possibly fixed finite horizon, or an integrable density with respect to Z dt. On R³ uniform A implies uniform L³ and the known endpoint regularity criterion; no general such estimate proved. Zero state handled separately.

## 5. CORE work order
Run matched spatial/time refinements and reversed phase / higher-viscosity controls. Test exact all-cut integral via finite modal sums, complementary lower/upper bounds, raw signed block decomposition and nonnegative residual multiplier at fixed cuts, energy clock quadrature, sampled negative margins; record actual vs upper source and prefix defects. No numerical sampled result is a continuous interval proof. Extend only after checking residual/high-mode resolution and then test continuous reference from RESTART37. Preserve negative controls, do not claim native SAT theorem admission or R³ extrapolation.
