# Pressure–viscosity–compression current ledger: adjacent-scale transport and enlarged microscopic closure

25 December 2026. **Closed new current-scale sectors, uniform total net-stock exposure and signed time-test balance. NOT a uniform endpoint bound or global regularity.** Continues COUPLED-RESIDUAL-HISTORY-TELESCOPE-CURRENT-LEDGER.md and the verified polarized pair stock. Do not reopen exponential memory or duplicate D3. Work on one existing smooth unforced solenoidal R³ NS trajectory, with E=||u||²/2, Z=||ω||², A2=||Δu||², E'=-νZ, ν>0. M_Z(t)=max_{s<=t} Z(s), Z0>0, Q=M_Z/Z0>=1 and L=log Q. Zero datum trivial. All constants for proved bounds can depend on fixed initial smooth norms, ν, fixed radii and a finite time upper bound T, but not mesh, record count, pair memory size or number of shells. Retain the previous exact history telescope and S_net>=Y=∫|u|³/3, and one critical D3. Prior proved kinetic/weighted budgets ∫Z<=E0/ν, ∫A2/M_Z²<=P0 and S_speed(T)=∫||u||∞<=C_T(1+L(T)); pointwise smoothing bounds G_m=||∇^m u||∞<=C_m Q^(m+1), m=0,1,2,3 were proved on the existing trajectory, not assumed up to singularity.

## 1. Exact radial scale continuity, compression acceleration, and neighboring-scale exchange

Keep y=x−x', X=(x+x')/2, rho=|y|, n=y/rho, d=U−V, q=n·d, m=(U+V)/2, w=(|U|+|V|)/2, H=δh, h(u)=|u|u, J=H·d>=0, D=∂t+m·∇X+d·∇y. The actual pair divergence ∇X·m=∇y·d=0. Let acceleration A_u=−∇p+νΔu from the same fluid, F=δA_u, Q_h(u)=∑D²h(u)[∂i u,∂i u] as before. In the actual material equations
D d=F, D H=δ(Dh(u)A_u),
D J=P_J+νΔ_X J−ν V_J,
P_J=−[δ(Dh(u)∇p)·d+H·δ∇p],
V_J=2∑∂Xi H·∂Xi d+δQ_h·d.
This follows from Δ_X d=δΔu, Δ_X H=δΔh and the product rule. No pressure sign is inferred. V_J has mixed signs; these are the actual joint speed-gradient and curvature contributions. Regularize h at zero as already proved; endpoint increments make the pair formulas finite on smooth strips.

Let j(rho,t)=∫_{S²}∫_X J dX dσ, f(rho,t)=∫_{S²}∫_X qJ dX dσ; let p_J,b_J be the analogous angular/spatial integrals of P_J,V_J. Integrate the exact divergence law first over X (common Laplacian vanishes) and then angularly (tangential flux has zero total). We obtain
**∂t(rho² j)+∂rho(rho² f)=rho²(p_J−ν b_J).**
The flux f is SIGNED, with compression q<0 transporting J toward smaller separation and expansion toward larger; no claim of one-way cascade. This is a relative-distance scale transfer, not by itself a Fourier shell transfer. For arbitrary moving radii a(t)<b(t) the exact balance for ∫_a^b rho² j is the difference of radial fluxes −[rho² f]_a^b plus ∫_a^b rho²(p_J−νb_J) and the true terms b' b² j_b−a' a² j_a. Adjacent interfaces cancel exactly, including their moving boundary terms, before a summation or inequality. This is the actual joint radial budget of pressure, mixed viscosity and compression feeding. It does not impose that each shell separately loses energy. In the current isotropic kernel χ rho^-3, integration against χ/rho³ yields precisely the isotropic cutoff term and coefficient −3χ f/rho², the signed current-separation contribution after the true history telescope (with its existing constant); it is not an independent extra source.

The underlying local compression dynamics is also explicit. v=q/rho, d_perp=d−qn, then
D rho=q, D n=d_perp/rho, D q=|d_perp|²/rho+n·F,
**D v+v²=|d_perp|²/rho²+n·F/rho.**
For b=(-v)_+, on v<0,
D b=b²−|d_perp|²/rho²−n·F/rho.
In particular
D(J b²/2)=(b²/2)D J +J b³−J b |d_perp|²/rho²−J b (n·F)/rho
on compression, interpreted a.e. with the chain rule at v=0. This links the compression action and the exact pressure/viscosity acceleration with its angular correction and directly retains the signed production D J. Together with the previously proved material C,B equations (mean/difference of endpoint velocity gradients) this is the coupled strain/pressure/relative-gradient/scale-flux evolution, not a local monotonicity model. The b³ term is not dismissed; this identity is structural, not a bound for unweighted J b².

## 2. New actual uniform closure for the enlarged current microscopic region rho <= O(Q^-2)

After the exact history telescope, the uncovered force uses the CURRENT kernel K0=rho^-3(3nn^T+κI), κ=1/4, no M_pair or ∇M_pair. Retain the previous full unweighted ψ history-source sector and ultra-microscopic current sector (theta_old supported R_j<=16R_*, R_*=r0 Q^-7/2) with their established estimates. Enlarge the current shell-only selector to theta_new=theta(R_j/R_new), R_new=r0 Q^-2, with same nonincreasing smooth theta equal 1 up to 8, zero beyond 16, so theta_new>=theta_old. On the additional weight a_j=theta_new−theta_old>0, R_j>8R_* and hence original ψ=0 on the annulus. There is NO remaining history mask derivative. The new partition is disjoint from the previously controlled source and from the exterior. No time derivatives of these selectors are used in force inequalities, since only source integrands are partitioned; if separately differentiating stock components their cutoff terms cancel exactly in the master balance.

On this enlarged region we can close the full actual current residual using only the already known pointwise smoothing at existing times and original energy. Fourier Plancherel of Poisson pressure gives
||∇²p||₂<=C||tr((∇u)²)||₂<=C G1 sqrt Z,
||∇p||₂<=G0 sqrt Z.
The increment inequality ||δf||₂<=rho||∇f||₂ and ||d||∞<=rho G1 imply
∫_X [w |d| |δ∇p|+ |d|² |∇p(V)|] <= C rho² G0 G1 Z.
This already combines the joint endpoint pressure force of the current stock after exact cubic pressure cancellation; use ||Dh(U)−Dh(V)||<=C|d|, |H|<=2w|d|. Multiply by K0<=C rho^-3 I and integrate radii <=C R_new. The result is <=C G0 G1 R_new² Z<=C Z (since G0<=C Q, G1<=C Q²). Hence the **actual current pressure contribution on the enlarged microscopic region** is absolutely integrable from E0, independent of global records. The same calculation actually extends this pressure bound to R_p=r0 Q^-3/2. For the simultaneous compression/separation term −c(1+κ)qJ/rho^4 and annular radial cutoff drift, use |q|<=rho G1, J<=2w|d|², ∫|d|²<=rho² Z. Their combined absolute bound is likewise C G0 G1 R_p² Z<=C Z. Include each only on previously unallocated regions; the fixed outer cutoff estimate from prior note stays intact. The proof does not assume G1 universally bounded and does not reopen the history sector.

Most importantly preserve rather than spend the exact current viscosity square. In the added microscopic region the weight a_j chi_j is independent of X, and K0 has no X derivative. Same notation as previous current square:
P_h=(Dh(U)+Dh(V))/2, C_h=Dh(U)−Dh(V), S0h=sym(K0 P_h)>=wK0/2,
d_i=∂Xi d,m_i=∂Xi m,b_i=K0 C_h m_i,z_i=d_i+S0h^-1 b_i/2.
Exact G0i=2 d_i^TK0 H_i=2 z_i^T S0h z_i−(1/2)b_i^T S0h^-1 b_i, and retain δQ_h^T K0d. Because K0~rho^-3 I, ||C_h||<=C|d|, |d|²/w<=2|d| and curvature norm at most C (|∇U|²+|∇V|²), the ENTIRE signed residual after this square has upper bound density
Cν rho^-3 |d| (|∇U|²+|∇V|²).
No assumption on relative endpoint speeds or sign of curvature. Integrate using |d|<=rho G1, shift invariance, and ∫_0^(C R_new) d rho=O(R_new). Result <=Cν G1 R_new Z<=Cν Z. Thus the remainder of the simultaneous viscosity term is uniformly integrable from original energy, while its negative square stays unspent on the left. No D3 debit used on this added region. The previous weak current viscosity estimate remains valid outside it. On a_j=theta_new−theta_old there is no memory- or mask-gradient contribution, as checked above. This is a substantially enlarged **actual unweighted current-force and compression-sector closure**, at radius proportional Q^-2 instead of Q^-7/2. We have not proved the full intermediate-scale sector beyond this radius or imposed that all physical sources occupy it. On the additional radii <=R_p only pressure + compression/cutoff are bounded by this estimate; the viscosity square/residual there remain in the exact ledger unless another previously proved estimate applies.

## 3. Uniform full current-pair exposure, rather than a logarithmic loss

A stronger unconditioned bound on the instantaneous radial density follows directly from finite energy, not an assumed uniform velocity. At every fixed displacement,
∫_X J <= 2∫ w|d|² <= C||u||3||d||3²
 <= C E^(1/4) Z^(3/4) min(sqrt E,rho sqrt Z)
 <= C E^(1/2) rho^(1/2) Z.
Use Sobolev ∥u∥6<=C sqrt Z, GN ∥u∥3<=C E^1/4 Z^1/4, ∥d∥3²<=∥d∥2∥d∥6, ∥d∥2<=min(2sqrt(2E),rho sqrt Z), ∥d∥6<=C sqrt Z. Last inequality bounds min by the geometric mean. This applies to arbitrary angular directions; no pointwise estimate of u∞ in this step. Hence for current polarized stock F0 (or isotropic current I_R of the previous audit),
**∫_0^T F0(t) dt <=C R0^(1/2) E0^(3/2)/ν**, uniform through any number of record events; angular integration and ∫_0^R rho^-1/2 d rho finite. This is stronger than merely controlling its log growth in time. Likewise ∫_0^T Y<=C E0^(3/4) T^(1/4)(E0/ν)^(3/4). These are time-exposure bounds, NOT endpoint bounds.

The retained ψ history component of the net stock also has uniformly finite exposure using the already proved power-memory action (no reopening of the open memory). On each strong beta>=1 shell, M/ell_j²<=C b_fj², ψ positive implies ell_j²R_j<=2R_*. Thus ∫ψ chi_j Bp J<=C G0 G1² R_* R_j t E0/ν. Sum R_j<=C R_* gives C G0 G1² R_*² t E0/ν <=C t E0/ν by the known smoothing bounds. On beta<1 simply use the current-radius exposure bound above. Altogether
**∫_0^T S_net(t) dt <= C_T**, uniform in all scale/record counts, memory magnitude and max enstrophy. This does not imply sup S_net finite; measure of times with S_net>K <=C_T/K, so arbitrarily high narrow peaks have not been excluded.

## 4. Couple the same increasing spectral pass to actual compression, with no second dissipation debit

Prior current force theorem used k_j=k0 (R0/R_j)^(1/6) for the low spectral cutoff of actual acceleration. Keep it exactly. At each annular shell split u=u_low,j+u_high,j with that cutoff, q=q_low+q_high (instantaneous velocity increments at the same actual positions; no modifying trajectory). Fourier Bernstein gives ∥∇u_low∥∞<=C sqrt(E0) k_j^(5/2). Thus |q_low|<=C rho sqrt(E0) k_j^(5/2). After the exact radial flux identity and full memory telescope, the ACTUAL low-frequency component of the current separation source has absolute annular integral
<=C sqrt(E0) k_j^(5/2)∫_{rho in shell} rho^-3 J dy dX
<=C E0 k_j^(5/2) R_j^(1/2) Z.
The power is R_j^(1/2−5/12)=R_j^(1/12), summable across arbitrarily fine shells. Hence the low-frequency compression **on the SAME increasing cutoff as the low acceleration of the coupled previous bound** is uniformly integrable from energy, with no D3 allocation. This is not a statement that all strong compression is low frequency. As before the actual joint low-acceleration estimate and this low radial-transfer estimate are an alternative to splitting low viscosity and claiming the full square again; in the preferred ledger retain the full current viscosity square and use the previously proved low PRESSURE part plus the present low compression contribution. If the total q source was already absorbed by the earlier weak-contraction mask, apply the new estimate only to its still uncovered complement; no duplicate estimate of that sector, no disjoint-history sum. All remaining signs intact. High q in the open region may be compressive or expansive; do not assume future turnover.

## 5. Unified signed consequence and exact remaining terms, continuation

Keep the original S_net=Y+F0+Fhist,ψ>=Y and the exact nonnegative history transfer I_transfer>=0, which is an interface bookkeeping sign not physical dissipation. Use the same single D3=D_g+D_c; on the exterior the previously proved weak viscosity and weak contraction allocations consume at most D_c/4+D_g/4, and the newly enlarged current-region force/cubic/mixed-remainder bounds above consume zero new D3. Their negative square is retained once in Q_retained (previous and new current square parts, disjoint allocations). The known far pressure and signed outer drift/outer separation terms have at worst C_R Y, with C_R fixed, and ∫Y uniformly finite as just proved. Initial / previous signed correlation terms are retained exactly and do not give an additional negative dissipation.

After exact partition and all proved estimates,
**S_net' + (3/4)D3 + Q_retained + I_transfer <= C_0 S_net + C_closed(t) + R_new(t),**
where prefix ∫ C_closed<=C_T, uniform until a hypothetical finite T_* on these proved sectors. Since ∫_0^T S_net<=C_T, the displayed C_0 S_net as a source is now itself uniformly cumulatively bounded without a Gronwall assumption. All this preserves the one ¾D3 reserve and exact prior history telescope. The actual uncovered R_new is the signed SUM of:
- high-current pressure force above k_j outside the newly covered radii, with full actual pressure kernel / velocity Jacobian;
- the signed current mixed-viscosity and curvature residue outside the enlarged microscopic bound and previously controlled weak velocity-difference envelope;
- high-frequency part of the strong current compression/separation flux outside the enlarged pressure+compression radii, fixed-far sector and earlier weak contraction bound.
There is no exponential memory variable, inherited memory gradient or open record charge in this endpoint-corrected formulation. No statement about the sign of the SUM is proved; signs not converted into assumptions. The radial scale continuity in section 1 is its exact physical origin, with all fluxes neighboring shells canceling at their common boundaries. The remaining sector cannot be inferred finite from the finite time-exposure alone.

For a separate exact distribution audit, before weak absorption write the exact net identity S_net'+D3+I_transfer=W_far+C_ψ+R_current, where C_ψ is the originally bounded signed source allocated on ψ and R_current contains the exact signed remaining current pressure, viscosity, cutoff and separation. For any compact smooth scalar time test eta, the new unconditional exposure gives
|∫ eta (R_current−D3−I_transfer)|<= C_T (||eta'||∞+||eta||∞),
by integration by parts of S_net and the uniform W_far, C_ψ time integrals. This is a **joint cumulative signed bound in time-test form**, not a uniform endpoint bound of positive source. In particular one may not remove the D3 term in this identity and also spend it on the left. Taking eta tending to an indicator of a vanishingly short episode has an uncontrolled derivative; arbitrarily short strong episodes are not eliminated by this estimate. It is not a replacement of the actual open source by a presumed time-regularity lemma.

If the actual R_new in the preferred inequality were uniformly cumulatively bounded above on every prefix t<T_* (not established), integration with the already finite S_net exposure would immediately yield uniform S_net AND ∫D3. Then g Sobolev gives ∫||u||9³<=C/ν∫D3; full enstrophy inequality Z'+ν A2<=Cν^-2||u||9³ Z gives uniform H¹ and standard local continuation. This is the prior rigorous conditional criterion, now without a need for Gronwall on C_0 S_net. Uniformity of ALL PROVED constants as t approaches finite T_* is checked above; the missing R_new has not been bounded. No global proof or proclamation. 

Companion JS: 512 exact rational checks of radial compression material identity and signed moving-interface telescoping, 128 exact shell-exponent partial sum checks. They test algebra; continuum estimates are the arguments above.
