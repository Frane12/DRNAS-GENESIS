# CORE: actual repeated high receiver regeneration by one fixed slow pump, full finite-energy R³

**DOKAZANO, scoped:** one actual unforced NS history can repeatedly regenerate the *same* receiving Fourier band and multiple high bands of slowly increasing receiver index, fed by one low-frequency shear pump. For every finite number of prescribed regrowth/decline windows and every finite even-spaced set of high receiver indices, these windows can be made simultaneous in those receivers on a single smooth finite-energy R³ solution whose total enstrophy strictly grows and χ>1 on the whole selected horizon. There is no independent packet reset, imposed forcing, or prescribed full pressure. This does not construct an infinite fixed-datum history and does not contradict cumulative bounds on the already controlled low-pump sector.

## 1. Exact full periodic NS shear with nonlinear receiving dynamics

Use (2π)^3 and physical viscosity ν>0. Let amplitude M_amp>0, fast time σ=M_amp t, effective viscosity ε=ν/M_amp. The normalized periodic field V=(U(y,σ),0,W(x,y,σ)) is independent of z and satisfies the full incompressible NS equations with exact pressure constant, because div[(V·∇)V]=∂z(U∂xW)=0. Its exact equations are
`U=a e^{-εσ} sin y,quad ∂σW+U∂xW=εΔ_{xy}W,quad W(x,y,0)=a cos x`
where a∈[0,1] is a real parameter for localization. This retains a genuine nonlinear transport term U∂xW; it is not the independent evolution of receiving modes. Write W=Re(e^{ix} b(y,σ)), then
`b_σ+i a e^{-εσ} sin y, b=ε(b_yy−b),quad b(0)=a.`
All complex Fourier coefficients b_n are real in the chosen phase convention and satisfy exactly
`b_n′=−(a e^{-εσ}/2)(b_{n−1}−b_{n+1})−ε(1+n²)b_n,quad b_n(0)=a 1_{n=0}.`
Only adjacent receiver modes exchange, with slow pump wavevectors (0,±1,0). The complete adjacent transfers sum to zero in ∑|b_n|² by telescoping the skew-symmetric real coupling; viscosity dissipates `2ε∑(1+n²)|b_n|²`. A fixed receiver (1,n,0) obtains signed nonlinear source from its neighbors, including phases; all neighbors evolve simultaneously, not externally imposed or independently reset. Duhamel for each n uses heat factor exp[−ε(1+n²)(σ−s)] and exactly that adjacent source.

At ε=0, explicit solution is b=a exp(−iaσ sin y), so for a=1,
`b_n=(-1)^n J_n(σ)`
where J_n is the Bessel integral. For any fixed nonnegative integer n, stationary phase applied to its integral gives
`J_n(σ)=√(2/(πσ)) cos(σ−nπ/2−π/4)+O(σ^-3/2),`
with differentiated expansion and corresponding derivative of squared amplitude
`(J_n²)'=−2/(πσ) sin(2σ−nπ−π/2)+O(σ^-2).`
For finite collection n,n+2,...,n+2q the leading squared-amplitude derivative has the same phase. By taking σ sufficiently large and selecting neighborhoods of the positive and negative extrema of the sine factor, obtain any finite number of disjoint strict positive/negative receiver-energy-derivative windows on that one solution, simultaneously for all selected receivers. Neighboring even-spaced receivers can share the intermediate odd receiver as a true additional overlap. The receiver |(1,n,0)| is large relative to fixed pump 1 when n large. The receiving index can stay fixed or increase by 2 through a finite set. This statement needs only finite prescribed windows with positive margins; neither amplitudes nor intervals claimed uniform in n or number.

For chosen finite σ horizon S, actual ε>0 solutions are close to explicit ε=0 in C^m (also σ derivatives) uniformly a∈[0,1]. Proof: inviscid explicit smooth b^a substituted into the viscous linear equation has residual O(ε) in all fixed Sobolev norms on [0,S], from diffusion and e^{-εσ}−1; the linear energy estimate and Gronwall with bounded coefficient derivatives give error O(ε). Parameter derivatives satisfy differentiated linear equations with uniform smooth coefficients, so the family is smooth with uniform finite-ε bounds. Thus all selected receiver derivative signs persist for sufficiently small ε=ν/M_amp. The signed nonlinear injection to receiver also has both signs on these windows: energy derivative differs from injection only by explicit viscosity −2ε(1+n²)|b_n|², uniformly small as ε→0 with finite n set. No inviscid theorem is claimed for arbitrary fixed ν; choosing M_amp large gives actual ν>0.

## 2. Positive total growth on the same history

At ε=0, normalized periodic energy and enstrophy per volume for parameter a are
`Ũ^a=a²,quad Z̃^a=a²+a^4 σ²/4,quad ∂σ Z̃^a=a^4 σ/2.`
Direct verification: ω=(∂yW,−∂xW,−∂yU), so normalized vorticity modal integrals give those expressions. For a=1, on [σ0,S] with σ0>0, ∂σZ̃>0. Actual small ε solutions preserve positivity on this compact interval and P−ε Ã>0. With physical u=M_amp V(x,M_amp t), U,Z scale M_amp², Y scales M_amp³, so χ=UY/(ν Z²) grows proportionally M_amp/ν with strictly positive lower coefficient there. This is positive *total enstrophy growth*, not automatically a running global record after arbitrary previous time. For this particular periodic family inviscid growth from σ=0 is monotone, but viscous initial transient and localizations make a running-record claim unnecessary; we only claim proved Z′>0 on selected interval.

## 3. Rigorous full R³ localization of entire finite history

For the parameterized periodic solution family V^a(x,σ), mean zero for all a, let A_per^a be its periodic Coulomb vector potential satisfying curl A_per^a=V^a, zero Fourier mean, smooth in a,σ including a=0 where A_per^0=0. Choose smooth compact nonnegative envelope a(X)≤1 equal 1 on unit ball, vanishing outside (1+h) ball with h>0 later sufficiently small. Put
`W_R(x,σ)=curl_x [ A_per^{a(x/R)}(x,σ) ].`
This is exactly divergence-free, smooth compact for each σ, and agrees exactly with V^1 on its large plateau. Leading field V^{a(x/R)} plus correction O(R^-1), uniformly with any fixed finite spatial and time derivatives. Because each constant-a member solves full normalized NS with exact pressure constant, the actual unprojected residual
`r_R=∂σW_R+(W_R·∇)W_R−εΔW_R`
is O(R^-1) in W^{m,∞} for fixed m, uniformly on chosen finite horizon, compact support volume O(R³). Hence ||r_R||_{W^{m,p}}=O(R^{3/p−1}) for 1<p<∞; in particular tends zero for p>3, and H^m norm O(R^{1/2}). No claim constants uniform in h,ε,S; choose them first, then R.

Let actual unforced full R³ NS v_R start from W_R(0). For e=v_R−W_R the projected mild difference equation has forcing −P_Leray r_R and nonlinear tensor difference e⊗W_R+W_R⊗e+e⊗e. For fixed ε>0:
`||e^{εtΔ}P_Leray div||_{L∞→L∞}≤C(εt)^-1/2,quad
||e^{εtΔ}P_Leray||_{L^p→L∞}≤C_p(εt)^-3/(2p).`
The first follows from heat derivative kernel and representation of projected derivative as heat derivative plus integral from εt to ∞ of third heat derivatives (L¹ time integrable). The second uses bounded Leray in finite Lp and the Gaussian heat kernel; neither uses L∞ boundedness of bare Leray. Commuting finite derivatives and using product estimates gives W^{m,∞} mild bounds. On a sufficiently short interval of length d depending only on ε and uniform W_R norms, bootstrap small error: residual contributes O(R^{3/p−1}) d^{1−3/(2p)}, nonlinear error coefficient ≤C d^1/2 (uniform approximate norm + bootstrap error). Choose d fixed small to absorb. Iterate finitely to chosen S. Thus e→0 in W^{m,∞} uniformly [0,S]. Standard local strong existence and continuation via bounded ∇v_R∞ (or bounded H^m on each step below) ensure actual solution exists through S; no assumption of arbitrary-data global regularity. Alternatively integrate H^m error equation directly with the established small sup derivative norms, yielding
`sup_[0,S] ||e||_{H^m}=O(R^{1/2})`
by energy estimate/Gronwall, forcing O(R^{1/2}) in H^{m−1} absorbed via viscosity, uniform approximate W^{m+1,∞} coefficients and e W^{m,∞} small. This also supplies strong continuation. The projected PDE difference gives e_σ=O(R^{1/2}) in H^{m−2} (choose m≥4). All fields remain actual finite-energy, with pressure determined by the full Poisson relation; residual is an approximation estimate only, not an external forcing on v_R.

The leading periodic modulation has integrated observables divided by R³ converging to ∫dX times the corresponding normalized periodic mean of V^{a(X)}. Proof by Fourier expansion or Riemann-Lebesgue for smooth envelope-dependent finite periodic products, with derivatives and amplitude corrections O(R^-1); error terms from v_R−W_R vanish after volume division by H^m bound O(R^1/2) versus approximate norms O(R^3/2), and uniform sup bounds for higher-degree products. Thus actual total Z and Z′ divided by R³ converge to integrals of periodic profiles and their derivatives. At ε=0 that derivative is `(σ/2)∫a(X)^4 dX>0` for σ≥σ0. For finite sufficiently small ε and large finite R strict total growth persists, with physical u_R=M_amp v_R(x,M_amp t), χ>1 as above (common volume factors cancel).

## 4. Actual GLOBAL Fourier receiver windows on R³, not local proxy

For each integer receiving vector m=(1,n,0), use fixed ball B_m={ξ:|ξ−m|<1/4}, and if real energy including conjugate, union B_m∪B_{−m}. Let Q_m denote its Fourier projection; these are fixed physical receiver neighborhoods, not moving masks. Leading modulated periodic field has expansion Σ_{ℓ∈Z³} V_ℓ(a(x/R),σ)e^{iℓ·x}. Smoothness uniformly in compact parameter/time range gives absolutely summable coefficient norms with needed derivatives; truncate this expansion to finite set for proof, take remainder uniformly small in normalized L². For each fixed ℓ, Fourier modulation centers the coefficient packet at ℓ with width 1/R. Plancherel and scaling yield
`R^-3||Q_m W_R||²→∫|V_m(a(X),σ)|² dX,`
and similarly receiver enstrophy (multiplier |ξ|² tends |m|² on rescaled packet), both time derivatives (use same modulation expansion for σ derivatives), and higher moments. Other ℓ give vanishing normalized contributions because fixed balls disjoint, no missing triads in actual solution. The actual error e and e_σ relative L² vanish, so these receiver expressions hold for v_R as well. This is real global Fourier band energy, not windowed spatial sampling.

For chosen finite even-spaced n set and sign windows from §1, plateau a=1 contribution is fixed volume times modal derivative with strictly nonzero margins. Choose envelope transition volume h small enough that the bounded derivatives on 0≤a≤1 cannot offset any finite selected margin. Then choose ε sufficiently small and R sufficiently large. Thus actual band-energy and band-enstrophy derivatives have the prescribed alternating signs on the genuine full R³ solution. The actual nonlinear band injection, from the exact projected NS band energy identity, differs from these derivatives by explicit positive viscosity damping, small in normalized ε units as selected. Thus positive and negative signed nonlinear transfers both survive. Multiple high receivers can repeatedly increase simultaneously, fed by one original slow pump in the leading exact periodic dynamic; localization perturbation only arbitrarily small, not hidden additional mode forcing. There is no independence between the receiver windows or reset of history.

One may normalize initial total U to any prescribed U*>0 by exact full NS scaling λ=U/U*, but this then scales all frequencies by λ, including the pump; relative high/pump ratios and all signs are unchanged. The fixed absolute pump frequency construction above instead varies initial energy across different A,R,N, which is essential to respect finite-data cumulative bounds.

## 5. Exact cumulative fixed- and slow-frequency bounds: why finite regeneration is not infinite singular feeding

For a smooth finite-energy R³ NS history with unitary Fourier convention, Nhat(k)=−i(2π)^−3/2 |k| Π_k ∫e^(−ikx)(u·n)u dx, n=k/|k|. Pointwise |Π_k u| |u·n|≤|u|²/2, so
`|Nhat(k,t)|≤c_F |k| U(t), quad c_F=(2π)^−3/2/2.`
Fourier Duhamel for each a.e. k gives, over any finite interval [τ,T),
`∫ν|k|²|û(k,t)|dt ≤ |û(k,τ)|+∫|Nhat(k,t)|dt,`
and therefore total variation
`∫|∂tû(k,t)|dt ≤ |û(k,τ)|+2∫|Nhat(k,t)|dt.`
This follows by integrating the heat kernel convolution, no absolute divisions by mode amplitude; it holds on any smooth prefix with bounds uniform in endpoint T below a possible finite singular time. For fixed receiving ball |k|≤K,
`||∫|∂tû|dt||_{L²(ball)} ≤ √U(τ)+2c_F√(4π/5) K^{5/2} ∫U dt.`
Thus all overlapping amplitude/phase variation counted together, with no cycle reset. At nonzero amplitude, weighted phase/orientation action |û| |∂t(û/|û|)| ≤ |∂tû| (real complex inner product); at zero, no angular division required and use the variation statement directly. This bound does NOT bound unweighted phase at arbitrarily small amplitude or force a finite number of tiny reversals.

For fixed ball high derivatives also `∫||∇²ω_{≤K}||² dt ≤K⁴∫Z dt`, paid by ordinary energy clock. For moving K(t), endogenous receiving variation satisfies
`∫||P_{≤K(t)}∂t u||₂dt ≤ν∫K(t)²√U dt + c_F√(4π/5)∫K(t)^{5/2} U dt,`
where projected **time derivative**, not derivative of moving projection, is meant. Both finite e.g. if K(t)≤C(T−t)^−α with α<2/5 and finite U0. Moving-boundary jumps are separate and do not become actual modal regeneration merely by moving threshold. Likewise the derivative bound on receiver P term at true record Z=M is
`|<L u_{≤K},N_{≤K}>|/M ≤ c_F√(4π/5) U0^{3/2} K^(9/2)/M.`
For K(M)≤C M^(4/9), this ≤C Z on actual record (positive lower record M0 if small values matter), so cumulative relative signed receiver contribution finite by existing energy clock. This is a fixed/slow receiving-scale obstruction, not all higher scales.

For the slow *pump*, expand full enstrophy stretching P=∫ω·Sω into low/high components of u relative fixed K0. Each of the seven terms with at least one low factor is bounded by C K0^(5/2)√U Z, since low vorticity/strain L∞≤C K0^(5/2)√U by Fourier Cauchy and other two factors L² bounded by √Z. Thus relative log enstrophy production from those complete triads is already time integrable for fixed K0 on finite horizon, without re-spending dissipation. This does not bound positive unsigned shell-by-shell flux with arbitrary number of cutoffs or the full density-weighted Fisher centered source. It is the exact limitation relevant to a fixed low pump.

In the particular true shear model the pump strain action ∫_0^∞ a M_amp e^(-νt)dt=a M_amp/ν is finite for fixed datum; each nonzero receiving band obeys the actual neighboring Duhamel and diffusion law above. The finite N arbitrary construction requires larger M_amp/ν and possibly longer fast-time horizon S; it does not produce infinite repeated large-amplitude reactivation under one fixed pump budget. High receiver modes can and do regenerate at same/comparable scales and overlap, but total signed exchange cancels across all receivers in the exact model and fixed slow-pump contribution to total enstrophy remains controlled.

## Verdict

Full spatial/temporal compatibility of arbitrarily many **finite** repeated high-frequency feeding windows by one already-slow pump is established by actual NS dynamics, with overlapping active receivers and positive total enstrophy growth. It disproves an interpretation that such repeated feeding itself is kinematically impossible or must stop after a fixed number of episodes. It does NOT prove infinitely many regeneration windows in one fixed smooth initial field, nor the cumulative budget needed for global regularity. The absolute fixed/slow-frequency variation bounds explain why a fixed finite pump cannot by itself yield a divergent bounded-frequency action. Remaining unrestricted high-frequency/phase renewal, actual record deficit and full centered density-weighted terms are open. J_E/A and ¾D3 have not been additionally spent.
