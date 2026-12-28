# CORE: finite-clock compatibility with persistent coherent intermediate lag

28 Dec 2026. **Independent exact audit and synthetic scalar/Gram countermodel.** It does not construct an NS solution, nor a counterexample to global regularity. It identifies exactly why known scalar clocks and even the strengthened inverse-square stage gate cannot force a weak subsequence. No J_E/A or 3/4 D3 debit.

## 1. Audit of ce39dab1919bf8d7e3df115919460fc3bf3c71ab

On every hypothetical infinite first-passage sequence, A_clock,j→0 and Eclock,j→0 by their summed finiteness. The actual E_g=F+O+C and norm lower κ√M give ||F||/√M≥κ−C√A_clock,j−C Eclock,j. Since the absolute near-strip integral is ≤8L_g A_clock,j, the signed intermediate-lag Gram on each complete stage has liminf≥κ² for any fixed L_g or any L_g,j with L_g,j A_clock,j→0. This is correct for the *signed* complement: the near contribution is subtracted with its actual sign and bounded by its absolute value; no replacement by its positive part.

For μ=(G)_+/M and scaled lag x=Mλ|s−r|, μ{x≤l}≤8l A_clock,j. Writing p=μ(all)>0 and integrating layer-cake over 0≤l≤p/(8A_clock,j) gives p²/(16A_clock,j). The constant and divergence as A_clock→0 are correct. Fresh support has each heat age <L_j/ν in scaled λ time, so |s−r|<L_j/(νλ) actually gives x<ML_j/ν; the factor 2 upper in ce39 is also valid. Neither gives a budget for ∫x dμ.

## 2. Synthetic scalar timeline with all the relevant finite clocks

Fix ν>0 and let M_j=2^jM0 with large M0. Choose a constant d>0 small enough that νd≤1/10. Put Δ_j=d M_j^(-3/2), τ_0=0, τ_(j+1)=τ_j+Δ_j, T*=ΣΔ_j<∞. On stage [a,b] write θ=(t−a)/Δ_j∈[0,1] and prescribe Z(t)=M_j z(θ), z=1+3θ²−2θ³. It strictly increases in the interior, attains the exact endpoints, and has derivative zero at junctions. Thus actual scalar first passages are at the specified times; Z→∞. A merely C¹ timeline suffices for the clock constraints; a flat smooth strictly increasing switch between 1 and 2 can replace z if desired. Set U(t)=U0−2ν∫₀^t Z, U0 chosen large enough that U≥U*>0 (or fix U0>0 and choose M0 sufficiently large). Exact energy identity; finite energy clock.

To satisfy the scalar spectral moment constraints rather than freely choosing A,B independently, use enstrophy probability weights 1/2,1/2 at positive squared frequencies
λ_H(t)=2 Z(t)^(3/2), λ_L(t)=[2U(t)/Z(t)−1/λ_H(t)]^(-1).
For sufficiently large M0 these are positive and distinct, λ_L~Z/U≪λ_H. Their moments define
A=(Z/2)(λ_L+λ_H)~Z^(5/2),
B=(Z/2)(λ_L²+λ_H²)~Z^4.
By design U=(Z/2)(λ_L^(-1)+λ_H^(-1)), all U,Z,A,B moment Gram inequalities hold by Cauchy. In particular A≤C M_j^(5/2)≤C M_j³, B≥A²/Z. This spectral measure is formal, not actual R³ Fourier density, and does not specify a velocity field.

Uniformly in j, up to constants dependent on fixed model scales,
Eclock,j=∫_I Z~M_j^(-1/2),
D_j=∫_I A/Z²~M_j^(-1),
∫_I |Z′|/Z²=1/(2M_j),
∫_I B/(A+A0)^(3/2)~M_j^(-5/4).
All series finite. The scalar implied stretching P_stretch=(Z′+2νA)/2 has size O(M_j^(5/2)), below the standard bound C Z^(3/4) A^(3/4)~M_j^(21/8). Similarly A′+νB=O(M_j^4), below C √Z A^(3/2)~M_j^(17/4). These are direct local clock inequalities with data-dependent constants, not prescribed dynamics. The weighted j=J_E/A scalar moment combination b−2c+c²/m=O(M_j^(3/2)), and n=(log AU)′/2+νj has the same order, so their 1/X weighted integrals are summable O(1/M_j). Critical Ψ=log_+(UA/(Z^(5/3) Z0^(1/3)))~(5/6)log M_j grows, illustrating the old weighted-clock gap without altering data mid-stage.

## 3. Formal coherent fresh Gram and exact compatible heat/orbit scalars

Do not confuse the previous formal two-point moment law with an actual velocity or force. In a separate scalar receiver channel choose λ_j=M_j^(3/2) (inside the prior stage band a_j~M_j/U_j, b_j^λ~M_j² for large M0). On this single channel prescribe signed projected force amplitude
f_j(t)=sqrt(M_j)/(Δ_j sqrt(λ_j)) exp[ν λ_j(b−t)].
Its heat-propagated gradient density g_j=√λ_j exp[−νλ_j(b−t)] f_j=√M_j/Δ_j is exactly constant and positive. The formal regenerated terminal velocity e_j=√(M_j/λ_j), I_j=λ_j e_j²/M_j=1 (admissible κ²≤I_j≤(√2+1)²). The formal Φ_j(t)=√(λ_j/M_j) exp[−νλ_j(b−t)] satisfies the exact backward heat law, δ_j=1−exp(−2νd) constant positive. All source times fresh for L_j≥1 since νλ_jΔ_j=νd≤1/10. There are no aged or prescribed low corrections in this synthetic receiving Gram.

Its normalized Gram density on the time square is 1/Δ_j², positive everywhere. For fixed near-lag constant L_g, normalized cutoff fraction h_j=min(1,L_g/(M_j λ_j Δ_j))=min(1,L_g/(d M_j)). Near-strip mass 2h_j−h_j² and signed complement exactly (1−h_j)²→1 on EVERY subsequence, also if L_g,j=o(M_j). The positive lag moment is
∫ x dμ_j = M_j λ_j Δ_j /3 = d M_j/3.
Thus diverging constructive lag is entirely compatible with finite physical clock surrogates.

To ensure compatibility with the actual orbit scalar identity m′=<N,Φ>, do not set angle zero on a positively injecting channel. Instead choose m_j(t)=θ (since f_j Φ_j=1/Δ_j), ρ_j=m_j/(|Φ_j|√U). Then ρ_j²=O(M_j^(-1/2)) uniformly and |ρ_j|<1 for large M0. The orbit derivative ρ′=<N,q>/(||Φ||√U)+ν(c−λ_j)ρ follows by differentiating this m, U′=−2νZ and the prescribed heat law. In Hilbert geometry, a force with projection f along Φ direction and neutral to the u direction of cosine ρ can have norm²=f²/(1−ρ²) (choose the minimal neutral force). Define the scalar donor clock using this latter norm:
A_clock,j=∫ f_j²/[(1−ρ_j²)Z²]~M_j^(-1).
This obeys the actual Sobolev force upper surrogate f_j²/(1−ρ_j²)=O(M_j^(5/2))≤C Z^(3/2)A^(1/2)~M_j^(11/4). The formal actual composite angle factor
Θ_j=[∫ (Z/M_j)²(1−ρ_j²)|Φ_j|²]/[∫ |Φ_j|²]
is bounded between positive constants, Θ_j≤4. Hence P_j=M_j δ_j Θ_j~M_j. The compatibility A_clock,j P_j≥2ν I_j holds **exactly** via Cauchy on signed injection 1=∫ fΦ: write f Φ = [f/((1−ρ²)^(1/2) Z)] [Z√(1−ρ²) Φ], with second squared integral equal I_j P_j/(2ν). No assumed angular suppression. All inverse clocks are finite:
Σ 1/P_j~Σ M_j^(-1)<∞,
Σ 1/(Eclock,j P_j²)~Σ M_j^(-3/2)<∞,
even Σ M_j/P_j²~Σ M_j^(-1)<∞.
The latter is the hypothesized stronger stage bound, not a proof of it for actual NS. In this model A_clock,j~1/M_j, so any L_g,j A_clock,j→0 implies h_j→0 and signed intermediate lower tends 1, exactly consistent with ce39. The lag-moment lower p²/(16A_clock,j) holds by direct clock formula or the same near-strip estimate. There is no weak subsequence from these scalar constraints.

This is **only a scalar moment/heat/Gram compatibility example**. It is not a solution of a linked infinite-dimensional velocity-force equation, does not identify a common Leray-projected quadratic force N=Π(u×ω) realizing the moment profile and formal receiver channel, does not enforce all spectral donor identities or fixed-data NS evolution, and cannot be used as evidence of actual singularity. In particular the auxiliary Hilbert neutrality construction above is only a scalar norm/angle realization, not a claim that the full Fourier-band projected force comes from a field. No actual nonlinear transport covariance or phase coupling has been silently assumed.

## 4. Exact gap and actual physical adversary discipline

The previously archived real smooth R³ four-donor configuration (CORE_CAUSAL_TEMPORAL_GRAM_AND_COHERENT_DONOR_PACKETS.md) shows that genuine full Leray pressure and transport permit constructive temporal Gram with coherence arbitrarily close to one on a fixed short smooth history. That witness is local, not infinitely many complete records. The present synthetic timeline shows a different limitation: even all relevant finite scalar clocks, orbit scalar identity and proposed inverse-square bound leave sufficient room for a long enough fresh phase to sustain the required intermediate lag on every stage forever. To force a weak subsequence one needs a new signed **actual** coupling of the nonlinear donor phase with transport, orientation, full pressure projection and viscosity of a single fluid, not merely a sharper arithmetic comparison of these clocks.

The disputed inference from the known finite clocks is disproved at the scalar/Gram level; the actual NS subsequence mechanism remains open. GLOBAL REGULARITY — OPEN.
