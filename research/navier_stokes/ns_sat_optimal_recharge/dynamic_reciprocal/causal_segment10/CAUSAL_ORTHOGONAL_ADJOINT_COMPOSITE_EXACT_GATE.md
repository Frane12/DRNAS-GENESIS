# Causal record injector: exact orthogonal adjoint composite and strict necessary gate
28 Dec 2026. **PROVED identity and necessary/sufficient conditional sectors; OPEN uniform composite bound.** Independent attack on the actual velocity-adjoint injector discussed in the separate ChatGPT conversation. No new master dissipation debit; 3/4 D3 and J_E/A unchanged.

## 1. Exact kernel and source

Use the full fixed-datum NS velocity history u'=N−νLu, L=−Δ, N=−Π div(u⊗u)=Π(u×ω), <N,u>=0. On each first enstrophy doubling I_j=[τ_j,τ_{j+1}], M_j=2^jZ₀, use the fixed receiving band B_j of RECORD_DOUBLING_CAUSAL_FRESH_BAND_NECESSITY.md. Let b=τ_{j+1}, a=τ_j, H_s=e^(−νL(b−s)), Δ=b−a. Define the actual new **velocity** e_j=P_B u(b)−H_a P_B u(a)=∫_a^b H_s P_B N(s) ds. (This e_j is not the new vorticity in the alternative material advection-diffusion propagator.) Set
Φ(s)=L H_s e_j/M_j, m(s)=<Φ,u>, h(s)=m/U, q(s)=Φ−h u=Φ_j^perp.
All inner products real L²; Φ is solenoidal and supported in B_j. Since <N,u>=0,
I_j=∫_a^b <N,q> ds=||∇e_j||²/M_j.
The prior causal fresh-band estimate proves κ²≤I_j≤(√2+1)² with κ=√(3/2)−1>0, all true first-passage stages including internal record excursions. Neither Φ nor q is a force added to NS.

At all s, Φ_s=ν L Φ (backward heat), and exact cancellation of <νLΦ,u> with <Φ,−νLu> gives m_s=<N,q>. Thus no pressure term omitted: N is the full projected nonlinear source. In terms of h,
h_s=<N,q>/U+2ν c h, c=Z/U.
q_s=ν L q+2νh Lu−hN−h_s u.
Consequently
(||q||²)_s=2ν||∇q||²+4νh<q,Lu−cu>−2h<N,q>,
(Z²||q||²)_s=2ZZ′||q||²+2ν Z²||∇q||²+4νh Z²<q,Lu−cu>−2h Z²<N,q>.
The first term includes actual Z′ including falling enstrophy, not merely record growth. The mixed and nonlinear terms have no assumed sign. The parallel energy balances exactly:
(h²U)_s=2h<N,q>+2ν h² Z,
so summing the two unweighted energies recovers (||Φ||²)_s=2ν||∇Φ||² with all cross terms. No allocation of this backward-adjoint energy as new *physical* viscosity.

For the normalized real cosine ρ=<Φ,u>/(||Φ||√U), with ℓ_Φ=||∇Φ||²/||Φ||², one gets exactly
ρ_s=<N,q>/(||Φ||√U)+ν(c−ℓ_Φ)ρ,
(1−ρ²)_s=−2ρ<N,q>/(||Φ||√U)+2ν(ℓ_Φ−c)ρ².
No division by ρ, no assumed parallelism or permanent positive injection. Since e_j nonzero, the heat kernel Φ nonzero on each finite stage. U>0 on smooth prefixes (zero solution separate). Because Φ lies in B_j, ρ²≤||P_B u||²/U; hence 1−ρ²≥U_outside_B/U. Low donor energy *outside* the receiver band can obstruct strong angle suppression, not guarantee it.

## 2. Composite exact factorization

Define the actual heat-loss fraction (not a viscosity in the master ledger)
δ_j=[||∇e_j||²−||∇e^(−νLΔ)e_j||²]/||∇e_j||² ∈ (0,1).
By differentiating the heat semigroup in Fourier,
∫_a^b ||L H_s e_j||² ds = (M_j I_j δ_j)/(2ν).
Define the actual joint angle/record factor
Θ_j = [∫_a^b (Z/M_j)² (1−ρ²)||L H_s e_j||² ds]/[∫_a^b ||L H_s e_j||² ds] ∈ [0,4],
since Z≤2M_j. This is measured across the whole physical interval, including falling enstrophy and phase changes; it is not the product of separately averaged factors. Therefore the exact requested orthogonal action is
B_j:=∫_a^b Z²||Φ_j^perp||² ds = M_j I_j δ_j Θ_j/(2ν).
The proposed series ∑ w_j² B_j, w_j=1/(1+j log 2), is finite exactly when ∑ w_j² M_j δ_j Θ_j is finite on a hypothetical infinite record history, since I_j is bounded above and separated from zero. This statement is a genuine factorization, not proof of finiteness. The unprojected heat upper yields only B_j≤2(√2+1)² M_j/ν, a geometrically worsening bound.

The previous finite donor clock A_j=∫_{I_j}||N||²/Z² ds (≤ the paid u⊗ω clock) satisfies ∑ A_j<∞. Cauchy–Schwarz applied once to the signed source gives I_j²≤A_j B_j. Since I_j≥κ², A_j,B_j must be strictly positive; in particular Θ_j>0. Now cancel just the strictly positive I_j:
2νκ² ≤ 2νI_j ≤ A_j M_j δ_j Θ_j.
This is strict stage-wise physical compatibility. In particular every hypothetical singular branch must satisfy
∑_j 1/(M_j δ_j Θ_j) ≤ (∑ A_j)/(2νκ²)<∞.
Thus M_j δ_j Θ_j→∞. On any subset of stages with divergent harmonic weight, a data-dependent upper bound M_j δ_j Θ_j≤C(1+j log 2) is impossible: it would make the inverse series diverge. This sufficient exclusion sector is weaker than requiring the screenshot's full square-weighted adjoint series finite. On any actual finite stage, if the measured upper for A_j M_j δ_j Θ_j falls below 2νκ², it cannot complete the prescribed first doubling with the stated hypotheses. No inference from mere short duration.

For an actual band-supported e_j, δ_j lies between 1−exp(−2ν a_j Δ_j) and 1−exp(−2ν b_j Δ_j); this follows by the nonnegative spectral gradient measure of e_j. Neither bound controls Θ_j through transport. In particular δ_j→0 alone does not ensure the required M_j factor is paid, and Θ_j→0 alone does not ensure it. Their joint actual rate matters.

## 3. What is and is not closed

The algebra uses the physical pressure projection, heat evolution, all phase overlaps and the exact joint normalization. It explains precisely what combination of diffusive loss, angle and record amplitude must stay large for repeated reactivation, and why perpendicular projection by itself does not prove a uniform gain. It also supplies a sharper inverse-sum test of the composite without requiring separate bounds on δ_j and Θ_j.

The material advection-diffusion vorticity alternative ψ_j=S_u(b,s)^* e_j^ω is a separate valid Duhamel route: (∂t+u·∇−νΔ)ω=(ω·∇)u=div(u⊗ω) for (div T)_i=∂_k T_ik. Its own adjoint dissipation relation 2ν∫||∇ψ_j||²=||e_j^ω||²−||ψ_j(a)||² and contracting forward evolution give the analogous necessary lower I_j^ω≥(√2−1)² and I_j^ω≤(2M_j δ_j^ω/ν)∫||u⊗ω||²/Z². This is not the same Φ_j^perp or the same heat-loss fraction; never add the two budgets or identify their sources.

No general control of the signed cross terms in the weighted q equation is established here; in particular no uniform upper on M_j δ_j Θ_j is claimed. A family of arbitrary adjoint terminal vectors is not a family of actual NS regenerative histories. The new composite gate must be controlled from the full nonlinear evolution of the same datum, or a genuine cumulative countermechanism found. The original signed middle-source deficit also remains open. GLOBAL REGULARITY — OPEN.
