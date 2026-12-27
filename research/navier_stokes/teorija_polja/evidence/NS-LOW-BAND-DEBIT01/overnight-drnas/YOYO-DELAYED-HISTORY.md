# YOYO — delayed-history budget, overnight working note (full R³)

**Status:** exact partial cumulative bounds in the existing GEOM25 hard-clipped K-only route. No new assumed lemma, no claim of universal regularity, no DNS fitting. This note REPLACES prior low-containing gradient accounting for this route, not adds it. Keep X+6K combined budget separate. User requests one consolidated commit after the morning report; this note and audit files are staged locally, not pushed.

## Standing notation and paid clocks

Smooth unforced divergence-free solution on a compact interval before any candidate singularity; nonzero admissible smooth initial data (for the early initial heat Fourier bounds below it suffices u0∈H^s, s>9/2; standard rapidly decaying smooth data satisfy this). E=||u||₂²/2, Z=||ω||₂²/2, D=||∇ω||₂²; M(t)=max_{[0,t]}Z. a=α_+, r=|ω|, W_j=∫r²a^j, K=(W3/2)^(1/3)M^-4/3, Kδ=max(K,δ) and χ=1_{K>δ}, δ>0 fixed. C_K=2K/(ZW3), τ'=Z; χ C_K dτ≤δ^-2 M^-4 dt, with zero stock handled by clip. Existing energy and weighted palinstrophy clocks:
C_E=E0/(2ν), ∫Zdt≤C_E, A=M^-4/3 Z^-2/3, ∫ADdt≤C_D=(2/ν)(27 C_S^4 E0/(64ν^4)+3/Z0).
B=M^-4/3 Z^(1/12)D^(3/4), ∫Bdt≤C_D^(3/4) C_E^(1/4).

The exact K-only budget is in K-CLIP-CROSS-HESSIAN.md and K-CLIP-ALL-LOW-GRADIENTS.md. In particular its stock loss is −C_K W4/6, angle loss −ν C_K∫r²a|∇a|² and D_f tensor components −ν C_K T/6−2ν C_K Q, where G=∇ω, T=∫[6a²S:GGᵀ−4a³|G|²] and Q=∫a²(∂jω)_i(∂jS)_ik ω_k. It also has I/2=1/2∫r²a²(|Πξ Sξ|²−ξᵀHp ξ) and the true nonpositive normalization term −(4/3)K(log M)_τ. All full S, ω, α retained; no Galerkin substitution.

## Lemma A — actual high-gradient terms created before a shrinking physical window are cumulatively paid

Fix h0,Λ0>0. Set Λ(t)=Λ0(M/Z0)^(2/7) and h(t)=h0(M/Z0)^(-4/7). Let s(t)=max(0,t−h(t)), d(t)=e^{ν(t−s(t))Δ}u(s(t)). All operations pointwise in time. Split the exact velocity:
u_b=P_{≤Λ(t)}u(t)+P_{>Λ(t)}d(t), u_c=u−u_b.
Thus the exact Duhamel relation from the ORIGINAL NS gives
ω_c=P_{>Λ(t)}∫_{s(t)}^t e^{ν(t−σ)Δ} curl(u(σ)×ω(σ)) dσ.
The b field contains every current low mode plus the older heat-evolved high modes, with no reset of the exact velocity or proof. The c field contains only high-mode nonlinear forcing over that recent, possibly shrinking window. This distinction refers to the Duhamel decomposition, not tagged physical particles.

Put G_b=∇curl u_b, G_c=G−G_b, S_b,S_c strains. Define g_b and g2_b as Fourier L¹ UPPER bounds (inverse convention (2π)^-3): ∫|k|²|hat u_b|/(2π)^3 and ∫|k|³|hat u_b|/(2π)^3. Then ||G_b||∞≤g_b, ||∇S_b||∞≤g_b/√2, ||Δω_b||∞≤g2_b. These follow from divergence-free Fourier amplitudes; use Frobenius norms. The low part has squared constants E0 Λ⁷/(7π²), E0 Λ⁹/(9π²). For t≥h the delayed heat part has squared bounds for derivative order m=2,3:
g_{m,d}²≤E0 Γ(m+3/2)/(2π²) (2νh)^(-m-3/2)
by Plancherel/Cauchy and the Gaussian integral. For t<h use the initial Fourier moments bounded by u0∈H^s, s>9/2. Combine by (x+y)^2≤2(x²+y²), hence g_b²≤C_b(M/Z0)^2 and g2_b²≤C_2(M/Z0)^(18/7) with finite constants from the initial data, ν, chosen fixed h0,Λ0. No bound on current higher Sobolev norm is assumed.

D_d=||∇curl d||₂². Because the sharp projection is L² contractive, ||G_c||₂≤√D+√D_d (do not assume ||G_c||₂≤√D). Also ||∇S||₂=√(D/2). Exact T_b=T−T_c=12B1−8B2−T_bb with T_c the two G_c factors and full S, B1=∫a²S_ij G_b,ik ∂kω_j and B2=∫a³G_b,ik∂kω_i. Use the same exact spatial IBP against FULL ω as the previous proof:
B1=−∫ω_j[2a∂ka S_ij G_b,ik+a²∂kS_ij G_b,ik+a² S_ij Δω_b,i];
B2=−∫ω_i[3a²∂ka G_b,ik+a³Δω_b,i].
The full ω factors restore r in each term. Positive-part/zero-vorticity chain and weak IBP are exactly as justified in K-CLIP-ALL-LOW-GRADIENTS.md. The time-dependent split and lag are never differentiated.

Q_b=Q−Q_c=∫a²[G_b·∇S+G_c·∇S_b]ω.
|Q_b|≤g_b/√2 (2√D+√D_d)√W4.
Angle terms from −ν T_b/6 ≤ (ν/2)∫r²a|∇a|²+32νg_b²∫a|S|²;
T_bb term ≤(5/3)νg_b²∫|S|³. The derivative-S part of T_b after multiplication contributes √2νg_b√(D W4). Combine with 2ν|Q_b| BEFORE using stock:
√2νg_b(3√D+√D_d)√W4
≤ W4/16+8ν²g_b²(3√D+√D_d)²
≤ W4/16+96ν²g_b²D+32ν²g_b²D_d,
by (3x+y)²≤4(3x²+y²).
The Δω_b pieces cost (10/3)νg2_b√(ZW4)≤W4/16+(400/9)ν²g2_b²Z. Thus the exact remaining W4 loss is W4/24 and half the angle-gradient loss is untouched. No new loss beyond the previously allocated W4/8 and half angle term.

The joint b-containing gradient debit is uniformly bounded by
δ^-2∫M^-4[(101/3)νg_b²∫|S|³+96ν²g_b²D+32ν²g_b²D_d+(400/9)ν²g2_b² Z]dt.
The first, second, fourth pieces integrate via B, AD, ∫Z (M^-4g_b²≲M^-2, M^-2 Z^3/4≤M^-4/3 Z^1/12, g2_b² M^-4 bounded). The third piece is a genuinely new delayed-history bound: for t≥h,
D_d≤Z(t−h)/(eνh), by max_{x≥0}x e^(−2νhx)=1/(2eνh). Since M^-4 g_b²/h≤C_b/(Z0^4 h0)(M/Z0)^(-10/7)≤C_b/(Z0^4 h0), and t↦t−h(t) strictly increasing with derivative≥1 a.e., substitution pays it using ∫Zdt≤C_E. For the early part the exact homogeneous heat enstrophy identity gives ∫D_d dt≤Z0/ν. In particular
∫χ C_K g_b² D_d dτ≤δ^-2 C_b Z0^-4[Z0/ν+E0/(2eν²h0)].
All constants independent of maximal enstrophy, time horizon, number of recharges, number of scales, and numerical resolution. No per-episode reset or count of the same stock twice.

**Actual removal:** all gradient tensor pairs with at least one current low OR high heat-evolved history factor are now paid. The remaining T_c=∫[6a²S:G_cG_cᵀ−4a³|G_c|²] and Q_c=∫a²(∂jω_c)_i(∂jS_c)_ikω_k contain TWO recent nonlinear-forcing gradient factors, full S and ω. They are still signed/open. Thus we rigorously remove the old-history part of the YOYO budget over arbitrarily many overlapping response windows, including interior maxima and open waves insofar as this part is concerned. This is not a proof of net temporal compensation of that remaining part. No error reset, no fitted lag selection, no universal pointwise sign, no new memory-functional hypothesis. The lag h(t) shrinks as records grow; no limit h0→0 is claimed.

Independent NEMESIS audit confirmed all constants, Fourier norm factors, exact Duhamel interval and moving-time substitution. 

## Lemma B — genuine moderate-coefficient sector even for high gradients (alternate partition)
For the PREVIOUS projection-only residual, without using the delay split, define C3=c3 M^(8/3) Z^-2/3 (c3 fixed units), C2=c2 M². On sector a²|S|≤C3, a²r≤C3, the absolute high-pair T_h,Q_h integrals are at most 10C3D,C3D/√2, hence gradient K debit via clip ≤δ^-2ν(5/3+√2)c3∫AD. The HH high-output Hessian has L² Frobenius norm≤||q_HH||₂≤C_GN Z^1/4D^3/4 (orthogonal Fourier tensor Riesz norm ≤1; GN with L² spectral derivative contraction). Because r²a²≤r C3, its weighted cost with K coefficient 1/2 is ≤δ^-2 c3 C_GN/√2 ∫B. For mid-upper turning residual v_up²+2v_mid·v_up, on a(|S_mid|+|S_up|)≤C2 the K weighted debit≤δ^-2 c2²∫Z. No spending extra W4 or angle, no derivatives of pointwise masks. Both proofs are all-phase and independent of records. One may use disjoint masks term by term, or common intersection for ease of interpretation. Only the complement is still open; bad-set volume small alone cannot pay its high amplitude. This is a true explicitly paid coefficient sector, not a proof it covers the flow or a replacement for the unresolved universal bound. Independently checked.

Do NOT sum this projection-only gradient bound with Lemma A's broader delayed gradient decomposition; the original T/Q terms would be counted twice. To apply moderate coefficient truncation AFTER Lemma A use a²|S|, a²r≤c3 M² instead (||G_c||₂²≤2(D+D_d)), yielding paid M^-2(D+D_d) by the same delayed clock (D_d term bounded since h^-1 M^-2 uniformly bounded). This removes a disjoint additional subset of the recent pairs without more W4 loss. The pressure and turning source can be split independently.


## Lemma C — delayed pressure and turning: fixed physical lag, no additional stock charge

Use a separate, fixed lag h0>0 and fixed input cutoff Λ0>0 for I, not necessarily Lemma A's adaptive gradient lag. This is legitimate because I and D_f are distinct original signed summands. Let d=e^{νmin(t,h0)Δ}u(max(0,t−h0)), Z_d=||curl d||₂²/2, D_d=||∇curl d||₂². Set b=P_{≤Λ0}u+P_{>Λ0}d, c=u−b=P_{>Λ0}(u−d). Both divergence-free and exact, so q=tr(∇u²)=q_bb+q_bc+q_cb+q_cc. S=S_b+S_c and V=Πξ Sξ=V_b+V_c with FULL ξ. Spatial split only; u_c is exactly the high-frequency recent nonlinear Duhamel forcing of the last min(t,h0) seconds.

B_b=||∇b||∞ has a uniform upper using low E0Λ0⁵, Gaussian heat from E0 at fixed h0, and early initial Fourier moments. Let p=9/2. For the entire pressure source involving b, q_bb+q_bc+q_cb, and separately the absolute turning combination |V_b|²+2V_b·V_c, L^p bounds are
C B_b[Z^(1/12)D^(5/12)+Z_d^(1/12)D_d^(5/12)].
For the Hessian use Riesz L^p boundedness on the entire source; for turning use the pointwise C B_b(|S_b|+|S_c|) bound. GN applies to individually spectrally projected FULL current and delayed fields (L² derivative contraction followed by GN), never a discontinuous-ball Lp multiplier assertion.

Hölder for K-only pressure/turn, ∫r²a²|f|≤W3^(2/3)(∫r²|f|³)^(1/3)≤ W3^(2/3)||ω||_6^(2/3)||f||_(9/2), together with C_K/2 dτ=2^-1/3 W3^-2/3 M^-4/3 dt, bounds the physical dt debit by
C B_b M^-4/3 D^(1/3)[Z^1/12 D^5/12+Z_d^1/12 D_d^5/12]dt.
The current piece is prior B clock. For t≥h0 put Z_s=Z(t−h0), so Z_d≤Z_s, D_d≤Z_s/(eνh0); the delayed piece is bounded by
C B_b (eνh0)^-5/12 (AD)^(1/3) Z0^-5/6 Z^(1/6) Z_s^(1/2).
Indeed M^-4/3 D^(1/3)=(AD)^(1/3)M^-8/9 Z^(2/9) and M^-8/9 Z^1/18≤Z0^-5/6. Time Hölder 3,6,2 pays this by C_D^(1/3) C_E^(2/3). Early t<h0: Z_d,D_d bounded by initial data, M^-8/9 Z^2/9≤Z0^-2/3, and ∫_0^{min(T,h0)}(AD)^(1/3)dt≤h0^(2/3)C_D^(1/3). All b-containing pressure and turning contributions now have uniform cumulative caps, INCLUDING high-frequency history, NOT merely low Fourier factors. No W4 or angle charge.

For remaining q_cc, exact low OUTPUT split with Λ_out(t)=Λ0 (M/Z0)^(1/3). Since ||q_cc||₁≤||∇c||₂²≤4(Z+Z_d), directional low-Hess norm≤2Λ_out³(Z+Z_d)/(9π²). K coefficient physical rate for ∫r²a² is ≤Z^(1/3)M^-4/3, hence debit≤2Λ0³(Z+Z_d)/(9π²Z0). Also c has no input frequencies below Λ0; split S_c=S_c,mid+S_c,upper at Λ_out. Mid-only turning term ||S_c,mid||∞²≤Λ_out³(Z+Z_d)/(3π²), debit≤Λ0³(Z+Z_d)/(3π²Z0). Both integrate because ∫Z_d≤h0 Z0+C_E. The remaining turning term is the SIGNED 2 V_c,mid·V_c,upper+|V_c,upper|², pressure is the recent×recent source projected onto high output only. This replaces previous I_closed ledger; do not add it again. No time-varying cutoff derivative is introduced. Lemma B's moderate coefficient sector can be adapted after this decomposition (q_cc has GN bound C[Z^1/4D^3/4+Z_d^1/4D_d^3/4] instead of current-only; **do not claim the earlier simple sector pressure cap automatically transfers**). Independently checked by NEMESIS. All phases, arbitrary wave count; no inferred sign of recent×recent.

## YOYO interpretation and honest next obligation
The full parabolic dynamics make the old high-frequency component explicitly heat-smoothed. For each time, the influence of all prior forcing before the chosen lag appears in d, with the old-input gradient/pressure/turn couplings now paid by the ORIGINAL energy and weighted palinstrophy clocks, not by an artificial delayed-feedback model. This gives a mathematically controlled distinction between old response and recent nonlinear recharge; even overlapping windows do not multiply their cost. Gradient lag may SHRINK with a rising record; pressure/turn lag proof is currently FIXED (constants depend on h0). Nothing here says the recent nonlinear forcing is small or that its increasing positive contributions are eventually canceled; proving that signed residual is still the target. An exact endpoint cancellation without a bounded signed prefix, or a fresh bound depending on unknown future maxima, does not close it.

Pending consolidated commit after user wakes. No new GitHub workflow, no redundant DNS. HANDOVER authentic artifact comparison copied as handover-audit/ (scripts, JSON, report) separately as numerical evidence. Source ancestors 65d11d504342fb3a3704adde6417ae69a90b0ed8 in PR519 and all previously verified low-band notes.

