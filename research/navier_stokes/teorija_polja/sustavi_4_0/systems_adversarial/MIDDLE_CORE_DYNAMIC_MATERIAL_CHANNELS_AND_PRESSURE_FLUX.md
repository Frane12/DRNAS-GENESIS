# DRNAS — dinamički povoljni kanali prostornih zona i tlačno "usisavanje"
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Follow-up to Frane's physical suggestion that a region becomes donor or receiver when the actual full fluid state opens a favorable channel. Use the same previously matched Taylor–Green history and material markers, no new input or force. There is a concrete channel-amplitude effect, but no universal pressure-first ordering or global proof. Protected ¾D₃ untouched.

## 1. Exact full-field channel language (R³)
For the actual F=−Π div(u⊗u)=−u·∇u−∇p, use a fixed same-history smooth material partition χ_i≥0, Σχ_i=1, D_tχ_i=0. The direct full-force source is F_j^d=Π(χ_j F), whose sum is F. Let P_H be a fixed radial spectral band and u_H=P_Hu. Define the signed high-gradient channel into material receiver i from source region j by
    C_(i←j)(t) = ∫ χ_i Σ_l ∇(u_H)_l · ∇(P_H F_j^d)_l.
This is one exact spatial allocation of the full high enstrophy work (local gradient density; local curl density differs by interface terms). The two indices refer to actual instantaneous material locations, not autonomous fluid simulations. The full local gradient energy equation is
    d/dt ∫ χ_i |∇u_H|²/2
       = Σ_j C_(i←j)
          +ν∫χ_i ∇u_H:∇Δu_H + ∫χ_i′ |∇u_H|²/2.      (1)
Sum over i to recover the full high-band enstrophy equation (the marker migration cancels). The viscous term in an individual zone need not be strictly negative; never discard migration or impose a favorable sign. The channel matrix is NOT antisymmetric: high gradient production is not a conserved kinetic exchange. Two opposite-direction channels can both be positive while total kinetic E decreases.

The pressure part of the direct source is P_j=−Π(χ_j ∇p), transport part N_j=−Π(χ_j u·∇u); their sum equals F_j^d. Σ_j P_j=0 since Π annihilates the whole uncut pressure gradient, but individual C^p_(i←j) need not vanish. This preserves the pressure redistribution between the source zones, not a local pressure-free system.

Channel variation is determined by the actual PDE, not permanently assigned roles. In particular with H=F_t−νΔF from MID-TIME-IBP,
    (∂_t−νΔ)F_j^d
      = Π[χ_j H + (χ_j′−νΔχ_j)F−2νΣ_l(∂_lχ_j)∂_lF],
    χ_j′=−u·∇χ_j.
Then C′_(i←j) has exactly three terms from differentiation of χ_i, ∇u_H and ∇P_H F_j^d. All pressure, real jerk, viscosity and marker commutators are retained. The sign of C or its derivative is not a universal prediction of receiver growth; (1) is the relevant net. This is the same full-source operator, not another dissipative reserve.

## 2. What actual physical "suction" means for the incompressible zones
For a fixed instantaneous spatial marker χ, put φ=u·∇χ, positively oriented into the higher χ region. Incompressibility and justified boundary integrals give ∫φ=0. Let q=∫φ_+=∫φ_- (φ_-≥0). Then the exact local kinetic pressure work is
    J_p=∫p u·∇χ = q(p_in−p_out),
    p_in=∫pφ_+/q, p_out=∫pφ_-/q (when q>0).          (2)
Gauge constants cancel. This is pressure-weighted asymmetry of equal inward/outward flow through the instantaneous marker, not net mass creation. For the actual material moving marker its boundary follows u; no advective mass crosses it. Pressure work can still transfer kinetic energy and the full material shape can deform. The high-gradient pressure redistribution C^p is distinct from J_p; a high-band receiver can grow even with negative kinetic J_p. No inference that one must always precede the other.

## 3. Native full replay and diagnostic definitions
Input: earlier DRNAS_kasni_visoki_pojas.zip SHA-256 47c06230cad7415051aa03497a2a2847349b9e1c3bbf9142fa4550d4a5b02fb6, actual unforsirani periodic TG ν=.002, original dt/2 history [35.09538550185524,38.935385501855386]. Restored the archived MID-ZONES-ADJOINT capture code in a fresh scratch copy and rereplayed actual 96³,128³,160³ stages, original endpoint byte comparisons retained; all exit 0. No initial, viscosity, pressure or phase change.
Same strongest initial 20% marker (A) and complement B, advected with actual SSPRK3 stage velocities and conservative minmod; upwind control on 128. Material marker mass defect ≤2.78e−17; roundoff-only overshoot. For each primary grid sample all 65 original time points (stride2 of the actual half-steps, spacing .06), and on 128 upwind all 129 half-steps (spacing .03). These are not independent configurations nor continuum time root certificates. Target cut physical |k|≥16, as previous.

Use true actual face convection Nraw from the two complementary flux masks, then actual stored stage pressure gradient, F=Nraw−∇_h p. Direct partition by face averaged marker, actual discrete Leray in the matched DST/DCT modal basis; inverse-transform actual high source components. Pressure part split with the same marker and projection (opposite in complement). Cell gradient bilinear d_h(U,V) accumulates each native nearest-neighbor derivative product at its gradient location, distributing to adjacent centers; normal boundary gradient contributes at its adjacent interior center, tangential reflection flux zero. Its sum obeys exact discrete summation by parts 〈d_h(U,V)〉=〈L_hU,V〉. Thus local high energy density e_H=d_h(u_H,u_H)/2, channel matrix C_(i←j)=〈χ_i d_h(u_H,F^H_j)〉 and Y_i^H from (1) with actual numerical label derivative. No claim this local allocation equals the earlier trigonometric curl density pointwise; their globals agree, marker initial data identical. Native full Z_H and Y_H check independently at the three archived byte-matched knots. Pressure kinetic work by actual face p gradient; independent centered flux product (2) checks the identity exactly; p_in/out separately depend on pressure gauge but their difference does not. Local stretching sampled via centered physical velocity gradients ω·Sω, marked as diagnostic (not exact native enstrophy identity). All 10 requested signal zero-crossing brackets retained, threshold 1e−9. No future-derived prediction.

Numerical closure over all runs: gradient Z max error 1.31e−18, Y sum ≤8.14e−19; total pressure kinetic work ≤2.96e−16; pressure flux (2) ≤6.10e−17; inward−outward ≤9.14e−15. This is finite discrete arithmetic closure. Spatial continuum H² gate of this history remains REFINE_REQUIRED.

## 4. Main physical finding: channel is not simple kinetic pressure intake
For all sampled points and grids, both off-diagonal high-gradient channels are strictly positive. B's ordinary kinetic pressure work is strictly NEGATIVE everywhere sampled; equivalently p_in−p_out for B is negative. Thus surrounding B is not simply being fed kinetic energy by positive pressure work. It nevertheless gains high enstrophy during most/all of this interval. Pressure contributes to the high channel differently, because it redirects the full state and because C is a high-gradient response, not scalar kinetic power.

Ranges on the primary grids:
|N|J_p,B min→max|C_(B←A) min→max|C_(A←B) min→max|
|---:|---:|---:|---:|
|96|−9.1541e−5→−5.2666e−5|2.5655e−4→1.1831e−3|2.2238e−4→5.2541e−4|
|128|−7.6509e−5→−3.2111e−5|8.8574e−5→7.5147e−4|1.9638e−4→4.6234e−4|
|160|−8.2864e−5→−5.9620e−5|2.1240e−5→7.1885e−4|2.1617e−4→4.2406e−4|

On 160 the B material high rate is positive throughout (min 2.5003e−5, max 1.0995e−4); on 96 also positive throughout. The 128 case has a genuine sampled B reversal, enabling an actual before/after comparison. With minmod it turns −→+ within [35.7553855,35.8153855]. At these two actual points the whole B receiver ledger (1) changes as follows:
|term|left|right|
|---|---:|---:|
|C_(B←A)|0.000312252898|0.000322913245|
|C_(B←B)|0.000496425892|0.000490911071|
|viscous local|−0.000900305037|−0.000899728398|
|marker contribution|+0.000091386601|+0.000089333438|
|net material B|−0.000000239647|+0.000003429357|
|pressure portion within C_(B←A)|−0.000012488603|−0.000013909074|
|ordinary kinetic J_p,B|−0.000063895847|−0.000062488160|

The old-zone-to-B channel rises by ≈1.066e−5, more than the decline of the B self channel, while pressure portion of that cross becomes MORE negative. The nonpressure portion rises by ≈1.208e−5. This is a signed whole-field witness of co-dependent channel amplitude vs losses, NOT a proof of causal attribution under a modified flow. Full B stretching is positive on both sides, with no sign change.

## 5. Timeline and negative control of universal pressure-first ordering
|Case|B material revival −→+|global high Y_H −→+|pressure part C^p_(B←A) −→+ nearby|
|---|---|---|---|
|N128 minmod|35.755–35.815|36.055–36.115|36.835–36.895 (AFTER revival)|
|N128 upwind, finer sample|35.545–35.575|36.085–36.115|36.595–36.625 (AFTER revival)|
|N160 minmod|B already positive|35.395–35.455|35.335–35.395 (before global bracket)|
|N96 minmod|B already positive|already positive|35.575–35.635|

At N160 pressure cross piece also changes +→− near 37.015–37.075 and −→+ 38.335–38.395, while total off-diagonal channels stay positive. N128 upwind shifts the local reversal time by ~.2 versus minmod; only the sign/order relationships above are robust in these controls, not exact numerical reversal times. Therefore REJECT any universal claim that positive pressure intake or positive pressure cross must first appear to open a favorable channel. Actual state-dependent source/receiver alignment, total net and losses must be followed together. The old zone is not a permanent source class, and there is no assumption of a fixed sign or universal first marker. All events, raw signs and controls are archived.

## 6. Reproduction and analytical next step
[Code and result summary](spatial_zone_replay/channels_summary.json), [N96](spatial_zone_replay/channels_96_minmod_2.json), [N128](spatial_zone_replay/channels_128_minmod_2.json), [N160](spatial_zone_replay/channels_160_minmod_2.json), [N128 upwind](spatial_zone_replay/channels_128_upwind_1.json). Use fresh TG archive and scripts from MID-ZONES-ADJOINT to rerun actual archived stages, then:
    for N in 96 128 160; do python zone_channels.py "$N" minmod 2; done
    python zone_channels.py 128 upwind 1
The script uses the already archived zone_vector/zone_adjoint helper definitions; no synthetic fields.

Analytic target: transport the actual channel variation, including concentration and joint H=F_t−νΔF, into the existing shared R_fresh/R_H signed work, not new independent budgets. Pressure is a nonlocal coupling that can change the relative phase or direction of the high response without donating net ordinary energy to the receiver. This finite numerical case does not show that channel renewal or amplification is bounded over infinitely many records. **OPEN**: the original common logarithmic upper bound. ¾D₃ netaknuto.
