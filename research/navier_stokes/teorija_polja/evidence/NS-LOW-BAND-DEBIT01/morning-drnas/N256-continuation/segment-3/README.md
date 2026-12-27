# N256 same-trajectory final planned segment 3 independently verified

Run51536744375 job159363336230 artifact17760713175. ZIP da8e1a1146f53fecbdfde209f757a770057e4d6a75fb30f68501bd2a183cd793 (227,060,509 bytes), all 17 payload hashes and 18 total archive entries independently verified. Source exact segment2 accepted t3.12 step7599 SHA 766db3f68b296e6e71e12f4a7f041beca78e1e1be6179425d9d9cba83b92cfc1, identical E/Z/D from same-grid embedding. No new integration.

Horizon completed t3.2 step7836, 237 accepted RK4 steps, all tail gates satisfied: max tail_D=.0162273678375476 (<.05), max tail_Z=.0003700984059165928 (<.01), max dt/advective=.5 and dt/diffusive=.038368641. No rejected row. Native anchor SHA 805e41d19f33e78e06592452334332b2c6ff2713fd25dc4edf27f585bf0d3e00, t3.2 E=.4549647349369461, Z_old=5.151959033837314, D=3.575811198905716, independent spectral recomputation matches, relative div9.981e−16, mask leak0. Latest interval checkpoint SHA c5b493ad2e0e08ff116447069d7fec9bb953e18553b06cb3f3618102d6804031 t3.1946748204741997 step7820. Elapsed2307.87s, RSS9731.78MiB. All 3 planned jobs complete; continue_segment=false because target reached, NOT physical shutdown, and not a spectral failure. No beyond-horizon data claimed.

## Physical and normalized results

| t | Z_old | P | D | H | R | G_old | Q_new | Phi_new | J′_old |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3.12|4.985279|5.413568|3.307061|2.106507|1.636972|.955496|7.310255|.01059483|.03581436|
|3.20|5.151959|5.636878|3.575811|2.061067|1.576391|.831929|6.665752|.00970638|.03106469|

Old Z=half enstrophy, full Z=2Z_old, Q_new=2EH/(νZ²), Phi_new=H_+/(2Z²), J_new=J_old/8. J_old segment increment .0026751621844512538, stitched .18288957158739835 (J_new .022861196448424794). G²Z_old stitched2516.582397176361. Positive H persists; no global H crossover or J plateau.

Raw H_B .112956999→.031175965 remains positive (−72.4%), complement H_B−d0 −.175200773→−.278026493 stays negative at the two new segment anchors. Sampled positive complement action stays zero, raw B action increment 4.40355e−6. B volume .00414148→.00361704, shifted P_B .330389→.227670, shifted D_B .217432→.196494. q smoothing interface flux +5.55964→+5.59152; chi flux +4.00650→+11.28491 rebounds, pressure-driven (q eps04 pressure +5.29714→+5.78126, chi +3.99431→+11.35515). Strong chi sensitivity to width; no exact sharp-interface or universal shutdown claim.

Pressure P′ contribution −20.48729→−21.10018, D magnitude1.89709→2.02533 and D direction1.40997→1.55048 both increase. Physical normalized stock source +.167183→+.162626 still positive; record normalizer −.570194→−.521197 drives negative full derivative −.403011→−.358571. Raw W increases1004.098→1047.730, raw Wdot rebounds559.768→588.511. This is a genuine counter to assuming monotonic decline of all physical sources, not a counterexample to global regularity. Veff .228396→.232021. Adaptive criterion at earlier t2.96→3.12 is separate from this fixed lambda=1 readout; no new adaptive masked calculation at t3.2.

## Exact energy conditional criterion, sampled extension

42 accepted anchors t0→3.2 stitched as before, one new terminal sample; no repeated t3.12. Segment3 c=.00214922333329, Δlog Z=.03288765236, ΔJ_new=.0003343952731, ratio cΔJ/[νΔlog²/4]=1.00297486. Δlog EZ=.02817484122, ΔJp (ungated K_+²/Z³ proxy)=.0002456465365, ratio1.00388359. N256 suffix t2.8→3.2 contains no full doubling: Z factor1.201826, EZ1.175933, c=.01001786021 and ratios1.0185674,1.0241221. Overall Z factor3.247597 and EZ2.955084, exactly one sampled doubling each. Total J_new .02286119645, total ungated sampled Jp .019723010315. Record rho sampled1.083527; sampled-rho integral .01971467942 (DISTINCT from dt quadrature). For fixed a=factor ν/E0 factors1/4/16 high-sector fractions77.55%,21.847%,0%; factor16 moderate cap .070831. This agrees with prior sampled moderate sector; it cannot establish a uniform high-sector bound and is not a fitted theorem constant. Rank3 adverse high-sector cases remain valid negative controls.

For exact advancings, c_n A_n ≥ ν(log2)²/4 by Cauchy. Finite energy tail implies quadratic-supergrowth necessity for infinitely many dyadic records, as proved in FINAL-SUPERQUADRATIC-CLOSURE.md. The measured near-one energy-clock ratios are quadrature consistency only, not a rigorous continuum bound. No complete individual decay/recharge, repeated records, or global analytic closure inferred.
