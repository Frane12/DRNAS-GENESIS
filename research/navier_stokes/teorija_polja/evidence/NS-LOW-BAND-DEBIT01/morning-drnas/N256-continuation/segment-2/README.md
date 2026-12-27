# N256 same-trajectory continuation segment 2 — independently verified

Run 51536744375 job159328530856, artifact17758349099. ZIP SHA bcb994f3d955c01d4da45bdde3752d191f7dfd8fd9f5670ced77ed6befce1628 (227,069,076 bytes), 17 manifest payloads and 18 total archive entries independently hash-verified. Exact same-grid source t=2.96 step7108 SHA 452b20be43d7b9ea9386a3bed48baceb36d167dd0e7292aed0724871add78c6e, previously verified segment1 artifact17752824735. E,Z,D identical at source. No new integration.

Horizon completed t=3.12 step7599, 491 accepted steps, all tail gates satisfied: max tail_D=.01458643058176562 (<.05), max tail_Z=.00031989451109634817 (<.01), max dt/advective limit=.5, dt/diffusive limit=.0374881. No rejected row. Native latest eligible anchor SHA 766db3f68b296e6e71e12f4a7f041beca78e1e1be6179425d9d9cba83b92cfc1, t=3.12, E=.4571139582702362, Z_old=4.9852790755630565, D=3.307061065285842; independent native spectral recomputation matches, relative div9.8e−16, mask leak0. Latest interval checkpoint SHA 9d095ab2aa1d1f4574c4b85139bd6d62b49f704a4d47ae4836d29fc6992d3872 t3.1138976498293074 step7580. Elapsed3692.83s, RSS9748.24MiB. Segment3 running (job159363336230), no other completed artifact at audit.

## Physical and normalized outcomes

| t | Z_old | P | D | H | R | G_old | Q_new | Phi_new | J′_old |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2.96|4.641290|4.950008|2.761255|2.188754|1.792666|1.323814|8.841576|.01270075|.04791568|
|3.04|4.814942|5.186388|3.035265|2.151123|1.708710|1.116062|8.038987|.01159827|.04145313|
|3.12|4.985279|5.413568|3.307061|2.106507|1.636972|.955496|7.310255|.01059483|.03581436|

Old Z=half-enstrophy, new Z=2Z_old, Q_new=2EH/(nu Z_new²), Phi_new=H_+/(2 Z_new²), J_new=J_old/8. J_old segment increment .006665452387958, stitched .1802144094029471 (J_new .02252680117536839). G²Z_old stitched2516.2577124752656. Trapezoidal sampling only; not rigorous time integral. H remains positive: no crossover of global production/dissipation or J plateau.

Raw H_B .20601804→.15768173→.11295700 remains positive; complement H_B−d0 −.04153438→−.10990462→−.17520077 remains negative at all 3 sampled anchors. Sampled positive complement action stays zero, raw B action increment 3.8918747064469825e−5. B volume fraction .00544583→.00414148, shifted P_B .43911168→.33038919, shifted D_B .23309364→.21743219. Separate q smoothing (eps04) interface flux +4.37375→+5.55964 rises, pressure component +3.92695→+5.29714. Polynomial chi smoothing flux +6.75850→+7.60286→+4.00650 still positive but nonmonotone. No equivalent exact sharp interface or universal complement shutdown claim.

Pressure P′ contribution −18.69244→−20.48729; D magnitude1.630598→1.897094 and D direction1.130657→1.409967 both rise. Physical normalized stock source +.316208→+.221915→+.167183 remains positive, record normalizer −.681674→−.570194 drives full stock derivative −.365466→−.403011. Raw W rises894.655→1004.098, raw Wdot declines880.625→559.768 but is positive. Pressure inhibition is observed in signed P′ while pressure B-stock contribution remains positive. No forced physical stock shutdown yet. Veff fraction .221788→.228396; cannot infer universal control. No global proof.
