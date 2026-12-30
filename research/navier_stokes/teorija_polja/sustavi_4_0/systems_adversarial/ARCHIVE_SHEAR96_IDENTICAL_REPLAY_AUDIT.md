# DRNAS — independent 96³ export/replay identity
30 December 2026. Finite periodic MAC data. **Bit-identical saved-field replay PASS; independent temporal refinement NOT SUPPLIED; GLOBAL REGULARITY OPEN.** Follow-up to aec943aa.

Archives downloaded and independently verified:
- https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798654265967-96x3-1798654315241.zip — SHA256 016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385
- https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798654874662-96x3-1798654918229.zip — SHA256 736428433b5026c34236b8417f7a4208bb93d8b8e9c05c50377c096904943f1d

Same parameters.txt byte-for-byte, N=96, scene=6, ν=.004, seed=0, fresh start, dt_divisor=1, adaptive CFL, 297 steps, t=4. 298 time rows each; t and dt arrays exactly identical. All eight full saved fields (seven record-neighbor/initial fields plus state.f32) byte-for-byte identical between the two archives. Terminal field SHA256 bc26999ba753c2438eb1cdfef46effdfb88cf91d7da2cd01415fde301fa31777. 49/65 ZIP entries byte-identical; remaining differences include timing metadata and minor floating summation/formatting in tables. This is a deterministic archive/replay check, not a second independent trajectory or distinct solver.

Max absolute differences across all 298 rows:
- E, Y, Ydot, P_mac, D, pressure_iso, pressure_aniso, stretch2, H, B_G, B_via_H, J_plus, omega_max and quality_mask: exactly zero.
- enstrophy_mean: 1.11e−16; pressure_signed: 1.74e−18; G_dt: 2.78e−16.
- all 298 quality masks zero on both exports.

No numerical double counting: retain one physical history in the atlas, register the second archive as an exact saved-field replay. The previously audited signs and curvature are reproduced; no new H² spatial control and no independent dt/2 time discretization. For temporal check set dt_divisor=2, verify actual dt median decreases approximately twofold and actual terminal step count increases, preserve same N, exact t=0 profile and target t=4. Separate N128 spatial control unchanged. ¾D3 untouched.
