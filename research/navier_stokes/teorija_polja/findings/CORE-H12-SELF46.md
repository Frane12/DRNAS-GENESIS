# H12 SELF46 — independent scalar replay on the SELF45 reference
14 December 2026. Targeted research, normalized unforced periodic T³; R³ OPEN. H12 seed 417150, K=6, ν=1/200, amplitude 2/25, T=50/9, h=25/576. No new blind benchmark, no full donor score or full H12 certificate. This note records a local independent scalar comparison; the full reference polynomial/residual generator was not independently replayed.

## Existing work, correctly separated
[BLOCK43 and LAP44 research record](https://github.com/Frane12/DRNAS-GENESIS/blob/core/h12-window39/research/navier_stokes/teorija_polja/evidence/RAW-H12-BLOCK43/README.md) reports continuous error coverage 43.4375/128 and strict Z'<0 through 43/128 at t=1075/576, with analytic premises and external audit still required. It uses 3,200 modes switched on at cell 21. This is a separate branch, not the SIGNED41 18.5/128 comparison.
[SELF45 CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49245723888) 5/5 executed; generation of archived full-residual rows, not a certificate. Source at 920082499f4d4492363ccd9b516fc7ba38c7b631. Early reference activates the same 3,200 modes at cell 1; four parts cover 1..52, late part covers 42..52. Local scalar replay uses early a-d only. All five ZIP SHA-256, CRC and JSON digests matched logs; the four early parts have contiguous endpoint hashes. Frozen initial field independently reconstructed using the original integer-lattice rounding and matches the first start hash 1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198. This does not independently verify every archived residual or endpoint.

## New joint tangent and exact exponential integration
Use notation of SELF42. a=||e||, b=||grad e||, D=||Ae||, A_i≥a, b<R. SELF42 supplies |P(e)|≤C_tau b³((D/b)²+d)^(3/4), d=3 tau² (tau=0 denotes the old 6/7 constant and d=0).
For y>0, s^(3/4)≤3s/(4y)+y³/4. Put μ=3 C_tau R/(4y), reserve σ≥0 for the residual, and η=ν−μ−σ≥0. Since ||Ae−L e||²≥0, D²≥2L b²−L²a² for any L≥0. For σ>0, |<Ae,f>|≤σD²+r0²/(4σ); for σ=0 use r1 R. Consequently,
(b²)'/2 ≤ [ell+C_tau R y³/4+μ d−2ηL] b² + min(m A_i²,H A_i R)+η L² A_i²+F_sigma,
where F_sigma=r1 R for σ=0, otherwise r0²/(4σ). No duplicated viscosity. Try tangents before requiring success of the original envelope; each candidate still needs strict radius verification on the whole substep. Float values only rank candidate proposals; accepted scalar bounds use Fraction and upward roots. For Z' sign alone, set σ=0 and take min of the existing self-cost and max(0,C_tau B y³/4+μ d−2ηL) B²+η L² A_i², where B is the already valid whole-substep H1 bound.
Use the exact scalar transfer y0 exp(theta)+forcing phi(theta), phi(theta)=(exp(theta)−1)/theta (phi(0)=1) rather than the trapezoidal exponential upper estimate. exp is enclosed by a 40-term positive Taylor sum plus a geometric upper tail, fixed integer outward rounding; negative exponents use reciprocal intervals. theta rounded up on a 10^18 grid; propagated values and roots rounded up on 10^22 grid. Monotonicity of exp and phi makes this safe. The old-style route is also computed with the same local enclosure and its original trapezoidal rule. This is a local implementation, not bit-identical replay of SELF42.

## Local outcomes on identical early 3200-mode archived reference
| Parts/cell | Transfer | Joint tangent | Error coverage | Continuous negative Z' prefix | First failed error substep |
|---:|---|---|---:|---:|---|
|16|trapezoidal|no|365/8|721/16|46,11|
|16|exact exponential|yes|365/8|721/16|46,11|
|64|exact exponential|no|2933/64|2893/64|46,54|
|64|exact exponential|yes|2933/64|2893/64|46,54|
Best conditional local comparison gives 45.828125/128 error coverage through 73325/36864≈1.9890679253, and 45.203125/128 sign prefix through 72325/36864≈1.9619411892 (35.31494140625% of T). At cell45, b decreases from .08890739048947784 to .08889616842537561 under the matched 64-part exact-transfer comparison; max Z' upper bound changes from −.030134036279736487 to −.030170822603248815. New tangent chosen on 241 accepted substeps; old tangent 2675, norm 17. On 16 parts the joint-tangent/exact-transfer combination changes b45 from .09191029016548775 to .09180173058839688. Joint tangent does not independently extend either prefix in the tested matched 64-part comparison. The main gain over the prior BLOCK43 sign record comes from the earlier expanded reference and finer carried comparison, not this new inequality alone.

## Reproduction and limits
Five archive IDs (a,b,c,d,e): 16731587826,16731945808,16732020726,16731730986,16730818297. Raw JSON SHA256:
a 62a233142f5720c4cccfaa519638bcc669f9e948ce889b506968a49dc537a0cd
b 28f427d0e4df9ccb66e3c0520de73fabb392c3d3bd7d444c0058e80fec713624
c c1ef19bff757a54ab9a99605ee930a069a96f9c38b148b96ad186bd8780f37b5
d bde0fb8c37023c012cb4a45df8b4e631639eb8b91170aa5ebab8467df24feda2
e 6a7230dcf354ffd8b1c5e73088a73d323442601c22e06583475b8cae42c302c1
Local Python source and full comparison traces were generated in the interactive research session; this repository note records the algorithm and result, not a new native CORE solver or a repository copy of the complete local traces. Full archived reference, inherited inequalities and local comparison code require independent review. Frozen 2/12, targeted full 6/12 unchanged. H12 and R³ remain OPEN. Next: reduce reference residual over cells 35–46; test a spectral error decomposition with dissipative linearized operator rather than an unrestricted scalar worst-case cubic error. Preserve original horizon, initial field and donor thresholds.
