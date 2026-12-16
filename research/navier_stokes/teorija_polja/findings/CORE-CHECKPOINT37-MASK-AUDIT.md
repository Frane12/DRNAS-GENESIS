# 16.12.2026 — CHECKPOINT37: fixed-input refinement, mask-index audit

Base main fd671708af3a35c46d958dfe6381e1e36f55a17c (orchestration 6.49R at bb1f91a40ad8fc7ec4881974740ffb4ae210d291; later concurrent spatial/network notes preserved). Prior CHECKPOINT36 run 49740508017, replay job 153227928102, artifact 16971649183 (four full Fourier checkpoints), smoke 153227791857/16971377905; no new artifact on this run. Previously read scalar log is not new independent evidence. Existing SLOW-HIGH32 49711049700 six evolution jobs and smoke completed, no new DNS counted.

Concurrent fixed-input CHECKPOINT37 workflow was created at d7d97392774e71c5b1e10c99fab4ee46db9fe168 (script 0ee35484605032199ea13330eb9aeccca4bc24fd). Actual run 49744630872: smoke 153241180371 SUCCESS, artifact 16972649403; refine/replay 96 job 153241302896 and 128 job 153241302944 IN PROGRESS at check. No second workflow or duplicate dispatch. A concurrent redundant draft script was removed (697357022b310cb236fa0baed8053a1afc93dc9d) before any dispatch from it. Both production jobs reference the same 64-grid initial analytic Fourier block, not independently peak-normalized inputs; compare actual hashes when available. Smoke used 16-grid reference at Re80, so its hash is not a production-grid equality check.

## Concrete diagnostic bug (locally reproduced, no new evolution)
For n=96, NumPy fftfreq(n)*n yields 30.999999999999996 for the last retained positive integer index. Casting max(abs(K[:,mask])) to int gave b=30 instead of b=31. For n=24 likewise 6 instead of 7. Local check n=16,24,64,96,128 with rounded integer indices gave true b=5,7,21,31,42. The 96 error misclassifies up to 63^3−61^3=23066 lattice sites (not a statement about nonzero modes); it changes the diagnostic mask, not the existing evolution mask. Corrected canonical script on main at 00d9e719084ce21218a656cb10008b5e0e8dec31: round b, assert b=(N−1)//3, round padded FFT frequencies before comparisons. The already-running jobs use their original head, so old 96 diagnostics cannot be silently interpreted as corrected. Do not rerun evolution: audit original saved Fourier checkpoints at true b=31.

EXACT for a fixed smooth periodic state: let U=u⊗u, Φ=|u|²u/2, M_b the cubic Fourier projector and Π the Leray projector. C_b=<Φ,(I−M_b)Π div U>. Then

    C_30 − C_31 = <Φ,(M_31−M_30)Π div U>.

The corresponding error in the reported Galerkin Qdot is twice this shell pairing. No sign assumed. Polynomial full pressure P=<Φ,(I−Π)div U> and full viscosity D=ν(G+W) do not depend on diagnostic b at fixed u. For the clipped stress F_m the longitudinal high-band masked pressure has the analogous shell difference with its own sign; preserve clipping and use the exact same state and quadrature for both masks. C_b is odd under u→−u because Φ is cubic and U is quadratic; it cannot be assumed universally dissipative. This is a fixed-state identity, not a trajectory error bound.

## New smoke log (T³, not independent evidence for Re960)
Run 49744630872, job 153241180371, artifact ID 16972649403 listed; raw final log read, ZIP not downloaded this cycle. Re80, N=16, 8 steps, τ=0.2. At padded n=32/48, full Qdot −0.12021617236012107/−0.12021617236012096; transverse omitted work +0.00019647571190689625/+0.0001964757119068968; full contact −4.3368e−18/−9.1073e−18. Thus on this smoke state the projection correction increases Qdot (makes it less negative), contrary to the negative correction observed on late TG64 Re960 states. FP polynomial agreement is a useful check, not an interval certificate. No new high-Re result.

## Existing P0, no new premise
For e=|u|²/2, Q=<e²>, G=<|∇e|²>, W=<e|∇u|²>, R0=Q+Q0, epsilon_dot=2ν(G+W)/Q, the physical normalized high channel is exactly
    H_rate = 2(P_hi−D)/R0 = (Q/R0)(2P_hi/Q−epsilon_dot),
    S_rate = 2(P−P_hi)/R0,
    A'_physical = H_rate+S_rate.
P_hi is the signed full longitudinal pressure pairing of F_m above the existing cutoff K. K has units inverse length; epsilon_dot, H_rate, S_rate have units inverse time, so record-weighted integrals are dimensionless. No monotonicity of Q or volume is used. At fixed Galerkin state the additional normalized rate is 2C_b/R0; it is not physical dissipation. With record r(t)=max_{s≤t} log(Y(s)/Y0), reached 2L, weight w_L=clip((2L−r)/L,0,1), and A(0)=0, integration by parts gives Abar_L=∫w_L A' dt on a smooth path. Four snapshots cannot establish the record-block integral or B_hi bound. Neither a padded same-state quadrature nor fixed-input 96/128 replay is a continuum proof.

Next: wait for existing two jobs and inspect unique job/artifact IDs; verify initial hashes and reconstruct shell correction on 96 archive without new evolution, then compare full physical Qdot, C_b, K/epsilon and signed high/slow terms at matched times. Existing 6.49R fixed-state alias estimate may bound clipping; no new universal P0 claim. Repo-wide exhaustive run listing not available through this connector. Global neforsirani R³ OPEN.
