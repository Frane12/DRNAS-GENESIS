# C12 critical receiver actual audit — 3/3 PASS, not cumulative closure

Run 52265464093, jobs 161629281215 (N64 spatial), 161629281780 (N48 half), 161629281866 (N48 primary), all SUCCESS. No simulation, no updated initial data, no restarted history. Immutable C12 accepted t≤1.50 originals; native state and archive hashes verified. Twelve snapshots, four actual times per original lane. The raw JSON preserves all three lanes and each snapshot hash. Artifacts and ZIP SHA256:

- 18038360414 N64-spatial: d31c40671d36e5085cb7e5a07d6ed00cfc0d303b85ac2f0793ac6563dbeea119
- 18037107457 N48-half: 796395dbae647ff467af0ab861ef91fe6570a14deca50151a08471ef3ae5faed
- 18036693251 N48-primary: 3906769d252ae50b993d540315096a1d082b0a8bd5c9440163bdc7a710798bf8

All actual native modes kept, full quadratic products evaluated independently by projected rotational and advective forms on larger grids. Complete paired-transport identities, moving stock derivatives and signed net square all verified numerically. Max absolute errors across 12: native U,Z,A replay 2.44e-16; divergence 4.64e-17; nonlinear energy 6.16e-17; complete triad pairing 1.39e-16; stock chain rule 3.89e-16; partition derivative 5.56e-16; partition motion 1.49e-16; sharp net total identity 6.67e-16; high joint square 4.47e-14. Full Leray projected advective-vs-rotational relative H² discrepancy 3.89e-13. N64 full N omitted by native receiver set only 7.98e-12 relative H² at 1.50, measured not ignored. The old strict trajectory controls are inherited, not replaced by this audit.

## Signed data (N64, same actual states)

The actual remaining sharp combination is (r_m=F_{mid}+F_{l}-R_{N,l}-2νc). Smooth diagnostic enlarges the middle by using support-compatible endpoint tapers, so it has a different remaining signed combination. The differences are physical terms redistributed by the mask, not a contradiction.

| t | sharp r_m | w sharp r_m | smooth enlarged r_m | smooth middle stock derivative |
|---:|---:|---:|---:|---:|
| 0 | +0.000664247542 | +0.000663981123 | +0.001464151841 | +0.000009083352 |
| .60 | +0.006510857665 | +0.005836453368 | +0.195766167754 | +0.476456108118 |
| 1.20 | -0.212209805454 | -0.152385583795 | +0.007250436949 | +0.281452443076 |
| 1.50 | -0.160750253327 | -0.103820415089 | +0.002648975527 | -0.264621718764 |

At t=1.50: lower cutoff 1.883264277662, upper 4.233620556387 (squared-frequency). Sharp middle R_N=-0.160582165551, actual signed viscosity +0.000257889225; it is **positive**, not a negative damping due to d(λ). Smooth middle actual R_N=+0.002967822131, signed viscosity +0.000109336115, migration +0.180054560686, denominator term -0.447753437696, giving s_m′=-0.264621718764. Smooth middle derivative turns negative, but surviving enlarged middle combination stays positive at all four snapshots. This is precisely why actual migration and denominator terms must remain in the history. At .60 migration +.5877424 vs actual net +.1961573; at 1.20 migration +.6509326 vs actual net +.00760004. No interval sign guarantee between snapshots.

The t=1.50 smooth high joint square consists of -63.369261524771 plus +63.657230194371, net **positive** +0.287968669600. Its large negative square cannot be used alone as braking. No extra viscosity spent. Whole current (F=(\log UQ)'=+0.513669084307), distinct from the old C12 augmented scalar F=-533.9667; these are not the same functional.

At these four times same-sign residual results agree in three lanes. Sharp negative late snapshots are not proofs that the full signed integral over every subsequent record has finite upper bound. Smooth stock decrease is not a proof of sharp source decrease either. The audit provides actual mechanism evidence and an exact local identity, but no uniform fixed-data time estimate of migration/normalizer/source covariance, no cumulative deficit across an unbounded sequence of records, and no global R³ result.

**GLOBAL REGULARITY — OPEN. ¾D₃ untouched.**
