# Terminal artifact verification — rank3 visc-half N192

This audit closes the last outstanding **existing** viscous watch (no new run or extension). It compares already completed N192 ν=.05 half-step artifact 17762335308 (dt=.000125) and primary artifact 17758943244 (dt=.00025). Both are continuations from independently accepted N96 t=.08 matched lane checkpoints, not repeats from t=0. Future research focus is low ν; no new viscous campaign was started.

## Provenance and independent integrity

Half ZIP SHA256 `f14c52ae22fc43326f3bf64ce7fed9a169119ca35358e4353c6eaff81e17c02d`; primary ZIP SHA256 `ff9e40fea4268591074283f1200b1aa107fe3efe93f8c285335f2e01a5fd09cd`. All 7/7 named SHA256SUMS files in each ZIP independently stream-hashed, and ZIP CRC PASS; no unexpected names. Half parent artifact 17756418944 was separately downloaded, its exact ZIP SHA `5b2461e5bec15c3968bdb08923507af66768a5e5c85fbe674a85b43207a954de` and accepted checkpoint SHA `aeb9ae7d475081a187eda74941ed41f47fb0d9cfc5a73c309465bc24aa21c401` matched archived manifest and child report, CRC PASS, 4/4 manifest objects verified. Parent metadata n=96, cut=31, t=.08, ν=.05, J=0.0007275067775394539; exactly the declared child anchor. Primary parent report 17755538869 matches the previously independently verified manifest. The two N192 half accepted checkpoint SHA values in report equal the actual archived bytes (and primary checks also repeated).

For each accepted checkpoint (.10, .13) independently read the rFFT coefficients, recompute E,Z,A, tail_D, divergence, total energy balance. Triple-product Fourier pairing uses the existing retained velocity/vorticity and -Δu; because 3*cut=189<192, this pairing gives P without alias contamination and no projection change when paired against divergence-free -Δu. Independently computed P,D,H,K,Q agree with CSV; checkpoint t,ν,J,E_loss agree exactly. Outside-cut energy zero. No evolution performed.

## Common accepted samples only

Use Z=||ω||², E=||u||²/2, H=P-D, K=H-νZ²/(2E), Q=2EH/(νZ²). Derived K/EZ independently from saved E,Z,H. Six exactly matching accepted times .08,.09,.10,.11,.12,.13 (duplicated segment .10 row identical, counted once). Full selected quantities and absolute/relative lane differences in `matched.csv` and `verification.json`.

| t | H (half) | K (half) | Q (half) | P′ strain | P′ pressure | P′ viscosity | D′ | J |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.08 | 7716.13767 | 7427.88993 | 26.76911786 | 134384.408 | 6916.991 | -15578.357 | 28549.830 | 7.2750677754e-4 |
| 0.09 | 8676.97349 | 8324.41031 | 24.61111649 | 154556.286 | 3831.749 | -22516.783 | 41189.387 | 8.7457380083e-4 |
| 0.1 | 9602.60309 | 9170.35186 | 22.21532867 | 180565.338 | 267.850 | -32488.709 | 58297.857 | 1.0103986931e-3 |
| 0.11 | 10469.51606 | 9939.92347 | 19.76900049 | 214200.317 | -4244.517 | -46671.317 | 80377.221 | 1.1319729072e-3 |
| 0.12000000000000001 | 11252.31852 | 10605.56096 | 17.39804721 | 257730.303 | -10430.190 | -66578.936 | 107476.202 | 1.2380542299e-3 |
| 0.13 | 11926.39351 | 11140.75408 | 15.18049251 | 313863.434 | -19063.409 | -94181.873 | 139460.123 | 1.3286988802e-3 |

Max relative primary/half H 6.752535e-10, K 7.398728e-10, Q 9.163351e-10, J 3.531917e-10. These are matched temporal refinement on the two paired N192 continuations, not a continuum/interval certificate or independent resolution sweep. Tail/B_out relative comparison near machine zero is not useful; compare absolute differences (tail_D ≤6.818207829654543e-12, B_out ≤3.725750072436864e-15 on common accepted rows).

## Terminal gate, not physical shutdown

Both final eligible **saved** checkpoint times t=.13; first failed full diagnostic at t=.139 because tail_D=0.00010130793 (primary) /0.00010130798 (half) exceeds 1e-4. The failed .139 row is excluded from all accepted conclusions; no claim that unarchived .130–.139 states are certified. The "COMPLETED" segment label in report does not mean target .15 reached; both reports explicitly end at GATE. Last accepted half tail_D=3.75074657e−5. At last accepted half, H=11926.39351473>0, K=11140.75408255>0, Q=15.18049251>1, Q′=−212.50733804, H′=+61158.02878533, J=0.00132869888019. On this accepted prefix H rose 54.56%, K 49.99%, J 82.64% while Q fell 43.29%. Pressure contribution switches from +267.85 at .10 to −4244.52 at .11; negative pressure plus viscous terms are genuine relative braking contributions, but total H′ remains positive, H/K never cross negative and J continues increasing. There is no demonstrated critical-product cessation or completed lifecycle. The failed gate is a resolution stop and is not physical braking. No regularity claim.

`verify.py` reproduces the read-only verification from the two existing archive ZIPs, archived parent manifest; `verify_parent.py` verifies actual half anchor archive. No rerun or launch.
