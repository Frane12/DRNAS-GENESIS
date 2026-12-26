# CAUSAL HIGH-FREQUENCY: accepted t=.045 checkpoint continuation

The initial state is the exact hash-verified N128 Fourier polynomial from 8778344f9c4119671d12e3ea5d98e2eb845f0311 (SHA256 b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c). ν=10⁻⁸, periodic full three-component flow, spherical Galerkin cutoff. All data use E=||u||²/2, Z=||ω||², H=P−D=Z′/2, J′=H₊²/Z³. Historical J before t=.045 was NOT fabricated. Every subsegment restarts local J, Jr, M/L from its actual starting field; totals below add contiguous actual subsegments only. L_segment is not global record L. Spatial tests forward from the SAME saved field do not certify its earlier history.

`evolve_matched.py` represents the same real Fourier field using rFFT, with weighted Parseval, exact spherical support, and full projected quadratic convolution on an alias-free retained set. At .045 inverse reconstruction exactly matched the original full array; retained nonlinear RHS agreed relative <1e-13 with the previous full-complex implementation. Fixed primary h=.000075, control h=.0000375, identical accepted time grid on common observations; no concealed CFL clipping. Each actual RK4 stage and endpoint is guarded by tail <=1e-4; CFL ceiling .2. Every stored output has a paired immutable NPZ and JSON with verified hash, then atomic progress JSON. `compare_matched.py` compares common accepted times only, including Fourier norm errors. No target is reported as reached unless terminal metadata confirms it.

## Matched forward trajectory through real N128 resolution limit

| mesh/h | last accepted t | H | tail | reason |
|---|---:|---:|---:|---|
| 128 / .000075 | .050175 | 18960.40430976944 | 9.918507474e-5 | next stage2 gate |
| 128 / .0000375 | .050175 | 18960.404309772195 | 9.918507476e-5 | next stage4 gate |
| 160 / .000075 | .050175 (common comparison) | 18960.406340867692 | 6.918584760e-7 | accepted, NOT gate |

J over .045→.050175: primary .000165374599214774; half .000165374643018601; N160 .000165374607404944. N128 full H relative temporal discrepancy ≤1.453e-13, max H²-norm field difference relative 1.853e-12 over common samples. Quadrature discrepancy of J is about 2.65e-7 relative. N160 forward comparison to .0495 H relative ≤6.483e-8, D relative ≤1.078e-7, and H²-norm field relative ≤7.986e-4; at .050175 H relative difference 1.07124e-7. The small integrated/low-order discrepancies do not constitute a continuum proof.

## True raw evolution, separate from normalization

The archived direct geometric-pressure diagnostics use fixed ε=δ=.1348250064. K20 snapshots at every accepted output and K31 padded 192³ selected snapshots are **filtered polynomial tangent checks**, not full unfiltered exact values of the nonlinear rational stock. Cutoff and grid convergence need separate accounting. K31 retains 99.9754% of D at the gate; K20 retains 99.0036%. The J and H entries from those filters are not substitutes for full-field J/H. At .045 / .048 / .0495 / .050175 respectively:
- raw stock: 406.7743093 / 419.6242873 / 426.2472123 / 429.2718212
- raw derivative: +4196.52647 / +4368.66669 / +4457.88568 / +4498.97980
- actual plane term: +3016.61376 / +3282.03165 / +3421.05378 / +3485.09326
- material pressure term: +1605.66689 / +1557.50979 / +1527.43226 / +1512.73987
- axial cubic: −677.59429 / −699.24272 / −708.64470 / −712.57460
- normalized derivative: −.00210612 / −.00207663 / −.00205578 / −.00204516.

All sampled K20 raw rates positive; no confirmed physical discharge. K31 half-step gate raw derivative +4498.9798016132 agrees with primary. The weakening material-pressure source and stronger negative axial term do **not** balance the increasing positive plane term. Exact (for polynomial) full Fourier H′ tangent at primary .050175 on 168³ (>4K) is +546837.6269977385; strain +395274.0357984762, pressure +151563.6656058871, viscous production −.02629423, D′+.04811240, signed reconstruction residual 1.16e-10. Do not equate P′ pressure term with raw material pressure term. An independent pressure L² symbol check residual is 5.82e-11 absolute.

At .050175 N160 was interrupted by exit137 during overlapping memory-heavy diagnostic tasks, not by spectral limit. Every accepted result above survived. Its further continuation restarts exactly from saved .050175 field; no interpolation or guessed ledger. Higher 224³ raw diagnostic attempts exited137; this is a resource failure, not a physical event or evidence of convergence. K31 and K20 checks remain qualified.

## Reproduce / restore
Restore a compact Hermitian half-array archive by joining its numbered parts, validating SHA256 and running `python pack_checkpoint.py restore FILE.npz RESTORED.npz`; the original full coefficient byte SHA is verified and the exact native NPZ was reproduced bit-for-bit in a test. Original paired metadata is retained within the compact archive. For a continuation (new local ledger), use the exact restored NPZ SHA as --anchor-sha with its paired JSON metadata. For original .045 state omit --anchor-sha (pinned hash). Example:
```
python evolve_matched.py --anchor original_t045.npz --out N128 --n 128 --dt .000075 --every 10 --T .0495
python evolve_matched.py --anchor original_t045.npz --out N128half --n 128 --dt .0000375 --every 20 --T .0495
python evolve_matched.py --anchor original_t045.npz --out N160 --n 160 --dt .000075 --every 10 --T .0495
```
Then use exact last accepted state hash and paired JSON to start next segment. `audit_full_tangent.py` pads to >4 cutoff for signed full polynomial tangent. Geometric checks use the previous geometry_pressure/geom_pressure_reserve.py. Run memory-intensive audits serially; never discard an accepted state just because an audit or subsequent execution exits.

The independent continuum proof of the bound for **whole signed raw stock record blocks**, pressure transport cancellation, and explicit scaling obstruction is in ../../CAUSAL-RAW-STOCK-BUDGET.md (depending on folder placement, repository ns_sat_optimal_recharge root). Generic active HF source, physical discharge of this extreme witness, and global regularity stay open.

### Recovered N160 beyond the N128 gate
Exit137 did not erase the accepted point: restart from the exact paired N160 t=.050175 checkpoint reached t=.051525 (18 accepted fixed steps), H=19712.18360221367, Z=2277.7196785899305, tail=1.844002044e-6 (<1e-4). The contiguous N160 local J from .045 to .051525 is .0002095893186535469, energy-clock loss ν∫Z dt=.0000001407317023. No new episode or down-crossing. The raw K31 comparison at .050175 gives N160 +4498.97979967993 versus N128 +4498.979801612761 (relative ~4.30e-10). At .051525 K31 retained D fraction .99962315 and raw stock 435.40545498, raw derivative +4583.20891827, normalized derivative −.00202177426; plane +3616.06003, material pressure +1481.34524, axial cubic −719.88377. Still no physical discharge. N160 is a spatial check on local continuation; this is not a converged entire history or singularity certification. The failed 224³ diagnostics are excluded from accepted results.
