# Actual full Fourier adaptive scale jets (four immutable native fields)

[Actions 51848330194](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51848330194), all four success. Independent low-grid dense nonlinear preflight error 2.1316282073e−14. No finite differences: u_t and u_tt include all generated modes at sphere support 2K and 3K; stage pads listed below. Native hashes checked (extreme source uses pinned checkpoint-file SHA). The Parseval moment convention is Z=||curl u||₂² and A₂=||Δu||₂² (periodic spatial mean), E₂=||u||₂². Hence E₂′+2νZ=0 and Z′/2=H.

| t / grid | actual K | pads | Z | Z′ | Z″ | A₂ | A₂′ | A₂″ | energy identity defect |
|--|--:|--|--:|--:|--:|--:|--:|--:|--:|
| 0.56150 / N192 | 41 | 180,250 | 10.813750506 | 5.8956763856 | 3.1336307039 | 48.796667661 | 192.40826078 | 1011.5927791 | 8.396e-16 |
| 0.60000 / N192 | 63 | 256,384 | 11.042965292 | 6.0095594395 | 2.8187263477 | 57.006953492 | 235.52985949 | 1234.4235061 | 4.684e-16 |
| 0.72625 / N192 | 63 | 256,384 | 10.162736094 | 6.8171845581 | 12.179906385 | 66.233582023 | 300.35624314 | 1678.7417375 | 1.360e-15 |
| 0.07305 / N224 | 73 | 300,450 | 3451.5094279 | 73066.439533 | 2089996.4414 | 353013.23676 | 23054533.249 | 1597036733.0 | -1.099e-14 |

## Signed d jets, sampled-record conditional

d²=A₂⁻¹ + Z⁻¹M⁻². Both record branches are shown. Every sample has H>0 and Z=M_sample, with strictly positive Z′. Active record requires true continuous M=Z and no intervening higher record; that is not proven by this numerical audit. Frozen branch has M′=M″=0 at the *same hypothetical sampled M*, not a claim about arbitrary unknown true larger M. If an unknown larger prior maximum exists, its actual value must be substituted. No switching derivative inferred.

| t | d | H | H′ | active d′/d | active d″/d | active (log d)″ | frozen d′/d | frozen d″/d | frozen (log d)″ |
|--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 0.56150 | 0.1458904058 | 2.947838193 | 1.566815352 | -1.928663954 | 1.320165708 | -2.399578940 | -1.908406970 | 1.353439328 | -2.288577834 |
| 0.60000 | 0.1352194479 | 3.004779720 | 1.409363174 | -2.015053408 | 1.985775563 | -2.074664674 | -1.992951921 | 2.024587008 | -1.947270352 |
| 0.72625 | 0.1266917807 | 3.408592279 | 6.089953193 | -2.192540657 | 2.669443096 | -2.137791436 | -2.152723928 | 2.780050057 | -1.854170253 |
| 0.07305 | 0.001683086239 | 36533.21977 | 1044998.221 | -32.65391407 | 936.8275498 | -129.4505540 | -32.65373232 | 936.8253806 | -129.4408537 |

Independent second calculation via logarithmic weighted rates: with B=A₂⁻¹,C=(ZM²)⁻¹, ω=B/(B+C), r_A=(log A₂)′ and r_C=(log(ZM²))′, (log d)′=−(ωr_A+(1−ω)r_C)/2 and (log d)″=[ω(1−ω)(r_A−r_C)²−ωr_A′−(1−ω)r_C′]/2. Then d″/d=(log d)″+[(log d)′]². All eight branch computations agree within 6.54e−13 absolute; differences are roundoff. All four fields show d′<0 and d″>0, while log d curvature is negative in both tested branches. This does not imply universal positive d″: separate exact finite CORE adversarial initial fields reportedly have negative d″. Their counterexamples are not part of these four fields and remain valid; neither instantaneous sign is imposed. No continuum uniformity or pressure-source closure is inferred.

Axial native diagnostic comparisons agree Z to 7.11e−15, A₂ to 4.98e−14, H to 1.20e−12 absolute. Extreme agrees Z exactly numerically, A₂ within 1.17e−10, H within 2.92e−11. Expansion N192 comparison with separate N224 trace at same time differs ΔZ=1.74e−9, ΔA₂=1.47e−5, ΔH=1.49e−8 (cross-grid, not same field). Source remains uncomputed: point-pair pressure is not the matched scalar projection. No ¾D₃ spent.

Artifacts: [pre axial 17873455084](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51848330194/artifacts/17873455084), [post axial 17871829272](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51848330194/artifacts/17871829272), [expansion 17873490386](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51848330194/artifacts/17873490386), [extreme 17873365691](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51848330194/artifacts/17873365691).
