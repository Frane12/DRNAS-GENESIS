# Higher reference partial recovery (run 52344814150)

Frozen workflow remains FAIL; reference target 0.06079715862989426 not reached, pilot not launched. No evolution was performed in this recovery. The three uploaded ZIPs were independently downloaded and SHA256-verified against upload logs. Each native terminal checkpoint's SHA256 was recomputed from contiguous Fourier u bytes and matched checkpoint metadata, native terminal history and final pressure row. Every pressure sample is pinned to its native history index, timestamp and hash. These checks do not replace full-field spatial/time matcher at equal terminal times.

| lane | actual terminal t | native states | full signed samples | terminal Z | Rsharp (Simpson) | nested relative defect | accounted absolute closure |
|---|---:|---:|---:|---:|---:|---:|---:|
| N384 primary | .05404 | 3089 | 387 | 2380.542891785005 | -70.54533898451902 | 7.83858e-10 | 7.79195e-10 |
| N384 half | .037555 | 4293 | 270 | 1825.5085693842148 | -42.95193660923424 | 3.95339e-10 | 7.00581e-10 |
| N416 spatial | .03892 | 2225 | 279 | 1861.8398257234155 | -45.23619098744563 | 1.38575e-9 | 6.99913e-10 |

Rsharp = signed pressure integral P minus moving-record Stieltjes memory B. Exact endpoint accounting is reconstructed with the same numerical corrections and nested quadrature convention from frozen source. Primary P=18.144271956569035, B=88.68961094108806, selective weighted D3h=5.875382972549121e-6, total weighted D3=8.737148581157356e-6, Rsharp/loglog=-156.72103804927303. Primary pressure P was positive at all sampled points, reaching sampled max 558.5483251377849 and terminal 334.08315119170635. All 387 sampled weighted net rates wP-memory_rate were negative, range [-1681.73357,-30.99843]. No inference between sparse nodes from signs alone. Primary Z increased throughout sampled record; initial 1348.250064, terminal 2380.542891785005 <2696.500128. Primary b0=18.22357754034287, b=66.65542742987253 (partial prefix clock, not completed-stage values). No independently validated R_net constant assumed.

## Shared-node comparisons only
- N384 dt/2 vs primary: 269 shared samples through .03752; signed integral relative error 2.252879901087924e-14.
- N416 vs primary: 279 shared samples through .03892; signed integral relative error 5.526866955510473e-11.
- Moment comparisons include U,Z,A,P,S_h,D3h. These are diagnostic comparisons, **not H² field norm comparisons**, since stored terminal checkpoints are at different times. Reference gate stays false. Primary trapezoid closure -1.3021958423564683e-4; Simpson and nested results do not give rigorous interval certification. Do not equate finite numerical agreement with a continuum or future-record bound.

## Reproduce
Download the three exact artifacts linked in the preceding FAIL report, verify their ZIP digests, unpack primary in the working directory, half in `half/`, spatial in `spatial/`. Run `python recover_higher_reference_52344814150.py` with NumPy and SciPy. It reconstructs `recovery.json` without any simulation. Failures and original immutable head are retained. The data are numerical periodic Galerkin history, not an ℝ³ proof. ¾D₃ untouched. Global regularity OPEN.
