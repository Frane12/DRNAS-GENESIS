# Completed exact GMP recenter comparisons (periodic H1 only)

| lane | accepted segments | certified time | E upper | X upper | represented final modes | algorithm wall seconds | peak RSS KiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| enrich0 | 8 | .0347 | 4.144706279e-6 | 2.2202041217e-5 | 684 | 36.980 | not recorded |
| enrich128 exterior only | 8 | .0587 | 3.756563694e-6 | 2.1429775376e-5 | 1580 | 121.102 | not recorded |
| promotion128 heat-only | 6 | .0560 | 3.057102409e-6 | 1.5272962844e-5 | 1260 | 49.641 (process 50.27) | 325496 |
| promotion128 forced tail | 6 | .0563 | 3.069420721e-6 | 1.5238792043e-5 | 1308 | 61.767 (process 62.52) | 332088 |
| full no-drop GMP | 1 | .0100 | 4.92363044e-7 | 1.660499093e-6 | 684 | 82.654 | not recorded |
| legacy packed2 | 2 recentered + terminal | .0117 | 2.906295306e-6 | 8.601473222e-6 | terminal center not admitted | 1483.549 | not recorded |

Sources: enrichment run 51846150235, no-drop GMP run 51846246361, promotion/forced run 51846463330, packed2 run 51844715976. Each accepted segment's full exact log records are preserved in companion JSON. Independent rational continuity check verifies time boundaries, carried E/X, hash links, h-proportional endpoint jump cap, jump addition, and zero omitted selection tail for the retained lanes. 397 checks across these six lanes, with actual terminal scope separately indicated. No claim is made for omitted residuals: full no-drop reference explicitly stops before additional interval at 47,965,246-byte scalar packing requirement >33,554,432-byte cap. No physical stop occurred.

The dynamic promoter first moves 16 existing heat modes unchanged into the active class and adds 112 new zero modes. Exact exterior nonlinear forcing H1-square falls 1.9431991298750016e-9 to 3.4934891475977898e-12 (about 556-fold). Subsequent heat-only promotion moves 16 and then 32 existing tail modes; all tail modes are active by the fourth segment. The forced-tail variant has 48 remaining heat/forced modes on second segment, with exact q_n H1 squares 1.18649e-12, 8.04890e-8, .000634532; all become active by next segment. Hence the forced-tail experiment does not establish a sustained advantage of Duhamel on a persistent tail. Its final t is only .0003 longer than pure promotion at comparable X but process walltime is ~24% higher and peak RSS ~2% higher.

The best measured certified time per process wall second among actual comparable completed lanes is pure dynamic promotion (0.056/50.27≈.001114), forced promotion (0.0563/62.52≈.0009005), no-enrichment (0.0347/36.980≈.000938), and exterior-only enrichment (0.0587/121.102≈.000485). Cross-run timing is indicative rather than controlled hardware optimization. A sensible next tested configuration is degree3, threshold1e-9, promotion budget128, pure heat-tail, adaptive exact source ranking. Explore different promotion budgets and local order under same cumulative X guard, without declaring any globally optimal setting.

These are certificates of H1 approximation for the same periodic unforced solution with carried history, not pointwise pressure event, not universal R3 regularity. R_rem open; no dissipation reserve reassigned.
