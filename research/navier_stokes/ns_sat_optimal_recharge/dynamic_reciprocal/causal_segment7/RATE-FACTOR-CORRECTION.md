# Full accepted-path rate comparison: 1:1 correction
The mixed audit's reported endpoint reaction ×2.0628840466 compared to interval mean source ×1.5659463293 uses different statistics. Their quotient is NOT the factor increase of the interval ratio. For a strict 1:1 comparison use both interval means from full_mixed_integration.json, nonoverlap_refined_history.

| interval | mean actual remaining reaction | mean source after quarter | mean ratio |
|---|---:|---:|---:|
| .06045→.06105 | .702557846754 | 13684750.1365388 | 5.1338741281e-8 |
| .06723→.06765 | 1.377146254516 | 21429584.2442205 | 6.4263787800e-8 |

Exact arithmetic on the recorded floating-point readouts: interval reaction growth ×1.96018913016; source growth ×1.56594632934; quotient ×1.25176009767, equal to growth of mean ratio. Endpoint instantaneous reaction .682157771935→1.407212385014 gives ×2.06288404664 **separately**. No exact time quadrature certification: mean reaction is trapezoidal on stored points, mean source is exact endpoint F0 change plus that measured signed debit divided by duration. Relative growth remains evidence from this finite actively growing prefix only, not future viscosity dominance. This correction supersedes the earlier mixed-statistic comparison.
