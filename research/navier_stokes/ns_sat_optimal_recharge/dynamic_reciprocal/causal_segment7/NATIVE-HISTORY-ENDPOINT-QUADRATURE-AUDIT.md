# Native history ledger: endpoint closure and quadrature requirements
26 Dec 2026. Independent re-read of direct archive 3d8fc41148a5c1f22101518feab61b2498da3d2f. Four identical native field and material pair hashes, on original axial N192 trajectory. No new solve in this check. Do not equate pair Γ,W with actual full-h critical source.

## Numerical check (four states only)
```json
{
  "rows": [
    {
      "t": 0.5615000000000001,
      "Gamma": 16.890573209169403,
      "W": 0.0325000093026088,
      "dGamma": -24.094088422497524,
      "dW": 0.0063992758552350185
    },
    {
      "t": 0.6000000000000001,
      "Gamma": 15.922316259352556,
      "W": 0.03230854507740882,
      "dGamma": -26.051590376866578,
      "dW": -0.0161085141182667
    },
    {
      "t": 0.6500000000000001,
      "Gamma": 14.583359759639825,
      "W": 0.030858111324630483,
      "dGamma": -27.29433531713962,
      "dW": -0.04188147123688436
    },
    {
      "t": 0.6682500000000029,
      "Gamma": 14.084459191549582,
      "W": 0.030012984632628328,
      "dGamma": -27.433373023224686,
      "dW": -0.04984910029520081
    }
  ],
  "checks": {
    "Gamma": {
      "delta": -2.806114017619821,
      "trap": -2.7983427978438145,
      "defect": 0.007771219776006699,
      "abs_relative": 0.0027693884593464734
    },
    "W": {
      "delta": -0.0024870246699804748,
      "trap": -0.002473693935672541,
      "defect": 0.000013330734307933668,
      "abs_relative": 0.005360113419396972
    }
  }
}
```
The difference is signed quadrature minus observed endpoint change, not a certified error estimate and not independent temporal convergence. A small net closure error can hide cancellation of errors in individual terms. Need dense same-history diagnostics and independent temporal resolution. The existing N192 snapshots are t=.5615,.600,.650,.66825; no invented intermediate fields. P4 exact error carry is separate.

## Exact material time identity (DOKAZANO)
At a fixed pair of material labels, for original smooth solution:
 ΔΓ=∫[T:F+νΔ_XΓ−2W]dt,
 ΔW=∫[νΣ_i T_i:(∂_iF−J_i)−ν²|∇²_XT|²+νΔ_XW]dt.
Transported particle positions must be those of that same field. Viscous reaction −2W and redistribution νΔΓ distinct. For global actual kθ weights include the endpoint change and the D₂(kθ)+νΔ_X(kθ) exchange from the complete-loop audit; local diagnostic alone is insufficient.

For any smooth signed rate f on an interval [a,b], let h=b−a. Exact trapezoid error
 ∫_a^b f−h(f(a)+f(b))/2=−(1/2)∫_a^b (s−a)(b−s) f''(s) ds.
Proof two integrations by parts; hence ≤h³ sup|f''|/12 in absolute value. For Γ′ and D₂W, f'' requires third total material derivatives of Γ and W (including actual Poisson and all transport). Bounds must be on the WHOLE interval, not sampled maxima. For computed endpoint rates with rigorous errors ε_a,ε_b add h(ε_a+ε_b)/2; for the measured endpoint difference add both endpoint storage errors; carry errors from t=0. Sum accepted intervals with nonoverlap. If using a sharp gate for a rate, first split at its switch points or explicitly bound unresolved boundary brackets; no smooth f'' assumption across jumps.
These facts give a genuine test and exact error criterion, not a claim that the requisite uniform derivative bounds are available on the N192 path.

## Radial quadrature with discontinuous ownership
At each fixed x,n and time, keep actual integrand and radial kernel (including radial measure). If all mask transitions are rigorously isolated into disjoint radial subintervals B_k of lengths ℓ_k, then on smooth complementary pieces quadrature can be validated piecewise; contribution of unresolved B_k bounded by Σℓ_k sup_{B_k}|integrand|, including full opposing signs before applying error bounds. For source predicates whose inequalities are interval-certified throughout a panel, apply exact owner selection; otherwise subdivide or carry full range for that panel. GL3/5/7/9 comparison and adaptive estimates are numerical convergence diagnostics only absent these enclosures. Mask parameters that change with time and historical pair minima must come from actual accepted states, not recalculated with a reset or substitution M=Z. Different stock densities need the actual signed jump formula, not the sum of unrelated Γ,W and Hessian terms. 
No uniform cumulative bound on the unweighted critical remainder is obtained from these quadrature checks. Original reserved 3/4 D3 not touched.