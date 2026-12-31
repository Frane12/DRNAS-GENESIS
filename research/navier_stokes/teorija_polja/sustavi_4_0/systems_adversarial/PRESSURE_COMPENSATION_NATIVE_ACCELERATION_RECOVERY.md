# Native signed acceleration recovery on the adverse 3D datum

Continuation of f6ecf142 and 4cd148b4, physics-first. Independent extraction from the existing signed80split/history.csv, not a new evolution. The separately supplied DRNAS early-signals analysis motivated the comparison. No global proof.

Native Y'=P'_conv+P'_pressure+P'_visc-D'. On the N80 half-step record, index 63 at t=.0023925080505172876 minimizes P'_conv; index 165 at .006108653119394834 minimizes P'; index 166 at .00614456490788675 minimizes Y' (still positive); index 177 at .0065389406645388354 maximizes pressure deviatoric contraction.

From index 166 through final 332 (166 consecutive sampled intervals):

| channel | at 166 | at 332 | signed change (millions) | increasing intervals |
|---|---:|---:|---:|---:|
| P'_conv | 13496253.24479724 | 36342441.20411271 | +22.846187959 | 166/166 |
| P'_pressure | -11035644.230007373 | -31755448.821908284 | -20.719804592 | 0/166 |
| P'_visc | -55836.25656196213 | -157165.13075751023 | -.101328874 | 0/166 |
| D' | 89518.86619370316 | 286605.3769667722 | +.197086511 | 166/166 |
| Y' | 2315253.892034201 | 4143221.8744801483 | +1.827967982 | 166/166 |

The pressure trace change is -11.989475323 M and deviatoric change -8.730329269 M (deviatoric rises for 11 then falls for 155 intervals). Minimum discrete delta Y' across the 166 intervals is +23.75108, algebraic increment closure max 8.91e-9. Thus convection recovers first and eventually outruns increasingly negative pressure and viscous terms and rising D' on the same history. This does not identify a continuum event between samples or prove a global causal sign.

The 12 saved spatial source/receiver matrices in f6ecf142 reveal where the deviatoric compensation resides at the sampled initial/record/end fields. They cannot be temporally integrated from such sparse snapshots. The next controlled step is time-integrating the same native projected pressure pairing along actual evolving receiver/source masks, distinguishing a fixed grid-defined threshold from a transported material label and retaining transport terms. Pressure trace/deviatoric components remain one pressure and are not extra budgets.

Reproduce from physics_singular_stress/signed80split/history.csv using numpy.genfromtxt(..., delimiter=',', names=True), argmin(Ydot), argmin(Pdot_conv_cut), argmin(Pdot), argmax(Pdot_pressure_dev) and diff of the signed columns on rows 166:333. No new simulation or ¾D₃ debit. GLOBAL REGULARITY OPEN.
