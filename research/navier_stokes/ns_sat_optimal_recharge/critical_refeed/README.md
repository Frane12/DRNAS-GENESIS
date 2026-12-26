# NEMESIS rank3 critical-product initial activation and bounded refeeding search

This is a numerical research audit on T³=(R/2πZ)³ of the full unforced incompressible 3D NS dynamics, not a proof of global regularity, not a proof of recurrence, and not an R³ singularity computation. H=P−νA=Z′/2, U=2E, Q=UH/(νZ²), K=H−νZ²/U. K>0 iff Q>1.

## Initial rank3 field

The six positive Fourier representative wavevectors and complex coefficients (spatial-average norm, negative modes exact conjugates) are:

| k | real | imaginary |
|---|---|---|
| (1,0,0) | (0,1,0) | (0,1,-3) |
| (0,1,0) | (2,0,-1) | (2,0,1) |
| (1,1,0) | (2,-2,-2) | (4,-4,4) |
| (0,0,1) | (1,-2,0) | (-2,-3,0) |
| (1,0,1) | (2,1,-2) | (4,-1,-4) |
| (1,1,1) | (-2,4,-2) | (-6,4,2) |

These have U=442, Z=966, A=2334, P=134. Wavevectors span R³ and each mode is nonzero. Integer-plane audit: maximum energy in any rank-2 plane through origin is 316 out of U=442 (plane k_x=k_y); at least 126/442 exceeds any one such plane. This is genuinely rank3 support, not a tiny off-plane perturbation of a 2.5D field.

## Matched numerical initial activation

ν=737/11670. Exact H(0)=−67/5<0, Q(0)=−85969/855393<0, K(0)<0. Full projected Lamb nonlinearity evaluated as dealiased pseudo-spectral convolution on each step (componentwise |k_i|<N/3), all resolved generated modes evolved; standard explicit RK4. No forcing, no independent tensor assignments and no artificial restriction to initial Fourier support. Monitor high-shell enstrophy fraction above N/4, energy and enstrophy budget residual, incompressibility and nonlinear energy conservation. E′=−νZ, Z′=2H, J′=H_+²/Z³ evaluated at RK4 stages.

| N | dt | first H>0 sample | first Q>1 sample | Q at t=.006 | max high-shell enstrophy fraction |
|---:|---:|---:|---:|---:|---:|
| 24 | 0.0002 | 0.0002 | 0.0016 | 4.094036339921555 | 1.223103e-12 |
| 32 | 0.0002 | 0.0002 | 0.0016 | 4.094036339921590 | 2.699982e-17 |
| 32 | 0.0001 | 0.0002 | 0.0016 | 4.094036339995428 | 2.700043e-17 |
| 48 | 0.0001 | 0.0002 | 0.0016 | 4.094036339995426 | 1.722554e-26 |

All four runs complete t=.006, agree on the negative-to-positive H switch and K crossing. N48 dt=.0001 gives final H=550.4220478542512, K=415.9772109882291; energy residual ≤3.1269431488567534e-13, enstrophy residual ≤9.21707155043805e-13. The matched refinement strongly supports a real initial critical activation. This does **not** show a second activation after an earlier positive episode. It also does not give a rigorous continuum numerical error interval.

## Independent exact one-crossing argument

Same field at ν*=14807/491196 has exact Q(0)=1 and Q′(0)=947315241647699/639797648679>0, H(0)=5210121/81866>0. Full initial-time jet uses all generated frequencies (rational Fourier, projected advective/Lamb matching). By standard local smooth well-posedness and continuous dependence on ν in a compact interval about positive ν*, some rational ν>ν* sufficiently near has Q(0)<1 and Q(t)>1 for a positive finite t, since Q(t)>1 for the ν* solution at sufficiently small t. This establishes existence of an actual K<0→K>0 transition (with H positive near t=0), but not the stronger second refeeding requirement or any cumulative bound. Exact jet recorded in `critical_exact.json`; recompute using prior `quadratic_jet.py`.

## Bounded adversarial refeeding screen

Define a hysteresis positive episode by Q>1.01, negative by Q<.99; ignore neutral interval. Genuine attempted refeed requires successive positive, negative, positive states in one trajectory. Screen gate stops the trajectory as soon as high-shell enstrophy fraction exceeds .002, so incomplete runs are not lifecycle information. Time step .001 is prospective screening and not refined evidence. Extended original-field screens at N24 and N32 tested these bounded conditions:

| N | ν | last t | max Q | Q last | signed episode states |
|---|---:|---:|---:|---:|---|
| 24 | 0.0631534 | 0.058 | 22.6860 | 22.6841 | −→+ GATE_STOP |
| 24 | 0.100000 | 0.059000000000000004 | 13.5323 | 13.5036 | −→+ GATE_STOP |
| 24 | 0.250000 | 0.063 | 4.19457 | 4.03008 | −→+ GATE_STOP |
| 24 | 0.500000 | 0.07200000000000001 | 1.17653 | 0.794583 | −→+→− GATE_STOP |
| 24 | 1.00000 | 0.122 | -0.225174 | -1.11488 | − GATE_STOP |
| 24 | 2.00000 | 0.15 | -0.814716 | -1.28547 | − COMPLETE |
| 32 | 0.450000 | 0.106 | 1.50370 | 0.124908 | −→+→− GATE_STOP |
| 32 | 0.500000 | 0.115 | 1.17657 | -0.293022 | −→+→− GATE_STOP |
| 32 | 0.550000 | 0.127 | 0.911755 | -0.650752 | − GATE_STOP |

Twelve additional rank3 integer coefficient phase/amplitude variants (six random perturbations of original field and six independent grid draws) were screened prospectively at N20 for target t=.2. Viscosities scale with rms initial velocity. Every trajectory hit gate before t=.067; none exhibited a genuine +→−→+ sequence before gate. These are **incomplete bounded screens** not exhaustive testing or UNSAT claims. Even the refined initial activation does not imply a second pulse.

The exact initial critical jet and dealiased full-flow data are archived. No Boolean SAT solver was used to decide a numerical trajectory, and no CDCL is involved. Prior exact Q-jet CNF certification remains separate.

## Further bounded continuation and different physically admissible rank3 family

Original field at ν=.45 and .5, N48, dt=.001, target t=.2, same .002 tail gate. Both completed; no further threshold reactivation.

| ν | max Q | Q at t=.2 | state sequence | maximum tail |
|---:|---:|---:|---|---:|
| 0.45 | 1.503698227858352 | -1.0229705391979196 | −→+→− | 0.0006006596038863356 |
| 0.5 | 1.1765651694219608 | -1.058271681000574 | −→+→− | 0.00030969349115050416 |

Numerical initial decline event times closely agree with N32 on their common time interval, but these extended runs did not undergo independent time-step halving. We do not certify longer-time dynamics based solely on one N48 grid; full output data retain budget and tail diagnostics.

A further distinct physically admissible rank3 family starts from exact ABC Beltrami equilibrium with A=B=C=1 on axis fundamental modes, perturbed by three small rational oblique wavevectors; all six positive representatives are active. Eight fixed seeded phase/amplitude variants, N20 dt=.01, viscosities .0005–.008 were screened to target t=3 with .002 tail gate.

| ID | ν | last t | max Q | state sequence |
|---:|---:|---:|---:|---|
| 0 | 0.0005 | 0.96 | 115.773 | −→+ GATE_STOP |
| 1 | 0.001 | 0.99 | 52.2685 | −→+ GATE_STOP |
| 2 | 0.002 | 1.1 | 22.5309 | −→+ GATE_STOP |
| 3 | 0.004 | 1.1400000000000001 | 7.02043 | −→+ GATE_STOP |
| 4 | 0.001 | 0.77 | 128.499 | + GATE_STOP |
| 5 | 0.002 | 0.87 | 53.0332 | + GATE_STOP |
| 6 | 0.004 | 1.03 | 11.9027 | −→+ GATE_STOP |
| 7 | 0.008 | 1.21 | 4.34088 | −→+ GATE_STOP |

All eight hit gate before t=1.22 and no observed +→−→+ occurred; this is incomplete screening of a new near-equilibrium family, not evidence that refeeding is impossible. The full bounded adversarial search now contains original-field viscosity extensions, twelve amplitude/phase variants and eight ABC perturbations, with **no second critical-product activation yet verified**. The strong matched initial activation and exact near-threshold one-crossing result are retained separately.
