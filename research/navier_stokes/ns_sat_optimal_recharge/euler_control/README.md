# Euler control of the same rank3 field

This is **ν=0 incompressible Euler**, not viscous Navier–Stokes. No forcing, no independent tensors. Same exact initial rank3 field1 as the quadratic brake and initial critical activation experiments (six positive wavevector representatives, all signed conjugates, same amplitudes, period 2π). U=2E=442, E=221, Z=966, A=||Δu||²=2334, H=P=134. Viscous D=νA=0. Q=UH/(νZ²), δ relative to the ν-dependent optimum, and all other 1/ν diagnostics are **undefined**, not set to zero or infinity as numerical outputs. Track H=Z′/2=P, H′ signed strain/pressure, EZ and (EZ)′=2EH, J₊=∫H₊²/Z³, energy drift, shell transfer, CFL, palinstrophy-tail fraction as a cutoff diagnostic, and nonlinear outputs outside initial and retained supports. No evidence for or against Euler/NS singularity is inferred from this finite experiment.

## Exact initial pressure/strain split

Euler vorticity and strain evolution:
D_t ω=Sω, D_t S=−S²−Ω²−Hessian(p), and Ωω=0. Therefore for smooth incompressible periodic Euler,

\[
H'=\int |S\omega|^2 -\int \omega_i\omega_j p_{ij}.
\]

The pressure is the physical pressure from Δp=−tr((∇u)²); do not substitute the Lamb total pressure. Exact rational full Fourier convolution gives independently

| term | exact |
|---|---:|
| strain | 76692 |
| signed pressure | +17624 |
| H′ | 94316 |

Both strain and pressure aid initial H growth. Other exact anchors: (EZ)′=59228 and J′=4489/225357174. The exact initial split is reproduced by `exact_pressure.py`, which uses the prior exact rational Fourier field generator and sums all pair outputs.

## Numerical method and gates

Full projected Euler w=P(u×ω) is evaluated using componentwise |k_i|<N/3 dealiased pseudo-spectral convolution and RK4. E′=0, Z′=2H, J′=H₊²/Z³ integrated at RK4 stages as an independent scalar budget. Track shell energy and signed transfer in |k| bands [0,2), [2,4), [4,8), [8,∞). At saved full diagnostic times pad to grid 2N so **all quadratic outputs** of retained field are represented without aliasing, solve physical pressure Poisson and evaluate strain/pressure. Compare H′ on reconstruction with derivative of Galerkin evolution; report their cutoff defect. Separate B_out fractions outside initial support and retained cutoff.

Prospective stopping gates: palinstrophy fraction in modes max|k_i|≥N/4 and retained ≥.002 (strict stopping once >.002), B_out retained >.002 at full diagnostic samples, CFL>0.35 using dt*umax*N/3, relative energy residual >1e−7 or relative divergence >1e−10. A first guard-hit row is recorded for diagnosis but excluded from accepted continuation; never continue through a failed resolution gate. The D-tail analogue here is only A_tail/A, **not viscous D**.

## Matched short horizon t=.006

| N | dt | H final | Z final | J final | max A_tail/A | max abs energy drift |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.0002 | 703.12047061682 | 971.01599014912 | 1.3303825153e-6 | 1.217138e-15 | 5.400125e-13 |
| 32 | 0.0001 | 703.12047062701 | 971.01599014926 | 1.3303825166e-6 | 1.217166e-15 | 1.705303e-13 |
| 48 | 0.0001 | 703.12047062701 | 971.01599014926 | 1.3303825166e-6 | 1.773657e-24 | 1.705303e-13 |

N32 dt/2 vs N48 dt=.0001 agree near machine precision. H remains positive, rises with positive total H′; pressure and strain both positive on this short horizon. Q is not computed. At final t=.006, Euler shell energy transfer T_{[0,2)}≈-142.3719555664036, T_{[2,4)}≈142.1580658197512, T_{[4,8)}≈0.21388974066555877, T_{[8,∞)}≈5.986876635431398e-9; sum≈0. True energy redistribution, not true dissipation.

Existing ν=737/11670 NS run at same initial field and common t=.006 (N48 dt=.0001, no rerun): E=220.63356563705818, Z=969.2248444065158, H=550.4220478542512, J=6.530779340446131e-7. Euler on that short horizon has more enstrophy growth and J, consistent with removing viscosity, but this comparison neither establishes long-time damping in NS nor rules out geometric pressure braking in Euler.

## Extended gated Euler N32

Target T=.08, dt=.0005, at t=.052 first palinstrophy-tail gate (0.0020563091982944526). Last pre-gate accepted sample t=0.051500000000000004: H=5418.277173254955, Z=1242.5470305800409, J=0.0003457549785222645, A_tail/A=0.0018667598695143559. No H<0 sample through gate. E drift max=2.459898951201467e-10; H′ full positive on each full diagnostic sample. Pressure begins declining after t=.02 but remains positive through guard sample; strain keeps increasing. This is not a demonstrated inviscid brake or persistent growth theorem. Stop at guard, no extrapolation.

Code `euler_control.py` accepts N, T, dt, stride of full padded diagnostics as CLI arguments. CSV files contain each saved finite-trajectory scalar and shell-band diagnostic; `*_diag.csv` contains full padded diagnostics. Summary JSON and exact pressure split retained. 

## Final spatial refinement, extended horizon, and stricter accepted scope

N64 dt=.0001 also reaches t=.006: H=703.120470627007, Z=971.0159901492592, J=0.0000013303825165940404; max A_tail/A=3.5902392058936665e-31. This confirms the N32/N48 matched short horizon without running an unnecessarily large N96. N96 and N128 below are **local quadrature only**, not time evolution.

Extended N48 dt=.00025, target t=.08, first 0.002 palinstrophy gate hit at t=.06775 (tail .00205216), last pre-gate .0675. H remains positive and increasing (guard H≈7431.924, Z≈1450.627). At full diagnostic samples pressure weakens after t=.02 but remains positive through guard (+11112.27); strain increases (+121917.45); H′ remains positive. This is a finite resolved segment, not a proof of indefinite growth or a statement about global regularity. Guard-hit values are diagnostics only.

For comparison to the stricter rank3 NS tail protocol, retrospectively cut saved Euler rows at first tail>10^-4 and exclude that row; no extrapolation:
 
| N | first strict violation | last strict accepted | H at accepted | Z | J | tail |
|---:|---:|---:|---:|---:|---:|---:|
| N32 | 0.0395 | 0.039 | 4022.3607968983083 | 1124.759570558193 | 0.00017760884196917965 | 0.00009103369071960167 |
| N48 | 0.05475 | 0.0545 | 5770.617819379882 | 1276.1105602147331 | 0.000392771632132552 | 0.00009336533331319006 |

Common strict Euler time t=0.039: relative N32/N48 differences H=1.8648914041285747e-7, Z=3.0117305906956012e-9, J=5.106775619514303e-8. Use the common interval for matched resolution statements. The looser .002 stopping gates were fixed prospectively for Euler; the stricter cut is a retrospective audit of saved samples, not a rerun or extension. No H<0 occurs before either strict cut.

## Matched archived NS comparison (no interpolation)

Same rank3 initial field, exact saved timestamps, archived low viscosity ν=67/116700 and ν=.05 controls from `research/navier_stokes/ns_long_brake_capture/rank3_48.csv`, `rank3_96.csv`, `rank3_visc48.csv`, and `rank3-refined-accepted-audit/accepted.csv` in the same research branch. The CSV provides numerical accepted samples, not rigorous error intervals.

| lane | t | H | EZ | J | strain | pressure | H′ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Euler N48 dt=.00025 | 0.03 | 3074.623363 | 234469.5265 | 9.06240673e-5 | 85302.28244 | 17819.33470 | 103121.6171 |
| NS low N48 | 0.03 | 3072.036996 | 234428.1526 | 9.04681444e-5 | 85287.72592 | 17815.75076 | 103030.7107 |
| NS .05 N48 | 0.03 | 2851.959372 | 230897.0978 | 7.76125139e-5 | 84045.53482 | 17510.05186 | 95429.71259 |
| Euler N48 dt=.00025 | 0.05 | 5244.975788 | 271068.1949 | 3.23094322e-4 | 99920.90578 | 15071.86329 | 114992.7691 |
| NS low N48 | 0.05 | 5239.485190 | 270974.0757 | 3.22615536e-4 | 99885.43177 | 15065.53725 | 114778.1563 |
| NS low N96 | 0.05 | 5239.485190 | 270974.0757 | 3.22615536e-4 | 99885.43177 | 15065.53725 | 114778.1563 |
| NS .05 N48 | 0.05 | 4780.228089 | 263023.8674 | 2.82869018e-4 | 96894.55098 | 14532.74979 | 97363.76845 |
| NS .05 N96 | 0.05 | 4780.228089 | 263023.8674 | 2.82869018e-4 | 96894.55098 | 14532.74979 | 97363.76845 |

All these specific rows satisfy tail≤10^-4 in their own grids. t=.03 is within common Euler strict refinement horizon; t=.05 is within N48 strict accepted horizon but beyond N32 strict horizon, so the latter is a same-timestamp cross-physics comparison, not a spatial convergence claim for Euler on t=.05. Both NS N96 t=.05 controls agree with N48 values at their checkpoint. Pressure and strain remain positive in every compared sample; signed viscous P′ and D′ are retained in `matched_comparison.csv`. The Euler values are slightly higher than low ν, and at t=.05: H is about 9.72% higher than ν=.05, J about 14.22% higher. This is expected finite-time viscous influence, not an explanation of eventual J stabilization.

Exact initial full NS derivative for this same field:
\[
H'(0;\nu)=94316-2332\nu+12060\nu^2.
\]
The degree-2 polynomial follows from w=b−νa and the differentiated quadratic nonlinearity. Independent rational replay verifies six sampled viscosities; all match, including ν=0 and the two NS controls. Pure heat comparator (not NS or an artificial pressure-off nonlinear simulation) has
\[
E_{heat}(t)=39e^{-2\nu t}+102e^{-4\nu t}+80e^{-6\nu t},
\]
\[
Z_{heat}(t)=78e^{-2\nu t}+408e^{-4\nu t}+480e^{-6\nu t},\qquad
H_{heat}=-\nu(78e^{-2\nu t}+816e^{-4\nu t}+1440e^{-6\nu t}).
\]
At ν=0 heat is static, whereas actual Euler has nonzero nonlinear redistribution and enstrophy growth.

## Local physical-space energy transport (coupled pressure, not an altered evolution)

For a smooth incompressible periodic Euler solution e=|u|²/2,
\[
\partial_t e=u\cdot u_t=-u\cdot\nabla e-u\cdot\nabla p=-\nabla\cdot[(e+p)u].
\]
Both the advective and pressure integrals vanish exactly by divergence-free periodic integration by parts; each is a local signed redistribution. They are not separate energy losses, and no "pressure off" dynamics are simulated. The source pressure is the physical Poisson pressure as above.

The exact finite Fourier initial field is evaluated on quadrature grids N=32,64,96,128; all input and generated low modes fit unaliased. The positive/negative spatial rates involve sign clipping, so their integrals are refined numerical quadratures, not exact rational numbers. The local rate obtained by multiplying projected full Euler RHS by u matches the decomposition pointwise; a separate divergence-of-flux test is also checked.

| quadrature N | advective positive rate | pressure positive rate | combined positive rate | combined negative magnitude | mean net rate | opposing component signs (volume fraction) |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1088.4825184 | 500.04275573 | 1047.8315087 | 1047.8315087 | 5.68434e-14 | 0.59051514 |
| 64 | 1088.5414850 | 499.97880672 | 1047.9242107 | 1047.9242107 | -5.68434e-14 | 0.59008408 |
| 96 | 1088.5295800 | 499.98091840 | 1047.9038831 | 1047.9038831 | 0.00000e+0 | 0.59000990 |
| 128 | 1088.5316158 | 499.98187059 | 1047.9043832 | 1047.9043832 | -5.68434e-14 | 0.59000969 |

N128: gross local positive rate/E≈4.741648792579412; combined L¹ rate is 34.03238989405126% below the sum of component L¹ rates; max pointwise discrepancy direct Euler vs local split 2.9103830456733704e-11; max flux divergence discrepancy 1.8585524230729789e-9. This quantifies conservative spatial energy transfer ("dribbling"): substantial local loss is balanced by local gain elsewhere with total E conserved. It is not the same observable as signed spectral shell transfer and not a universal regularity mechanism. At this same instant signed pressure contribution to H′ is **positive**, so local energy cancellation is not automatically enstrophy braking.

All code, exact source vectors, gates, temporal CSVs, full pressure/strain diagnostics and local quadrature outputs are reproduced here. No large additional trajectory was started after these bounded runs.
