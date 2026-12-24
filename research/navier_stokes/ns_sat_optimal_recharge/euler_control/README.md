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
