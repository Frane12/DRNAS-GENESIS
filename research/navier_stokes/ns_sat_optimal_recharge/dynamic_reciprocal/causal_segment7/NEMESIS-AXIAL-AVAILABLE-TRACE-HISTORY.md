# Complete available native axial trace history (not every accepted state)
Original run 51824714784 spatial-half-N48, job 160219508629, t=0 to .5615 (2246 accepted steps; 58 archived observation rows); adaptive n=48→64→80→96→128. Native continuation run 51829975199 spatial-N192 job 160236293594 uses exactly parent t=.5615_N128 checkpoint u SHA a5ffd187... paired position SHA 0f9c6dce..., embeds unchanged modes into N192 (new byte hash a0756d47...); 3100 cumulative steps to .66825, 12 rows, shared handoff counted once. Combined 69 actual stored trace observations; original source saves checkpoints every .05 plus pre-refine and final, not all steps.

Critical signed components restored on old trace from rawPressure/rho^3, rawViscosity/rho^3, rawAngular/rho^3, radial=3bScrit. The same representation on both old/new trace gives pointwise residual <=1.43e-14. Gamma viscosity remainder derived from grad_rate minus pressure/self and diffusion from viscosity plus known true grad loss (2W). On later rows direct viscosity additionally separately logged. This reconstructs the known local tracked pair, not original global R_rem or all shells.

Sparse *numerical trapezoid* on uninterrupted t=0→.66825:
- Gamma': pressure -37.2046703202, deformation +32.6876044107, actual direct viscosity -0.1649530279 = net -4.6820189374; true gradient-loss integral 0.02359428386 and diffusion -0.14135874403.
- Actual Delta Gamma = -4.66554080845, sampled integration discrepancy -0.01647812891.
- Scrit': pressure +4.22716000898, viscosity -0.02911359149, angular ~0, radial +23.2064373902 = +27.4044838077.
- Actual Delta Scrit = +27.4027940463; sample integration discrepancy +0.00168976138.

Independent original N48 dt=.0005 vs .00025 to .5615: net gradient integral differs 2.5744e-5, critical integral differs 6.0913e-6 (both same .01 observation spacing). Independent N160 dt=.000125 vs .0000625 from common .5615 handoff to .64: gradient integral -2.03508640324 vs -2.03508597020, critical +6.84996308084 vs +6.84996307831; both sparse time integration discrepancies ~3.3e-4 and ~2.0e-4 respectively. Hence integrator step agreement alone cannot certify quadrature; dense native prefix replay separate. No R_rem closure, no D3 allocation.
