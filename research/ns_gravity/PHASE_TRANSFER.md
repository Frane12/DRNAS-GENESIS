# NS-GRAV-08 — vortex dance, phase and energy redistribution

No new runtime. Existing CORE symbolic route and independent unforced NS control are used. Fourier modes are not individual material vortex tubes. The term resonance is not asserted in the wave-resonance sense.

## Exact initial triad

On [0,2pi]^3 take k=(1,0,0), p=(0,1,1), q=k+p=(1,1,1). Positive Fourier coefficients are a*(0,1,1), b*(1,1,-1), exp(i phi)*c*(1,-2,1), and negative coefficients are conjugate. At phi=pi/2 the nonlinear pair-energy rates derived from the projected convection convolution are (-2abc,-8abc,10abc). With unit initial pair energies a=1/sqrt(2), b=1/sqrt(3), c=1/sqrt(6), rates are (-1/3,-4/3,5/3)*sin(phi). Sum=0; enstrophy rate from nonlinear transfer =2*sin(phi). Viscosity nu=.03 adds -2 nu |k|^2 E_k to each energy rate. The absolute phase law is for these initial real polarizations, not maintained by assumption during dynamics.

## Actual local triad experiment

Integrate the complex projected convolution retaining only ±k,±p,±q with solve_ivp, t=0..5, rtol=1e-10, max_step=.02; repeat with 1e-12 and .01. Initial E=3, Z=6 for all cases. For -90,0,+90 degrees respectively, gross exchange through q (integral |T_q|) was 4.27078977,1.04435867,4.14766605. Net exchange -0.26199486,-0.06554624,+0.22832946. Sampled sign reversals 4,4,5, sampled peak Z=6,6,6.19217261. Maximum discrepancy of modal energies across refined runs below 5.6e-11. Maximum nonlinear energy residual below 1e-15. These are numerical consistency checks, not rigorous error bounds. A truncated six-wavevector system has only two independent wavevectors; do not generalize to arbitrary 3D flow.

## Separate 3D Taylor–Green spectral experiment

Saved local runs for an unforced incompressible periodic Taylor–Green field u=(sin x cos y cos z,-cos x sin y cos z,0), positive nu=.01, 2/3 dealiasing and RK4. N=32 dt=.04 and N=48 dt=.025. Initial E=.125,Z=.375. At N=48 sampled Z max=.648531465 at t=4.8, E=.0765589. N=32 peak Z=.647171219 (difference ~0.21%). Max |omega| differed markedly (4.3768 vs 5.6731), so pointwise peaks are NOT converged. At N48 the sampled net flux into k^2>4 integrated to .0811492 over [0,10]. Energy at t=10 .02620585, enstrophy .26409551. Local stretch integral 1.900113, dissipation 2.011222, sampled trapezoid enstrophy balance error .00020416. The nonlinear energy transfer residual <3.1e-18 and agreement of physical stretching and spectral production <1.2e-16. Finite grid and finite time; no continuum proof.

The exact 3D energy identities for smooth unforced periodic flow are E'=-2nu Z, Z'=<omega dot S omega>-nu<|grad omega|^2>, where E=<|u|^2>/2 and Z=<|omega|^2>/2. A local enstrophy maximum occurs when production equals dissipation. This is not necessarily the maximum pointwise vorticity or peak of each mode. In the experiment the sampled global enstrophy peak preceded the sampled pointwise peak by 1.2 units at N48. We have not demonstrated automatic destruction of all coherent transfer events. Need phase-resolved full-mode statistics and a uniform analytical bound.

## Run
python3 drnas.py --file research/ns_gravity/phase_portfolio.json --seconds 100
python3 research/ns_gravity/audit_phase.py

The local exact and numerical triad references ran in a separate Python environment, not the complete installed DRNAS runtime. No NHC receipt or global regularity claim. 
