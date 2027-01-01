# Three-axis causal temporal reconstruction of one full fluid: motion, vorticity and material geometry
2027-01-01. Frane asked for reconstruction of how the fluid evolves through all three physical axes in time. Same full unforced incompressible 3DNS. No primary energy-ledger argument; ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Exact material temporal vector reconstruction (DOKAZANO)
At every actual particle x=X(t,a) of a smooth prefix, let v(t)=u(t,X), ω(t)=curl u(t,X), A(t)=∇u(t,X), S=sym A, H=∇²p, F=Sω. All derivatives on RHS are computed in the same actual fluid and then sampled at X. Write pressure and viscous acceleration vectors p_u=−∇p, d_u=ν∆u, d_ω=ν∆ω. Exact
 X'=v, v'=p_u+d_u, ω'=F+d_ω.
Moreover D_t S=−S²−O²−H+ν∆S and Oω=0, so
 F'=−Hω+ν(∆S)ω+S d_ω.
Cancellation of S²ω here is essential; the mixed derivative is already canceled when passing from the parabolic equation to the material one. Do NOT subtract it again. Integrating exact nested time integrals on [a,t]:
 X=X(a)+(t−a)v(a)+∫_a^t(t−s)(p_u(s)+d_u(s))ds,
 v=v(a)+∫_a^t(p_u+d_u)ds,
 F=F(a)+∫_a^t[−Hω+ν∆S ω+S d_ω]ds,
 ω=ω(a)+(t−a)F(a)+∫_a^t d_ω(s)ds
           +∫_a^t(t−s)[−Hω+ν∆S ω+S d_ω](s)ds.
Each is a signed three-vector equality; historical pressure, deformation and viscosity are distinguished but not independent energy accounts. With histories for every material label, the invertible flow map X recovers the full Eulerian field on its smooth prefix. A finite selection of trajectories is only a local measurement, not full-field data. This is reconstruction from measured physical history, not a way to know future pressure or spatial diffusion from local initial data.

## 2. Three material axes have their own exact deviation equation (DOKAZANO)
Let J=∂X/∂a, with J(a)=I, J'=AJ. Differentiating and using D_t A=−A²−H+ν∆A gives the exact 3×3 Newton-type relative acceleration
 J''=(-H+ν∆A)J.                                       (T1)
Every column is the evolution of one initial basis separation; pressure Hessian and viscous gradient act on all three axes and all cross-components simultaneously. The complete matrix is the physical analogue of a tidal/deviation equation (not a general relativity fluid model). Its trace is constrained:
 tr(J''J^{-1})=−∆p+ν∆div u=tr(A²).
Together with tr(J'J^{-1})=0 this gives (log det J)''=0, consistent with det J=1. The trace of the pressure is indispensable. Cauchy–Green C=JᵀJ has exact
 C''=2J'^T J'+2Jᵀ[-H+ν∆S]J.
Deviatoric pressure can reshape the material element even while volume is preserved. Three principal stretches are sqrt eigenvalues of C, product 1, but no universal bound individually. Inherited plus fresh viscous contribution to vorticity has another equivalent reconstruction:
 ω(t)=J(t)[ω(a)+∫_a^t J(s)^{-1}d_ω(s)ds].
This comes from differentiating J^{-1}ω. It is exact for viscosity with measured neighbor diffusion; the inviscid Cauchy formula alone is not the full solution.

If one knows measured coefficient histories K=−H+ν∆A, B=−H+ν∆S, d=d_ω, h=S d_ω, one can reconstruct J and ω,F **without using their measured subsequent values** by solving the time-dependent linear systems J''=KJ and ω'=F+d, F'=Bω+h, with actual starting J,J',ω,F. This is a causal Volterra/integral description along the same material path, not linear superposition of different NS flows. K,B,d,h still depend on the whole nonlinear evolving field; pressure must be canonical, and diffusion must use surrounding particles. Their future is unclosed if given only local state.

## 3. NEMESIS actual 3D experiments (NUMERIČKI)
Use same reference states as 6c244882: pulse, irregular three unequal packets, smooth local-affine deformation. Same unforced periodic Fourier Galerkin dynamics ν=.02, t≤.2, N32/N48 and N64 for smooth linear. Seven true material labels per case: initial numerical peak, plus ±0.35 along x/y/z (no resets), RK4 stage-consistent particle motion. Sample actual fields every .01; use full pressure Hessian on padded product grid. Compare reconstructed variables by Simpson integrals from their INITIAL values to direct observed values at t=.2 for all 7 particles. Spatial truncation residual remains; also compare .02 sampling and dt/2. Max Euclidean errors per set:
|case|N|position|velocity|vorticity|F=Sω|
|---|---:|---:|---:|---:|---:|
|pulse|48|7.95e−7|6.11e−6|4.57e−5|1.06e−4|
|irregular|32|9.74e−6|1.57e−4|2.08e−3|2.90e−3|
|irregular|48|1.66e−6|1.26e−5|3.31e−4|2.73e−4|
|linear_smooth|48|2.98e−6|6.23e−5|1.29e−3|2.20e−3|
|linear_smooth|64|2.68e−8|1.11e−6|4.20e−5|9.15e−5|
N48 irregular dt/2 changes observed sample values x,u,ω,F by ≤2.47e−10 individually, errors nearly unchanged. Coarse .02 quadrature gives similar endpoint reconstruction, indicating residual mainly spatial projection. No assertion of exact continuum solution numerically.

Irregular center vorticity at final time, all signed Cartesian channels:
 initial (−.723971,−1.632577,−4.679588)
 inherited (−.791755,+.393573,+.157366)
 direct visc (+.088450,+.048778,+.152222)
 pressure memory (+.019212,+.120736,+.156623)
 visc memory (+.031654,−.018406,−.008148)
 resulting (−1.376411,−1.087895,−4.221525), direct actual (−1.376346,−1.087784,−4.221515).
The initially tagged particle weakens in norm while another peak emerges, as already seen in 6c244882. Component magnitudes can grow or shrink in different directions; only simultaneous vector sum reconstructs.

## 4. Independent reconstruction of the material geometry and response from measured coefficients
N48 irregular seven labels, integrate J'=AJ together with actual flow (det defect ≤5.67e−12). T1 pressure+viscosity two-time integral using actual J history gives max Frobenius error 3.210e−5 at .2. Center observed J:
 [[ 1.009471, 0.606707,−0.051529],
  [−0.292528, 0.866577,−0.017527],
  [ 0.264556,−0.152159, 0.946517]]
Pressure history contribution to J beyond I+tA0:
 [[−.069979,−.023175,+.014543],
  [−.002003,−.072856,−.000387],
  [+.010575,+.003436,−.036627]]
Viscous history:
 [[−.000381,−.010950,+.000644],
  [+.004555,+.001784,−.000441],
  [−.005804,+.005892,+.000623]].
All off-diagonal effects are real, not three uncoupled scalar axes. The material formula J[ω0+∫J^{-1}d] reconstructs ω with max error 3.714e−4.

A separate replay solves the ODE J''=KJ, ω'=F+d, F'=Bω+h using cubic interpolants of directly measured K,B,d,h sampled every .01; after initial time no measured J,ω,F enter the solver (only for error comparison). Max over all labels/times: J 3.18990e−5, ω 3.24807e−4, F 2.84269e−4. With sampling .02: J 3.19036e−5, ω 3.24810e−4, F 2.84446e−4. Reconstructed J determinant defect 4.46e−6, consistent with coefficient interpolation / Galerkin residual, while true integrated J determinant defect is much smaller. This is the explicitly measured finite-time physical reconstruction, not prediction outside measured history nor a certificate through singularity.

Reproducers and measured traces in local_three_axis_excitation/memory_reconstruct.py, memory_material_map.py, memory_volterra.py, trace_volterra_coefficients.json, trace_memory*.json, memory_summary.json, memory_volterra_results.json. To replay from stored coefficients: python memory_volterra.py trace_volterra_coefficients.json replay.json. To rerun full simulations invoke memory_material_map.py from the research directory containing local_three_axis_excitation, as in previous work. No artificial reset or forcing, ¾D₃ intact.

## 5. Next physical path (OPEN)
The missing global mechanism is not reconstruction once causal source histories are given. It is an independent restriction on how the **same** nonlinear fluid can regenerate K,B,d,h while its three material stretch axes and moving peaks change. Test the pressure Hessian as actual material-neighborhood deviation, follow donor/receiver migration, and seek an incompatibility of repeated peak growth with regeneration of the full three-axis matrices. Do not equate exact causal reconstruction on smooth intervals with bounded or stable continuation through a possible singularity. Both A/B and proposed external similarity adversary remain open for our audit.