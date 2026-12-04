# NS-GRAV-17 — Viscous memory of scale transfer and a NEMESIS countermodel

## Exact filtered tail balance
For smooth unforced mean-zero periodic incompressible NS with nu>0, use volume-normalized e_k=|u_hat(k)|^2/2 on the full Hermitian spectrum. Let E_m=sum_(|k|^2>m)e_k, Z_m=sum_(|k|^2>m)|k|^2 e_k, and Pi_m the signed nonlinear energy transfer into this tail. For integer m>=0, set lambda_m=2nu(m+1) and R_m=2nu sum_(|k|^2>m)(|k|^2-m-1)e_k>=0. The exact balance is E_m'+lambda_m E_m=Pi_m-R_m.

Therefore E_m(t)<=exp(-lambda_m t)E_m(0)+M_m(t), where M_m(t)=integral_0^t exp(-lambda_m(t-s))Pi_m(s)ds. This is a viscous memory of the signed input; no new physical term. The RHS is nonnegative. By the layer-cake identity Z=sum_m E_m, a sufficient continuation condition is sum_m sup_(0<=t<T) M_m(t)<infinity (each supremum is nonnegative because t=0 is included). A simpler sufficient condition is sum_m sup_(0<=t<T) [Pi_m(t)]_+/(m+1)<infinity, since M_m is bounded above by sup [Pi_m]_+/lambda_m. In particular uniform decay of positive net flux as O((m+1)^(-epsilon)), epsilon>0, suffices. This is conditional and not shown for arbitrary NS data. The signed filtered supremum is not claimed smaller than the unfiltered cumulative signed supremum for arbitrary inputs.

## Exact NEMESIS prescribed-flux cascade
This is a balance-only countermodel, not a solution or counterexample to NS. It obeys positive viscosity, nonnegative shell energies, exact global dissipation and transfer between adjacent dyadic shells, but the flux is prescribed rather than derived from the Fourier nonlinearity.

Let k_n=2^n, c=log(2)/5, delta_n=c/(nu*4^n), t_n=sum_(j<n) delta_j, and T=4c/(3nu). During interval n, let s=(t-t_n)/delta_n, w=3s^2-2s^3, W=s^3-s^4/2 and E=E0*2^(-n)*exp(-2c(s+3W)). The only nonzero shell energies are L=E(1-w) at k_n and H=E*w at 2k_n. Define J=E[(dw/ds)/delta_n+6nu*4^n*w(1-w)]>=0. Then L'=-J-2nu*4^n L and H'=J-8nu*4^n H. At the joining times J vanishes, energies match, and each interval halves E and doubles endpoint Z=4^n E0/2^n. Throughout interval n, Z>=2^(n-1)E0. Thus Z diverges as t->T, while E decreases to zero and integral_0^T Z dt=E0/(2nu). The flux is increasingly concentrated in time; there is no external energy input. For each integer m in [4^n,4^(n+1)-1], E_m(t_(n+1))=E0*2^(-n-1) while E_m(0)=0, so sup M_m >= E0*2^(-n-1); the sum of those lower bounds over all such cutoffs diverges. This refutes an inference from the energy ledger alone, including adjacency of shell transfers, not any claim about the full PDE. Actual Fourier pressure, geometry, amplitude/phase coupling and triad constraints are absent.

## Numerical diagnostics, locally executed
Same Taylor-Green, nu=.01, t=0..8, 2/3-dealiased Fourier-Galerkin RK4 as NS-GRAV-16. N=32 dt=.04; N=48 dt=.025; N=48 dt=.0125. Filtered convolution uses exact integration of the linearly interpolated endpoint flux per time step, and maxima are sampled at time steps. These are estimates, NOT validated continuum upper bounds. All cutoffs are 300/675/675.
N | dt | peak Z | Z0+sum sampled unfiltered sup | Z0+sum sampled filtered sup | largest individual tail underestimate
32 | .04 | .6471712190 | 1.9891344210 | 1.0276058466 | 1.2010e-7
48 | .025 | .6485314654 | 2.0592067683 | 1.0366394493 | 4.3401e-8
48 | .0125 | .6485314639 | 2.0592067669 | 1.0366447558 | 6.5243e-9
The filtered estimates roughly halve the previous sampled envelope in this case; halving dt reduces the largest individual underestimate. Numerical estimates not certified; uniform-in-resolution summability not established. The independent SymPy audit exactly checks shell equations, endpoints, phase positivity and 1000 rational finite-tail controls; no NHC receipt implied.

## Reproduce
python3 research/ns_gravity/audit_cascade.py
python3 research/ns_gravity/filtered_loop.py 32 TG .04 8
python3 research/ns_gravity/filtered_loop.py 48 TG .025 8
python3 research/ns_gravity/filtered_loop.py 48 TG .0125 8
(The last two overwrite TG_48.json unless saved separately.)
python3 drnas.py --file research/ns_gravity/filtered_portfolio.json --seconds 210

Keep the gravity analogy separate from the NS proof. The next goal is a uniform bound on the high-tail signed feedback from actual triad and pressure/geometry constraints. No clipping, no new constitutive law, no unqualified singularity claim.
