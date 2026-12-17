# DRNAS YO-YO — source torque decomposition and remote pressure decay 38
17 December 2026. Targeted continuation of SIGNED-CORRELATION-DYNAMICS37 (bde24c30b3411640f7636f4a577ca63d7dd980e7), ANNULAR-FRAME-RECORD32 and signed near reduction17. Concurrent HEAD 8b2e7bf8d846041932985ea2d49d80eec6792cda adds weighted similarity-cycle energy and material residence; reviewed and preserved, distinct from fixed-annulus source torque below. No bibliographic novelty claim, no proof admission.

## Exact full NS, physical R3
Smooth real solenoidal finite-energy unforced NS prefix, nu>0, unitary Fourier, radian wavevector and sufficient smoothness/decay for the pairings. Fix K>0, A=P_[2K,4K)u, l=P_<K u, S_A=sym grad A, N_full=-P_Leray div(u tensor u)=-u.grad u-grad pi. Write N=P_ann N_full and G=N_t-nu Delta N as in 37, p=<A,N>/||A||² (logarithmic gain, not pressure pi). The differentiated stress formula of 37 may be paired with A without the low-low terms, since every differentiated product of l,N_l,grad l has support strictly below 2K. By symmetry and integration by parts,
 <A,G>=2<S_A u,N_full>-2nu integral S_A:sum_i (partial_i u tensor partial_i u).
Substitute full N_full and integrate the transport term using div u=0:
 <A,G>=integral (u.grad S_A):(u tensor u)
       -2 integral (S_A u).grad pi
       -2nu integral S_A:sum_i (partial_i u tensor partial_i u).
All terms are actual signed source-torque contributions, not independent sinks. Equivalently the pressure term is 2 integral pi div(S_A u); this pairing is gauge invariant. It is not the material pressure traction J_p, nor an additional physical dissipation. This decomposition applies to the actual derivative of p via <A,G>/||A||², where A is nonzero. No sign assumed for individual terms; no dropped pressure in the derivative of projected source. Transport and high pressure terms must still be estimated jointly if cancellation is relevant.

## Uniform fixed-trajectory decay of the remote pressure torque only
The canonical pressure on R3 satisfies -Delta pi=partial_i partial_j(u_i u_j). The Fourier Frobenius contraction yields |pihat(q)| <= (2pi)^(-3/2)||u||² <=2 E0 (2pi)^(-3/2). Let pi_l=P_{|q|<=Q}pi with 0<Q<=K. Fourier inverse transform and radial integral give
 ||grad pi_l||_infty <= (2pi)^(-3) 2 E0 integral_|q|<=Q |q| dq
                       = E0 Q^4/(4pi²).
In J_pi,l=-2 integral (S_A u).grad pi_l, frequency support implies that only u at radii >=K can pair with the other factors (A has radii >=2K, pressure radii <=Q<=K). Put B_K=||P_>=K u||²/2 and B*=sup_[0,T) B_K. By integrated incompressibility and the annulus upper edge ||S_A||2<=2sqrt(2) K ||A||2<=4K sqrt(B_K). Thus
 |J_pi,l| <= 8sqrt(2) K B_K ||grad pi_l||inf
           <= (2sqrt(2)/pi²) E0 K B_K Q^4.
For every critical window I length <=tau=1/(nu K²), even without excursion eligibility,
 |integral_I J_pi,l|/(nu K² B*) <= (2sqrt(2)/pi²) E0 Q^4/(nu² K³)
 (if B*=0 take zero contribution).
The same bound holds with absolute integrand or any kernel bounded by 1. Choosing the already established remote cutoff Q=K0^(1/3)K^(2/3), fixed inverse-length K0, gives O(K^(-1/3)) with coefficient proportional to E0 K0^(4/3)/nu², on a single fixed trajectory. B_K here is the sharp tail at K; the original RAW08 parent tail at K/2 is larger and gives the same sufficient bound using its own prefix supremum. This estimate concerns the derivative of source work, not the original direct work or a new regularity criterion.

On the final first-record intervals of 32, E_A>=h/8 with h=nu²H/K and B_K<=h on the same prefix. Then ||A||²>=h/4 and ||P_>=K u||/||A||<=sqrt(8). For any subinterval of those final intervals of length <=tau,
 |J_pi,l|/||A||² <=16 K ||grad pi_l||inf <=4 E0 K Q^4/pi²,
 and
 (1/(nu K²)) integral_I |J_pi,l|/||A||² <= (4/pi²) E0 Q^4/(nu² K³) ->0.
This is the contribution of remote pressure to p/(nu K²) over the critical window, not the whole signed pressure or total gain evolution. Units: torque energy/time², J_pi,l/||A||² time^-2, normalized integral dimensionless. No uniform bound on the unnormalized p ratio at A=0 claimed. For the other pressure modes, transport and viscous cubic term no vanishing proved; their interaction can maintain or destroy positive gain. No equivalence to material B_hi, and no implication of C_K<3/16 or eta decay yet. R3 OPEN.

## Actual independent finite operators
Executed local Python/NumPy check.py, seeds171238..171241, real mean-zero projected Fourier polynomials from 8³ with max component 2, mean L2=1; same coefficients on padded N24/N32, two cuts (K,Q)=(1.25,1.05),(1.6,1.2), nu=.02,.2. 32 correlated static cases (16 distinct parameter/field cases across padding), full products and projected initial tangent, no new time evolution. Compare differentiated stress including low-low terms to the transport/pressure/viscous split; independently verify full pressure Poisson and projection identity and the low-pressure cap using the measured discrete gradient supremum. Max identity residual 2.7419472942158407e-16; max paired-grid work change 1.1102230246251565e-15; max |remote pressure torque|/measured bound .011861394763799002; all assertions passed. All 16 finest cases remote pressure torque positive, so no numerical claim of sign-indefiniteness for that particular term. Viscous contribution has both signs in the sampled set. T3 normalized means, no numerical evaluation of physical R3 Fourier ball constant, evolved grid/dt convergence, or continuum certificate. Initial JSON serialization of np.int64 failed after all assertions; corrected serialization and successfully reran. Local script SHA256 47a12b2e608acb2a3c6d7c5c26c05830d307ae204cde795e62e2eea44a7735ec; results JSON 1c1fe39d3ff6754948656dbfed5fae41f981d0482549441b933d6281dca109de. These files local, no separate binary upload. Reproduce by computing C from 37 with full nonlinear tangent, G=-P_ann P_Leray div C; compare <A,G> to the three spatial mean terms and split pi by Q; use identical input polynomial on both padded grids.

## Operations and next
Verified initial HEAD 8b2e7bf8 and 37, read concurrent weighted similarity-cycle addition. Latest five runs 50028211545/50025092487/49960039050/49959347987/49953385565 and artifact IDs 17103686388/17103002267/17102722211/17102208620/17101964899 unchanged in scoped initial check. No fresh archive IDs, no repeated old jobs/downloads, no full historical/clock audit, no new native CORE/DNS (NOT_RUN). No schedule/index/proof-ledger/threshold edits. Next: bound the combined transport and remaining pressure torque on actual signed first-record intervals, retaining the existing viscous term and without assuming a universal sign. Do not equate decay of remote pressure torque to control of local material pressure or of all nonlinear renewal. Global R3 OPEN.
