# P0 YO-YO — signed alignment evolution and rebuilding cancellation (48)
17 Dec 2026. Start HEAD ad5bbcd6ffb2e14684d98115f662081d625110e0; prewrite HEAD 37d877a8cf05855f242e0cb4439f72a144262a94. Read canonical P0, #300 including YOYO-CLOCK 7791056260, #416 RHYTHM23 (7810902746), main ALIGNMENT47 a33320e7 and concurrent scale-block contraction 37d877a8 (distinct diagnostic; preserved). Follow-up to the explicit next target of ALIGNMENT47, not an independent evolved trajectory or an amendment to the concurrent synthesis.

## Exact physical evolution, R3
Smooth sufficiently regular unforced incompressible NS, physical L2. A=-Delta, W=curl, omega=Wu, N=P_Leray(u cross omega), u_t=N-nu Au. Use definitions in ALIGNMENT47: mu=||Wu||²/||u||², alpha=<u,Wu>/||u||², v=omega-alpha u, r=Au-mu u, beta=<r,v>/||v||². Let L=A-beta W+(beta alpha-mu)I, r_perp=Lu. R=||r_perp||, S=||N||, a=r_perp/R, b=N/S, eta=<a,b> when R,S>0. Here a,b are fields, not length scales or material labels. L is self-adjoint at fixed time, commutes A. r_perp and N are both orthogonal to u and omega. In a finite Galerkin model replace P_Leray everywhere by the fixed self-adjoint solenoidal retained projector; all subsequent identities hold within that model, not an identification of retained and full forces.

The exact derivative of the force is DN[u]w=P_Leray(w cross omega+u cross Ww). Define Q=DN[u](Au)-AN=2 P_Leray sum_j (partial_j u cross partial_j omega), by the product rule for negative Laplacian. Thus N_t=-nu AN+DN[u]N-nu Q; (r_perp)_t=-nu A r_perp+L N+L_t u. The coefficient-motion term L_t u is in span{u,omega}; its pairing with both a and b vanishes EXACTLY. It does not need to be assumed slow or approximated by a time fit.

Differentiation of the two unit vectors gives the exact signed identity
 eta' = T_res + T_rebuild + T_comm + T_heat
 T_res = <b-eta a,L N>/R
 T_rebuild = <a-eta b,DN[u]N>/S
 T_comm = -nu <a-eta b,Q>/S
 T_heat = nu [eta (||grad a||²+||grad b||²)-2<grad a,grad b>]
        = nu ||grad(a-b)||² - nu (1-eta)(||grad a||²+||grad b||²).
All four terms have units inverse time, so dividing by nu mu gives derivative on the physical spectral dissipation clock. No extra physical energy sink and no universal sign of viscosity in this normalized angle. The commutator is essential, not a removable pressure term. This identity holds on positive-denominator intervals; if N vanishes use original unnormalized stock P rather than assert a continuation of eta through zero.

The new non-tautological target is a signed upper estimate on T_res+T_rebuild, not separate norm caps on each huge term. One possible sufficient condition for angle decline is T_res+T_rebuild+T_comm+nu||grad(a-b)||² < nu(1-eta)(||grad a||²+||grad b||²); this inequality is NOT proved from NS. Alignment alone is not continuation: the actual g gate still also depends on C, chi and the other normalized factors in 47. No assumed universal oscillation, monotonicity or frequency.

## Actual retained Galerkin directional test on four fixed checkpoints
Source run49753901034 job153271810788 success, full-field artifact16982212996 SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739, CRC passed. Checked real job log (36,193 characters) confirming artifact ID/digest/size 34,954,081 bytes, uploaded 16 Dec 09:39 UTC. Same original N96 field, nu=.015, physical periodic integrals. N=96, component cutoff |k_i|<=31, 3*31<96, so retained quadratic convolutions dealiased. Compute retained N, DN and Q independently through product-rule FFT. Compare exact derivative to centered directional differences along actual retained RHS u+h(N-nu Au), three h values halving. These are static tangent checks, not new time integration, evolved dt convergence, independent initial data or R3 numerical certificate. Unlike 47 full-force angle, this one uses retained Galerkin N throughout.

| t | eta_ret | T_res | T_rebuild | T_comm | T_heat | eta_ret' |
|---|---:|---:|---:|---:|---:|---:|---:|
|0|.02919549|32.778283|-14.040732|.000997|-.001067|+18.737481|
|.140914875|.27870151|29.627918|-32.668830|1.188744|.509576|-1.342593|
|.204498416|.18801444|64.848163|-67.823502|1.424233|.008204|-1.542902|
|.247460268|.14492612|101.664785|-103.556125|1.277689|-.186523|-.800175|

Max relative independent commutator error 9.649e-14; max normalized finest directional derivative discrepancy 2.778e-9, step sizes chosen as 1e-5 min(1,||u||/||RHS||) then halved twice. Four states, 12 related direction-difference estimates, not 12 DNS. At final checkpoint the opposing nonlinear terms have sum -1.891340 despite each magnitude >100. The two positive heat examples rule out universal negative normalized heat contribution in this diagnostic on these samples; at initial time eta increases. At last three sampled nodes net angle decreases, even though positive-production concentration gate from 47 is still open. In particular NOT evidence of a complete normalization or eventual crossover. No proof that the adverse residual-building cancellation persists in an unresolved high-frequency limit. No evolved spatial/dt refinement for these derivatives.

Reproduction local /mnt/data/drnas_eta48/check.py SHA256 bc44fc422560bca1d287b49ae0f8de698b50bea0bd164d3786f2b75f1d372f74, results.json f7c2fab17bd88135ca00e4d34e262fa763a530a90c11969af477f726d50c2d23. Local only, no binary upload claimed.

## YOYO-CLOCK cross-check on same accepted-step scalar records
No new evolution. SHA/CRC rechecked three existing record artifacts16989780138 (64/base),16990086800 (64/half),16996529649 (96/base). Common physical t_end=.24746026827284676; fixed initial dimensionless theta0=nu mu0 t_end=.0125. Trapezoid actual Theta=int nu mu dt gives .04965628849/.04965627355/.05041304881. E_end/E0=.90545967426/.90545967423/.90409025893. All 6312 stored nodes fail to reach the preselected E/E0 thresholds .90,.50,.20,.01; thresholds right-censored at common endpoint, not predictions of normalization. Max |Theta+.5 log(E/E0)|=2.006e-8, max same-N dt change in Theta 1.495e-8, spatial change 7.568e-4; this clock check is an identity check, not independent prediction. No matched-Re phase holdout. Complete historical YOYO-CLOCK inventory not established.

## Operations
Previously verified five priority campaigns 54/54 success, artifact IDs unchanged in the scoped inventory; RECORD49 and recovery run completed. Scoped HEAD push run list empty for 47; no verified dispatch action for new late continuation. No new native CORE/NEMESIS/NHC (NOT_RUN), no duplicated run, no proof-memory/index/schedule changes, and no new later field or independent data. One next priority: control the combined nonlinear rebuilding term on matched late full fields or analytically; do not simply bound its two large canceling terms independently. General arbitrary-data R3 OPEN.
