# DRNAS YO-YO — signed no-slip pair audit 14
17 Dec 2026. Start HEAD f99a245c7b2cedb392620d751e2d0ab53a0b444c; prewrite HEAD 66c9dcdc6721f3dfdc6eb69399dfde39140cf20d. Follows 4fa64ffc corridor13 and orchestrator REV3.22 a9c76885/f99a245c. No new evolution, no proof admission. Domain: bounded no-slip finite-element Galerkin; neither periodic T3 nor R3. Separate paired response of two solutions from one physical material trajectory.

## 1. Concrete operational blocker repaired
Run 49959347987 job 153990944416 orchestrate(AUTO) failed at 02:29:15 UTC; actual log read. ns_global_synthesis.py line 24 asserts every priority entry has level OTVORENO. Conditional node P0_REV3_YOYO_NET_BLOCK_CONTINUATION was in priority but is correctly UVJETNO. Minimal main fix 66c9dcdc6721f3dfdc6eb69399dfde39140cf20d moves already-open RECHARGE_CLOSURE10_SOURCE to first position, removes conditional entry from priority only; all 385 nodes, their claims/levels/dependencies unchanged. Re-fetched commit diff and blob f3bd20d3b0f2449f623c9bebcc25de23e3df498a; all seven priorities now OTVORENO, GLOBAL_R3 still OTVORENO. No CI rerun claimed; prior run remains failed in that job. Same run proof_chain 153990458928 and autonomous_research 153990944410 success, global_clock42_audit skipped. No bypass of validator, no duplicate orchestration dispatch.

## 2. New archive evidence (CRC passed all 12 actual ZIPs)
NOSLIP-YOYO03 signed gain run 49952058106, six completed jobs. Source research/noslip_yoyo03_signed_gain.py at c0d4c74f. Artifact id, full SHA256:
17069552785 de061a035cc815cd2de9f29fd398e6e568963707f388a5f78bedd604013b6978
17070101376 b60d0e7eb035d93139d29b60f3560dcbea26e63adec9861879da552b99c12f57
17070880946 3ce1dea2506a50d816b5742a1ffd25d26ed212b58b82670805ef66f205afec2c
17069702914 aed973f970d28bbbd2a7373dd595a07e562c67d8f9d9ef9492ac128e71579729
17071055327 b150e82b12bae687bb0ce1c293b79f756fddfaf1964fb9ad97ccf72a7bf021af
17070290753 028ea7083b86569f40457a765933798c0aa51eba057c40e51f7706359e7ecc1a
All A=.4, nu=.07, dt=.005, T=2. Define Nlog=log(E_Stokes/E_NS). Initial semidiscrete Nlog'' for +u0 and -u0:
torus h=.32: -.75521235,+.75521235; torus h=.24: +.44029413,-.44029413; sphere h=.32: -.23645432,+.23645432. The torus sign reverses upon spatial refinement: no resolved initial signed gain for this input. All six final Nlog positive (.155936 to .291165); sparse sampled minimum is zero, does not exclude short negative excursions. The first-step 2Nlog/dt² does not reproduce initial curvature signs; finite step is not derivative. Midpoint local net flux Jp+Jnu negative in all sampled steps; Jp separately has both signs in five cases and no positive sampled value in sphere-plus. E.g. finest torus plus integrated Jp positive .0004187267 EB0, negative -.0411120937 EB0. Local ledger errors .05194–.05911 and marker minima -.47332 to -.15503, strong divergence not small; no physical local signed-work certification. Global discrete ledger <=1.179e-12.

NOSLIP-YOYO04 pair exchange run 49953378033 six completed jobs; source research/noslip_yoyo04_pair_exchange.py at 00a2ed90. Artifact id and SHA256:
17070648661 4b3eb4178e9642e5abc5884dbb0d6742c8fc9769a80fe9479b15f3d700336de8
17071405764 3b9405ebef3d9e72a344f5c45c8190e1d34af7890544f4fa219c9c291a8a1a08
17070962318 a95a6e50f9e705b59ca3a17c6e612877be535185451ef17b1319e9bf41cf9f2e
17070398137 7a56890eedd24802c78a8261faa49fd804da4f6476fe93ae2a3a79dd89c60bc0
17071090778 ca196340ab7b25b7e730ad77bc0f175462740d60e6eb0ba18fa79b973edda0a4
17070895787 360f5b450513b5c3e13fb43d0987e8e0c1ca3c91a222b7b2a509516105573509
Actual initial-refine job 153970507300 log checked, command dt=.00025 T=.01, artifact upload SHA256 agrees. Remaining five runs dt=.005 T=2. For m=(u_plus+u_minus)/2, d=(u_plus-u_minus)/2, E_pair=E_m+E_d is the average energy of the two solutions, not the energy of an individual material core. J=-<m,B(d,d)>; skew-symmetry gives E_m'=J-D_m and E_d'=-J-D_d, D_i=nu||grad i||². Thus internal transfer cancels in pair sum, no extra dissipation. All 2040 saved midpoint J values positive, all saved G=log(E_linear/E_pair) positive; no observed negative J phase in these histories. Not proof of sign, oscillation, or lifetime. Midpoint sums normalized by E0:
torus .32 A=.4 J .1718171536, Dm .1718068898; torus .24 .1695549820,.1695426796; sphere .32 .1904868684,.1901563482; sphere .24 .1954609139,.1951131162; weak torus .32 A=.15 .03485544155,.03485326975; short refine .00401022819,.00034338232. Maximum cumulative pair balance error 6.91e-13; maximum step residual <=1.077e-10. Finite-element weak divergence only. These are signed exchanges between parity components of two trajectories, not traction or P0 h. Spatial variation of integrated J torus ~1.32%, sphere ~2.61%; initial cubic coefficient varies much more.

## 3. Fixed threshold clocks, no new DNS
Define ell0=1/sqrt(Lambda0), theta0=nu Lambda0 t, nominal Re0=A ell0/nu. Lambda0 initial Rayleigh quotient from matched signed solver at the same mesh (weak A rescaling exact at initialization), and previous Stokes artifact 17069532070 for sphere .24. Pair and linear thresholds computed by linear interpolation on stored endpoint samples (remaining .9,.5,.2,.01); no certified continuous crossing. Table theta0:
case | pair 90/50/20/1% | linear 90/50/20/1%
torus .32 A.4 | .05419065,.38415733,1.01666186,3.87535485 | .05438385,.40517773,1.11614968,4.18837193
torus .24 A.4 | .05390562,.37144775,.99661698,3.79587946 | .05430296,.39955438,1.08922702,4.08504632
sphere .32 A.4 | .05424363,.38838903,1.07053099,6.21328732 | .05444017,.40513066,1.13590198,6.53202242
sphere .24 A.4 | .05393123,.37421670,1.04055248,5.98985126 | .05427206,.39979474,1.11032957,6.27655642
torus .32 A.15 | .05435642,.40201596,1.09977206,4.13485368 | .05438385,.40517773,1.11614968,4.18837193
short refine all censored. Finest nominal Re .73966945 torus, .73950991 sphere (not exactly identical); late times differ due to geometry/field. No matched-Re universal fit. No independent angular coherence or enstrophy histories measured by these archives.

## 4. Initial-step control: distinguish discrete scaled coefficient from continuous one
For fixed Galerkin space let A_s be positive discrete Stokes operator, B skew energy trilinear convection, u initial solenoidal vector, b=B(u,u), c=B(u,b)+B(b,u), q=||u||². For the smooth continuous-in-time semidiscrete pair, m=-t b+O(t²), d-l=(t²/2)c+O(t³) with l the Stokes control. Integrating pair dissipation minus linear dissipation gives
 G(t)/t³ -> 2nu/(3q)(||A_s^(1/2)b||²+<A_s u,c>).
For a SINGLE fully implicit midpoint step of length h, m_mid=-h b/2+O(h²), d_mid-l_mid=h² c/4+O(h³). The exact discrete energy difference is the midpoint dissipation difference times h, so
 G_h/h³ -> (2nu/q)(||A_s^(1/2)b||²/4+<A_s u,c>/2).
These coefficients generally differ, even at arbitrarily small one-step h; both have units time^-3. The second formula concerns exact midpoint solves at fixed finite space, not finite solver tolerance or continuum R3. Do not equate shrinking first-step scaled residual with convergence of the cubic derivative. Raw b,c and separate gradient terms not archived, so no numerical evaluation of second limit. Actual coarse torus G(.005)/.005³=62.53732 for dt=.005, 253.98783 for dt=.00025; at matched .01 these ratios are 172.32841 and 217.24579; analytic continuous semidiscrete cubic coefficient 303.76975. Fine torus cubic coefficient 602.88247. Early signed curvature also spatially unresolved, so no universal nonlinear acceleration theorem. Next numerical priority if not already covered: fixed-time extrapolation of parity gain with separately refined mesh and timestep on actual signed source, not a repeat of single-step shrinking-time estimates. Before dispatch check existing artifacts. No direct same-trajectory spectral h or pressure bridge: REV3.22 signed-block continuation remains conditional.

## 5. Inventory / no duplicates
Old priority runs 49648202110,49648784770,49649696068,49654108754,49660793690 checked: 14+10+17+12+1=54 successful jobs, statuses only, no recount as new evidence. Four recent MATERIAL-YOYO01 runs 49952021654,49952065935,49953348826,49953385565 each same 10 parameter jobs (40 successes), identical workflow blob 34435bc77c1b2a4f47a17648396b914478eaac51 and standalone solver blob dce5029f453d117ab877ed929f44623caa19d390; do not treat as new physical configurations. Artifact byte equality not checked for those repeat runs. Existing fixed-A nu=.035/.07/.14 at N32 and fixed-nu A sweep are present in this matrix; full archive replay of those combinations still pending, not absent. Full source-ID inventory of earlier YOYO01–16/PHYSICAL-FEEDBACK-4D not complete. Canonical directive, #300 comment 7791056260, #416, recent commits and REV3.22 read. New simulation dispatch NOT_RUN. Global R3 OPEN.
