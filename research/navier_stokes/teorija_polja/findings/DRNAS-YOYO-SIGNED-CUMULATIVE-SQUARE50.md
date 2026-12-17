# P0 YO-YO — signed cumulative source balance, paired square and positive-dose obstruction (50)
17 December 2026. Start HEAD e6fb3270fcac6dc686b0aaeb0a76edf09dce708e; prewrite HEAD a215f6744ec9d2604185fd6ec3ef948ee5d8d05a. Read 49, 48, 47, 46, canonical P0, #416 RHYTHM25 (7811590862), and concurrent rev3.43 quadratic residence (preserved; a distinct tail-pool diagnostic). Target: cumulative signed V, not another advection cap. No literature novelty or general R3 regularity claim.

## 1. EGZAKTNO R3: joint square completion retaining the signed V and viscous commutator
Use the physical L2 definitions of 48–49: A=-Delta, Lambda=sqrt(A), W=curl, N=P_Leray(u cross omega), r=Au-beta omega-c u, c=mu-beta alpha, R=||r||, S=||N||, a=r/R, b=N/S, eta=<a,b>. All statements below are on regular intervals with R,S>0 and |eta|<1; do not divide through degenerate angles. Keep the same fixed retained solenoidal projector throughout when testing a periodic Galerkin model.
Q=DN[u](Au)-AN=2P_Leray sum_j (partial_j u cross partial_j omega), V=2P_Leray[sum_j (partial_j u.grad)partial_j u-beta(omega.grad)u]. In particular V=-Q-2beta P_Leray(omega.grad)u. Both V and Q are projected divergences of square-integrable tensors for smooth finite-energy H^m fields with sufficient m; thus their inverse-Lambda images are L2 (bounded order-zero multiplier on those tensors). This avoids a bare inverse Laplacian assumption at low frequency.

Define z=artanh eta, e_pm=(a±b)/sqrt(2(1±eta)), p_pm=Lambda e_pm, f=Lambda^(-1)V/R, j=-nu Lambda^(-1)Q/S. Define Dgeom=<e_-,S_u e_->-<e_+,S_u e_+>+cS/R, S_u=sym grad u. In z units the signed source and heat channels of 48–49 are
 Vz=<b-eta a,V>/(R(1-eta²)),
 Qz=-nu<a-eta b,Q>/(S(1-eta²)),
 Hz=nu(||p_-||²-||p_+||²).
Expand e_pm: the combined source Vz+Qz equals <p_+,f+j>/sqrt(2(1+eta))+<p_-,j-f>/sqrt(2(1-eta)). Complete both squares jointly:
 Bminus=nu||p_-+(j-f)/(2nu sqrt(2(1-eta)))||²,
 Bplus=nu||p_+-(f+j)/(2nu sqrt(2(1+eta)))||²,
 Gamma=[2<f,j>-eta(||f||²+||j||²)]/[4nu(1-eta²)].
Then EXACTLY
 Vz+Qz+Hz=Bminus-Bplus+Gamma,
 z'=Dgeom+Bminus-Bplus+Gamma.
All terms have inverse-time units. These B terms are angular squared norms, NOT the RAW08 B_hi or additional physical dissipation. The common advection was already canceled by 49. No pressure sign or material-to-spectral equivalence is inferred.
For eta>=0, the part -eta(||f||²+||j||²)/(4nu(1-eta²)) is nonpositive, but the cross term remains. If beta=0, f=(S/(nu R))j exactly; writing kappa=S/(nu R), Gamma<=0 iff eta>=2kappa/(1+kappa²) when j!=0. At eta=0 the cross term may be positive. Even negative Gamma alone does not force the entire signed balance negative.

## 2. Cumulative upper bound and conditional continuation
By reverse triangle,
 Lplus=nu(||p_+||-||f+j||/(2nu sqrt(2(1+eta))))² <= Bplus.
Thus for every subinterval I=[s,t] of the stated regular angle regime,
 int_I Vz <= int_I (Bminus-Lplus+Gamma-Qz-Hz),
 z(t)<= zbar(t):=z(s)+int_s^t (Dgeom+Bminus-Lplus+Gamma).
The same inequality with Lplus=0 is weaker. This is a genuine upper estimate, not the assertion that Vz<=0 or that the right side is bounded by the ordinary energy equality. Keeping the actual Bplus instead of Lplus is exact but no longer an independent comparison. No division at eta=±1 or N=0; the original production P remains well-defined there. The bound may be very loose, as the archive below demonstrates.

Connection to the existing global critical dose of 46–47: E=||u||²/2, Y=||grad u||², mu=Y/(2E), chi=2EX/Y²-1, C=sqrt(EY/2)/nu², q'=Y²/(4nu³)=nu mu C². Use the same nonnegative geometric factor a_g=sqrt((1-h²)(1-rho²) zeta p) from 47, so g/(chi+2)=sqrt(C/F(chi)) a_g eta. Define the cumulative clock tau(t)=(1/2)int_s^t nu mu(chi+2)dr and w=C^(-1/2). The signed identity is
 dw/dtau=w-a_g eta/sqrt(F(chi)).
It is NOT a second physical loss. Integrating gives
 w(t)>=exp(tau(t)) [w(s)-int_s^t exp(-tau(r)) a_g(r) tanh(zbar(r))/sqrt(F(chi(r))) d tau(r)].
The integrand is signed, including negative alignment; using a_g=1 for negative eta would not be a valid upper bound. On a terminal regular prefix where all denominators stay defined, a strict uniform gap in the bracket >=eps>0 yields C(t)<=eps^(-2) exp(-2tau(t)), q(s,t)<=eps^(-4)/4 since d tau>=nu mu dt. The standard H1 estimate Y'<=const nu^(-3)Y³ then yields bounded log Y and continuation across a finite endpoint. This is a conditional sufficient criterion, no assumption of uniform angle monotonicity. No bound of the required comparison integral for arbitrary data was obtained. No claim through angle degeneracies without a separate restart/unnormalized treatment.

## 3. Analytic adverse controls: V itself can have strictly positive cumulative integral
In normalized T3 reference units use the genuine full NS invariant class u=(U(y,t),0,w(x,y,t)), U=e^(-nu t)cos y, w=Re(e^(ix)c(y,t)), c_t=nu(c_yy-c)-i U c, pressure constant. Choose c(0,y)=1+d cos 2y with d=±1. These phases have identical initial quadratic spectra and E,Y,X, but different nonlinear work. For this class alpha=beta=0 at all times by x integration. At t=0 parity gives eta=0. Direct trig:
 R²=16d²/(4+d²)=16/5, S²=1/4+d/4+d²/8,
 N=-U w_x, V=2U_y w_xy e_z, <N,V>=-d/2.
Hence Vz(0)=sqrt(5/8)>0 for d=-1, and -1/(2sqrt(2))<0 for d=+1. Both signs are exact, with nu>0. Smooth local continuity gives strict signed integral of either sign on a short actual solution interval, not a time reversal.
R3 localization: take the odd finite periodic vector potential of either even velocity, multiply by an even smooth compact nonnegative envelope chi0(x/L), take total curl. The localized field is even, solenoidal and compact, so alpha=beta=eta=0 exactly. The modulated Fourier argument of 39/49 applies to N,V as projected divergences (their symbols continuous at zero), and to r. With I_m=int chi0^m, L^(-3) R²->I2 R_T3², L^(-3) S²->I4 S_T3², L^(-3)<N,V>->I4(-d/2). Thus the strict signs persist for sufficiently large finite L on R3; local smooth existence supplies genuine positive or negative integrated V. The notation L here is localization length, not Lplus. Moreover NS scaling u_lambda=lambda u(lambda x,lambda²t) at fixed nu preserves eta,z and the signed integral of Vz over jointly rescaled intervals; E and Delta E scale as lambda^(-1). Therefore no uniform across-data inequality int Vz<=Phi(Delta E) with Phi(e)->0 as e->0+ follows from absolute energy loss alone. This is not a single-data asymptotic counterexample or singularity construction, and does not refute a scale-invariant, genuinely dynamical bound.

## 4. EXECUTED new cumulative T3 invariant-class test
Four cases (d=±1,nu=.05/.2), horizon T=4 fixed; RK4 Fourier scalar ODE c_m'=-i exp(-nu t)(c_(m-1)+c_(m+1))/2-nu(1+m²)c_m. Independent cutoff |m|<=12/20 and dt=.004/.002, 16 related numerical evolutions, not 16 independent fields or a general 3D DNS. Direct analytic derivative of eta from retained tangent, separate joint-square reconstruction and Simpson integration. T3 normalized means; no transfer of R3 absolute constants. Integrated V_eta=<b-eta a,V>/R and Vz separately; both dimensionless time integrals. Finest cutoff20/dt.002:
|d|nu|int_0^4 V_eta|int_0^4 Vz|E(4)/E0|C(4)/C0|eta(4)|
|-|-|-|-|-|-|-|
|-1|.05|+.28567405818|+.23933581313|.39986722507|.48995637862|.50378523292|
|-1|.2|-.17997281947|-.69176302161|.10913012252|.09336057698|.58096021118|
|+1|.05|-1.41667810360|-1.45833784537|.49510623932|.50278846828|.14946187614|
|+1|.2|-1.50804409932|-1.88552815253|.10531221614|.08905063721|.19045008796|
In d=-1,nu=.05 case actual int V_eta in [0,.25],[.25,.5],[.5,1],[1,2],[2,4] is +.18797482,+.14897643,+.16558096,+.04067502,-.25753317. This is a positive net signed source despite actual energy and concentration decrease; no universal sign or phase independence. Total integrated z change .55436593 = Dgeom .51811341 + Bminus 1.24201212 - Bplus 1.64179922 + Gamma .43603962, with exact budget to quadrature error. No positive monotone amplitude law. Across 16 runs: max square identity defect1.7764e-15, direct derivative defect5.8287e-15, energy balance5.0128e-12, integrated z balance1.1866e-11; finest cutoff change in int V_eta <=1.12e-16, max dt-halving change1.3491e-11; edge coefficient squared mass <=1.46e-17. These are numerical reduced-ODE checks, not interval-certified R3 evolution.
Fixed energy fractional thresholds .9,.5,.2,.01: for d=-1,nu=.05 t90=.59295860,t50=3.18027125, t20,t01 censored; d=+1,nu=.05 .60689732,3.94711121,censored,censored. At nu=.2 d=-1 .15234232,1.17379827,2.87729528,censored; d=+1 .15258202,1.20250433,2.83566893,censored. Initial mu=9/5; multiply by nu mu0 for the dimensionless initial viscous clock. These are sample-interpolated energy thresholds, not a material or memory normalization. Equal-Re and equal initial quadratic spectra but different initial fields at each nu give different times. No same-shape matched-Re cross-viscosity empirical holdout or universal frequency asserted.

## 5. EXECUTED new static archived balance, no new TG evolution
Reused and rehashed actual existing artifact16982212996, run49753901034/job153271810788, SHA256 4f4204e68e086dbb80a9661bf94a71a706491235cfa020045ecbc1960774f739, CRC passed. Four N96 retained Galerkin checkpoints at t=0,.140914875,.204498416,.247460268; same field and viscosity .015. Recomputed Q,V, p_pm and the two squares, compared to independently archived 48/49 outputs. All four Gamma values negative:
-12.72378627,-42.91118645,-10.01630626,-1.97666835. This is NOT a cumulative integral: only four stored full-field states. At final node Dgeom=10.09053245, Bminus=90.09845500, Bplus=99.02966089, Gamma=-1.97666835, actual z'=-.81734178. The simple upper bound dropping Bplus is +98.21231910; Lplus=38.75285554 improves it to +59.45946357, still positive and much too loose to prove damping. The negative signed Vz=-12.02244982 is real, but the joint estimate must retain more than the sign of Gamma. Max square identity defect6.2706e-13, max prior derivative defect5.3980e-13, all reverse-triangle inequalities passed. No new evolved grid or dt refinement of TG, no late-time interpolation of these sparse data, no R3 constants transferred.

## 6. Reproduction and operations
Local ZIP DRNAS_SIGNED_CUMULATIVE50.zip SHA256 240d16ee631985a079a346057861dfe3dbb6a68f84ddb83c3867f8e4eb83d38d, CRC passed. Standalone control.py SHA256 56f3ad6c0dda1a7326fd78fdd3017f38262394d9540b44d53050b52d12aae58a, control_results.json 4daf19a47cf9460138b8bc741a468790e4a8222db2bab6f5163844833824a3ba; archive.py 09c4ad906268277b6defe711d0958d5d411f93d8dc8eecc297f47c5c22b465f1, archive_results.json 9c669ec2f2ce654887f36dc7dfe76439287b9fc991028ce257771f51d68672a8. Archive script requires original verified NPZ-in-ZIP and prior 48/49 JSONs. Local binary not uploaded to GitHub.
Verified original five campaign runs49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes and 54 artifact IDs unchanged. RECORD49 run49777187164 four jobs success, recovery49753901034 success, RHYTHM16 run50065099119 prior success/skipped, artifact IDs/digests unchanged. Start HEAD push-run list empty. Scoped status check, not exhaustive workflow enumeration; no duplicate download/replay of old logs or native job. No new native CORE/NEMESIS/NHC (NOT_RUN), no new full DNS, proof-memory/index/schedule changes, no later compatible TG full-field history found in this cycle. Historical YOYO-CLOCK inventory remains incomplete.
Next single priority: a scale-invariant bound on the integrated signed square difference Bminus-Bplus (or its weighted contribution to the conditional clock gap), particularly on complete later actual high-C record windows. The already canceled common transport and a universal negative V integral are not viable further targets. General R3 regularity OPEN.
