# CORE VISCOSITY-CLOCK01 / LOG-DEFICIT FAR-PRESSURE01
7 December 2026. Research only; no registry admission or global regularity claim. Source for baseline periodic datum and integrating-factor method: PR #296, commit 6e67c7c54f9d12b87a824ffcf93231e2b15e77a0, core_turn.py blob 4ec4a2267cff3a3fb6396eaf9a02b3445e7ff084. Other research: #294–299 and issue #300. Independent mathematical review pending.

## 1. Whole-space short-time refeeding: analytic counterexample to irreversible decay

Normalize E=||u||_2^2/2, Z=||curl u||_2^2/2, P=int omega^T S omega, Q=||grad omega||_2^2, so E'=-2 nu Z and Z'=P-nu Q. Torus averages below are divided by volume.

Take the mean-zero smooth periodic divergence-free trigonometric polynomial
u=(4 sin y+(1/2) cos z, (1/2) sin z, 4(cos x+sin x sin y)).
It has genuinely three-dimensional dependence. Exact rational Fourier convolution, including the Leray projection (hence full periodic pressure), gives E=81/8, Z=97/8, P=16, Q=129/4,
Z'(0)=16-(129/4)nu and Z''(0)=(193/2)nu^2-160nu+83.
At nu*=64/129, Z'(0)=0 and Z''(0)=455507/16641>0. At nu=1/2 the exact initial derivative is -1/8 and acceleration 217/8. The latter alone does not rigorously prove a later crossing at that particular viscosity. Local smooth existence and continuous dependence on viscosity do prove that, for some nu>nu* sufficiently close to nu*, Z'(0)<0 but Z'(t1)>0 for a common sufficiently small t1>0. This is a true PDE result on the torus, not an extrapolation from numerical signs.

The result transfers to finite-energy R^3 without assuming pressure locality:
- Let R=pi N, N integer, chi_R be a smooth cutoff equal to one on [-R,R]^3 and zero outside [-R-1,R+1]^3, with derivatives of every fixed order uniformly bounded. For periodic mean-zero solenoidal u choose smooth periodic potential A=curl(-Delta_T)^(-1)u. Then u_R=curl(chi_R A) is smooth compactly supported and divergence-free, equal to u in the core cube.
- For any fixed-order H^m norm, u_R-chi_R u is O(R), since the boundary layer volume is O(R^2). The same estimate applies to the difference between the local nonlinear expression -u_R dot grad u_R and chi_R(-u dot grad u), and to Laplacians with the appropriate derivative orders.
- For a mean-zero smooth periodic trigonometric polynomial g, write g=w+grad phi, w=Pi_T g= curl A_g, with periodic bounded potentials. Pi_R(chi_R g)-chi_R w = grad chi_R cross A_g - Pi_R(grad chi_R cross A_g + phi grad chi_R). This is O(R) in H^m by support/derivative estimates and the H^m boundedness of the full-space Leray projection. No truncated or local pressure approximation is assumed. The nonlinear periodic g=-u dot grad u has mean zero by integration by parts.
- Let v=u_t(0), v_R=(u_R)_t(0). Combining these estimates yields v_R-chi_R v=O(R) in H^m, uniformly for viscosity in a fixed compact positive interval. In particular E_R/V_R,Z_R/V_R,P_R/V_R,Q_R/V_R converge to their periodic means as R tends to infinity, where V_R=(2R)^3. Indeed the core averages are exact and boundary integrals O(R^2).
- For Z'' use the exact identity ||grad v_R||_2^2+< -Delta u_R, -v_R dot grad u_R-u_R dot grad v_R+nu Delta v_R>. The pressure projection drops in this inner product because -Delta u_R is solenoidal. All derivatives of u_R of fixed order are uniformly bounded in L-infinity. Replacing v_R by chi_R v and its derivatives costs O(R^(5/2)) by Cauchy-Schwarz, and the remaining boundary terms cost O(R^2). The term ||grad v_R||^2 has the same normalized convergence. Hence Z''_R(0)/V_R -> Z''_T(0), uniformly for nu near nu*.
- Define nu_R=P_R/Q_R. It tends to nu*, is positive for large R, and Z'_R(0)=0 at nu_R. The normalized acceleration tends to 455507/16641>0. For a fixed sufficiently large R, choose small t1>0 where Z'_R(t1)>0 at nu_R. Standard local smooth existence and continuous dependence on nu then give some nu>nu_R with Z'_R(0)<0 and Z'_R(t1)>0. No global existence is assumed. To realize any specified positive viscosity nu_target, rescale amplitude and time: u_tilde(x,t)=a u(x,a t), a=nu_target/nu; it solves NS with viscosity nu_target and retains the signs.

Therefore for every nu>0 there exist smooth compactly supported finite-energy R^3 initial data whose global enstrophy initially decreases and subsequently increases within a regular interval. This rejects the universal claim that the first entry into Z'<=0 is irreversible. It does NOT prove that refeeding after every strict interior maximum occurs, that a singularity exists, or that a cumulative-deficit approach fails.

Reproduction: exact_triad.py implements rational Fourier derivatives and finite classifications, checked by original CORE and separate certificate verifier. The analytic localization proof is independent of CNF; its rigorous quantitative cutoff radius is not computed.

## 2. Integrable far-pressure part of the logarithmic deficit

On smooth H^m regular prefixes in R^3 (sufficient m for classical derivatives and decay), p=partial_i partial_j N*(u_i u_j) with N(x)=1/(4 pi |x|). For any unit e, define far Hessian at x by integrating the ordinary kernel partial_eeij N(x-y) u_i(y)u_j(y) over |x-y|>=rho. The near term is the full distributional Hessian minus this far term. No derivative of the moving cutoff is taken. Far Hessian is trace-free because N is harmonic off the origin. Differentiating r^-1 four times gives coefficient groups 105, -15 (six terms), 3 (three terms). Contracted with e,e,v,v the absolute value is at most (105+90+9)|v|^2/r^5. Therefore
|e^T H_far e| <= (102/pi) E(0)/rho^5,
uniformly over all x,e, hence over all moving active strain maxima.

For tau=T-t=tau0 exp(-s), rho=R0 exp(-alpha s)(1+s)^b,
tau^2 |e^T H_far e| <= C exp((5 alpha-2)s)(1+s)^(-5b),
C=(102/pi)E(0)tau0^2/R0^5.
The majorant belongs to L^1(ds) when alpha<2/5 (any fixed b), or alpha=2/5 and b>1/5. For b=0, alpha<2/5 the integral is bounded by C/(2-5 alpha). At the parabolic scale alpha=1/2 the estimate does not give integrability; a divergent majorant is not a divergent physical pressure.

At active maximal strain pairs let U_near bound the positive part of rotation minus near pressure Hessian, and choose D>=0 below the diffusion damping for all active pairs. Then the full source is bounded above by U_near+F_far, with F_far=(102/pi)E(0)/rho^5. With z=tau L, c_near=tau^2 U_near and d=tau^2 D, the full comparison has source c_near+tau^2 F_far-d. Defining H_near=int[2-c_near+(z-1)^2+d]ds, the corresponding full deficit H is bounded below by H_near minus a finite explicit constant. Thus a sufficient L^1 condition on exp(-[H_near+z]/3) is unchanged by the far contribution at these mesoscopic radii. All active maxima are covered, no fixed core assumption. The unresolved part is near pressure + rotation + diffusion on the same actual path. No uniform restriction from energy alone at the parabolic scale is claimed.

Negative controls z=1-a/(2+s), a in [0,2], d=0, c=z'+z^2+z satisfy equality. H=3a log((2+s)/2)+z(0)-z(s); exp(-(H+z)/3) is integrable iff a>1. Critical a=1 fails. These are scalar comparison controls, not finite-energy NS solutions. E=1+4 sqrt(1-t), Z=(1-t)^(-1/2), nu=1 is another scalar control satisfying E'=-2Z with finite integral and divergent Z. The integrated dimensionless D budget equals 6 for this control, not a proof of PDE realizability.

## 3. Viscosity clock and energetic bounds

For fixed physical initial u0, u_nu(x,t)=nu v(x,nu t) with v viscosity 1 and initial u0/nu. Hence T_peak(nu,u0)=T_peak(1,u0/nu)/nu for corresponding well-defined peaks, not a universal inverse-viscosity law at fixed u0. At a true maximum of M=|omega|>0, xi dot Delta omega<=0. Define curvature length ell^2=M/(-xi dot Delta omega) when the denominator is positive; instantaneous material growth rate is sigma-nu/ell^2. For global Z define ell_Z^2=2Z/Q and weighted sigma_bar=P/(2Z). Then Z'/(2Z)=sigma_bar-nu/ell_Z^2. These exact local/global clocks differ; neither is the log-time source threshold 2.

Energy gives meas{t in regular interval: Z(t)>=A}<=E(0)/(2nu A), including any number of episodes, but allows summably short high-amplitude intervals. If a globally regular solution initially has strict Z growth it must return below its starting Z before E(0)/(2nu Z(0)); the statement assumes existence to that horizon and does not prove it.

For eta=P_+/(Z^(3/4) Q^(3/4)), maximizing eta Z^(3/4) Q^(3/4)-nu Q over Q gives Z'<=27 eta^4 Z^3/(256nu^3). On a dyadic first-hit interval from Z_k to 2Z_k, define H_k=int eta^4 Z dt/int Z dt. Integrate (1/Z)' to obtain Delta E_k>=256nu^4/(27 Z_k H_k), with this explicit normalization. A bound Z_k H_k<=C(k+1) implies harmonic divergence of total energy cost. Its PDE premise remains unproved.

Status: global NS UNKNOWN. No changes to main, Work branches, registered routes, or proof memory. Native exact control classifications test only finite formulas, not continuous integrability or the localization lemma.
