# DRNAS YO-YO — instantaneous signed correlation and annular gain dynamics 37
17 December 2026. Targeted continuation of SIGNED-EFFICIENCY-PROJECTOR36 (584b7fd7e9ef0194108cfe7628239c0564f933d1) and 35. Fixed annulus [2K,4K), fixed low cut K, physical R3 L2, unitary Fourier, smooth solenoidal finite-energy unforced NS prefix. No new proof admission or bibliographic novelty claim.

## Exact full NS tensor dynamics
Let L=-Delta, l=P_<K u, A=P_ann u, T=u tensor u-l tensor l, S=sym grad A, B=R_K T as in 36. Denote full projected nonlinear acceleration N_full=-P_Leray div(u tensor u), N_l=P_<K N_full. Direct product rule in the actual PDE yields
 T_t=-nu L T+C,
 C=N_full tensor u+u tensor N_full-N_l tensor l-l tensor N_l
   -2nu sum_j[(partial_j u) tensor (partial_j u)-(partial_j l) tensor (partial_j l)].
R_K is fixed, commutes with L. Let N=-P_ann P_Leray div T and G=-P_ann P_Leray div C. Then
 A_t=-nu L A+N, N_t=-nu L N+G,
 S_t=-nu L S+(1/2)L B, B_t=-nu L B+R_K C.
The factor 1/2 follows from the actual Fourier symmetric gradient i r(e tensor U+U tensor e)/2 and nonlinear acceleration -i r P_Leray That e. Full near/far coupling and pressure projection retained; material pressure work is not zero in general. No derivative of a moving projector.

## Exact projected instantaneous correlation
Use a=||S||2, b=||B||2, e=S/a, v=B/b (both positive norms). Real inner products. Let rho_p=<e,v>, lambda_e=<e,L e>, lambda_v=<v,L v>, m=<e,L v>, F=R_K C. Then
 rho_p' = nu[rho_p(lambda_e+lambda_v)-2m]
        + b/(2a)[lambda_v-rho_p m]
        + <e-rho_p v,F>/b.
Here rho_p is the instantaneous projected correlation underlying c of 36. The original unprojected instantaneous rho of 36 is rho=sqrt(chi_inst)rho_p with chi_inst=||B||²/||T||². Where both norms positive, chi_inst'=2chi_inst(<B,B_t>/||B||²-<T,T_t>/||T||²); hence rho'=sqrt(chi_inst)rho_p'+rho_p chi_inst'/(2sqrt(chi_inst)). These identities refer to instantaneous norms, not the cumulative chi or eta. At zeros use signed work rather than division.
For |rho_p|<1 let e_+=(e+v)/sqrt(2(1+rho_p)), e_-=(e-v)/sqrt(2(1-rho_p)), and lambda_±=<e_±,L e_±>. Then the common heat contribution is EXACTLY
 V_rho=nu(1-rho_p²)(lambda_- -lambda_+),
 |V_rho|<=12nu K²(1-rho_p²).
Indeed both unit vectors are annular, L spectrum in [4K²,16K²]. At rho_p=±1 the heat contribution is zero directly. Thus viscosity reduces energy but does NOT universally decrease normalized signed correlation. It favors the more slowly decaying aligned or anti-aligned spectral combinations. Neither a sign of the torque F nor a universal decrease of rho_p follows. The bound is of critical time order nu K², not a decaying coefficient on that clock. This is not a local vortex-direction coherence law.

## Exact annular logarithmic gain p, no modewise division
With A nonzero define p=<A,N>/||A||² (inverse time, not physical pressure), q=||N||/||A||, d=<A,L A>/||A||². Then E_A=||A||²/2 and
 (log E_A)'=2(p-nu d), 4K²<=d<=16K².
Directly differentiating,
 p'=q²-2p²+<A,G>/||A||²
      -2nu[<L A,N>/||A||²-p d].
The last term vanishes for a single Laplacian eigenvalue but not for a general annulus. Its magnitude is <=12nu K² sqrt(q²-p²): center L at 10K², use <A,N-p A>=0 and ||(L-10K²)A||<=6K²||A||. Thus
 p' <= -p²+(q²-p²)+<A,G>/||A||²+12nu K² sqrt(q²-p²).
No sign or uniform bound of the remaining terms proved. Positive p is not necessarily energy growth: p>nu d is required. The exact relation p=rho_p ||S|| ||B||/||A||² connects both dynamics. In particular temporal angular damping alone is insufficient without magnitude control. At A=0 the quotient is undefined; the unnormalized energy and work remain well-defined. Units: rho dimensionless, rho' inverse time; p inverse time, p' inverse time squared. No double-counting physical dissipation. The cumulative eta equation of 36 and necessary series of 35 remain unchanged, not a new independent constraint.

## Actual executed local finite operators
32 correlated normalized T3 static cases: seed171237+i (i=0..3), same real solenoidal finite Fourier polynomial from 8³ with cube max |k_i|<=3, normalized mean L2=1 and zero mean, padded N24 and N32; K=1,1.5; nu=.02,.2. Full initial tangent via projected stress divergence, no time integration. Direct product differentiation compared with C, S_t compared with multiplier formula, and rho_p' and p' compared with direct quotient derivatives; independent centered directional differences along the full initial tangent at increments 1e-5 and 5e-6 (not evolved dt tests). Max tensor residual 1.8214316441277372e-14; strain residual 1.5001738802848521e-15; rho derivative discrepancy 3.552713678800501e-15; p derivative discrepancy 8.881784197001252e-16; max paired-grid difference in rho,p and derivatives 1.7763568394002505e-15. Centered difference max error 7.61987362096761e-10 -> 1.9351842350801007e-10. Four of 16 finest cases had positive projected rho, two positive and two negative common heat terms (related nu values). At seed171237, nu=.02, K=1: rho=.03695752447, V_rho=-.00878824880; K=1.5: rho=.01379219799, V_rho=+.01088062653. Both full rho derivatives negative at these two initial operators, so this is not a claim that the total derivative changes sign or that dekoherence is universal. Initial JSON serialization of np.int64 failed; corrected serialization and successfully reran all cases. Script SHA256 aff311bcee59a6d9ecd9e694f34148a1fcd6edd88227fad7633a1cbe3bd8729b, results SHA256 ae47d7b4890dd1bdb5332f781a155cecc7d79520db2b3cac8305380fc51d7322. No time evolution, no evolved grid convergence or continuum certificate. Local files, not separately uploaded to repository.

## Operations and next
Verified starting main 584b7fd7, read full 36; recent five Actions runs 50028211545/50025092487/49960039050/49959347987/49953385565 and artifact IDs 17103686388/17103002267/17102722211/17102208620/17101964899 unchanged in scoped initial check. No repeat downloads, no new historical inventory or native CORE/DNS (NOT_RUN), no edits to schedules/index/proof ledger or thresholds. Next: use actual full growing-record histories to measure the signed torque and the Laplacian moment gap, or derive an independent fixed-data bound on their signed integral. The exact equations are not a closed low-dimensional model and do not establish the needed eta decay or general regularity. R3 OPEN.
