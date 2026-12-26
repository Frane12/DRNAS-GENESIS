# DRNAS YOYO — adaptive complementary sector on critical-product records

24 December 2026. **Exact a priori signed storage inequality, valid on full smooth unforced 3D NS prefixes on R³ (adequate decay) or periodic mean-free flows. No global proof.** This is a new allocation in the critical EZ record criterion of CRITICAL-PRODUCT-RECORDS.md, using the physical material-sector identity already derived in N192-COMPLEMENTARY-SECTOR/README.md. The adaptive cutoff is NOT the fixed dimensionless lambda=1 used for the N256 diagnostic. Keep these separate.

## 1. Baseline and critical record identity (full-Z convention)
E=||u||²/2, Z=||omega||², H=Z'/2=P-D, E'=-nu Z. Put a=-Delta u, m=Z/(2E), c=a-mu, L=u×omega, d0=nu Z²/(2E). Then
    h=L·c-nu|c|²,
    H=integral h-d0,
    K=H-d0=integral h-2d0,
    (EZ)'=2E K.
This is the same d0 as in the older half-enstrophy N256 files. Let M_p=max_{s<=t} E(s)Z(s), rho=log(M_p/M_p(0)), gamma=nu Z/E, N=M_p/E. Thus N>=max_{s<=t} Z(s), N'/N=rho'+gamma>=0 a.e. On advancing product records N=Z, rho'=2K/Z>0. Let j_p=K_+²/Z³ on advancing product records and zero elsewhere. Finite integral j_p bounds the critical product and suffices for R³ regularity by the established L-infinity_t L³_x continuation theorem; even O(1+rho²) action growth is enough by the finite-energy-tail argument. This is a known implication combined with the exact DRNAS clock, not a proof of the required bound.

## 2. Choose the moving physical cutoff using one baseline debit
Set
    ell(t)=2nu² N/E=2nu² M_p/E²,
    chi=|L|²-ell |omega|²,
    B={chi>0}, A=complement,
    S=N^-2 integral chi_+ >=0.
The threshold ell is a squared transverse velocity, dimensions consistent. Unlike a fixed arbitrary lambda or current-Z normalization, ell'/ell=rho'+2gamma>=0 even off advancing records; there is no reset. At omega=0 use the polynomial chi, not division by |omega|.

At advancing product records N=Z, so on A
    H_A=integral_A h <= (1/(4nu)) integral_A |L|²
                         <= ell Z/(4nu)=d0.
This uses the actual same square completion, not a separate viscous reserve. Hence
    K=H_A+H_B-2d0 <= H_B-d0.
At these records put f_B=integral_B |omega|²/Z in [0,1]. Completing the square on B gives the exact improvement:
    H_B-d0 = Z² S/(4nu) - d0(1-f_B)
                            - nu integral_B |c-L/(2nu)|².
The last TWO terms are genuinely nonpositive. There is no additive lambda² energy term in this record-action upper bound: the chosen cutoff's baseline cost is absorbed by d0 exactly. Consequently on all times
    j_p <= Z S²/(16nu²).
On nonrecord times j_p=0; the claimed H_A<=d0 is ONLY on product records (off them N/Z can be >1). No assumption is made that the numerical fixed-lambda=1 remainder equals the adaptive remainder.

## 3. Exact nonnegative stock, with cutoff and diffusion payment all times
Set F=E S²/(16nu³)>=0. The original energy identity gives
    F' + j_p <= E S S'/(8nu³).
For T=D_t-nu Delta, Q_L=-grad p×omega+u×S_u omega-2nu sum_j partial_j u×partial_j omega (S_u sym grad u), the same polynomial product rule gives
    T chi = Q0 - ell' |omega|²,
    Q0 = 2L·Q_L -2nu|grad L|² -2ell omega·S_u omega +2nu ell|grad omega|².
Material divergence vanishes for smooth solutions. Convex positive-part truncation gives the exact signed storage law (a.e. in time in the distributional formulation):
    S' +2(rho'+gamma) S +nu N^-2 Bdry
         +ell' N^-2 integral_B |omega|²
      = N^-2 integral_B Q0,
where Bdry is the nonnegative diffusion defect of chi_+; for a regular interface Bdry=integral_{chi=0}|grad chi|. Degenerate levels are handled by smooth convex approximation, not an asserted sharp-interface derivative sign. For this stock, moving cutoff enlarging the low region and viscosity at the interface give FAVORABLE signs everywhere. The stock vanishes on the interface, so no additional material-crossing source is introduced. This is not the signed H_B boundary transfer (which can have either sign).

Combining the two displayed inequalities:
    F' + j_p
        + E S²(rho'+gamma)/(4nu³)
        + E S Bdry/(8nu² N²)
        + E S ell' integral_B |omega|²/(8nu³ N²)
      <= E S/(8nu³ N²) integral_B Q0.
This is one alternative nonnegative composite ledger: record action, actual boundary diffusion, and favorable movement of the threshold all retained ONCE. Do not combine as independent dissipation reserves with the previous fixed-threshold storage or the Lamb-field ledger. In particular every time set S<=K0 has closed j_p integral <=K0² E0/(16nu³) by energy; arbitrary disconnected intervals allowed. The right-hand side for unbounded S is NOT controlled here.

## 4. Explicit geometric source splitting
At omega!=0 write r=|omega|, xi=omega/r, a_parallel=u·xi, v=u-a_parallel xi, alpha=xi·S_u xi. The pressure + strain parts of Q0 exactly equal
    2 alpha chi -2 r² v·(grad p + a_parallel S_u xi).
Pure aligned stretching multiplies chi, hence vanishes on its level interface; transverse rotation and pressure remain coupled as in the previous exact derivation. The remaining viscous terms are precisely the mixed product-rule terms of Q0 above. No sign assumed for them.

In the normalized stock equation, the 2(rho'+gamma)S term acts as the subtraction 2(rho'+gamma)chi on B. In particular the portion of 2alpha chi with alpha<=(rho'+gamma)/2 can be absorbed by at most half that normalization term; the rest of the normalization remains. This is a true lower aligned-stretch sector elimination, not a pointwise upper bound for alpha on all B. The high strain excess, transverse pressure/rotation and mixed viscous terms still need a signed cumulative estimate. A bare assertion that their sum is nonpositive would be circular.

## 5. What the actual fixed-cutoff N256 diagnostic shows
The native convention in N256 is Z_old=Z/2, lambda=1, with ell_fixed=lambda Z_old, different from this adaptive cutoff. Independently verified segment 2 (t=2.96 to 3.12) has H_B=.2060180434 -> .1129569986, d0=.2475524246 -> .2881577715, C_B=H_B-d0=-.0415343812 -> -.1752007729. The drop .1336663917 separates EXACTLY into raw signed H_B drop .0930610448 (69.6219%) and baseline increase .0406053469 (30.3781%). While H>0, d0'=d0(4H/Z+gamma)>0 is forced by the energy/enstrophy law. This baseline increase is real mean-frequency dissipation, distinct from apparent normalization. The raw signed stock drop is a separate numerical observation, not a proved monotone law. The local boundary flux of h remained positive in the sampled estimates, so its disappearance cannot be assumed. No projection from fixed lambda to ell(t) is claimed. The signed complement's sampled action is zero on this N256 segment, but total H positive and J still increasing; only numerical evidence on one accepted prefix.

## 6. Status and proof obligation
The moving-cutoff and positive boundary-diffusion terms have definite favorable sign for this independently defined stock; the simple additive constant in the previous fixed-threshold action upper bound is eliminated on the product records by a single d0 allocation. These are closed pieces of the actual dynamics. The full interior coupled Q0 right side is not bounded by the energy budget here, so one cannot claim F'+j_p<=CZ or universal regularity. Need mathematical cumulative control of genuine pressure, strain and mixed gradient recharge through arbitrary critical-product records. No separate energy payment and no unproved replacement advertised as a closed lemma.
