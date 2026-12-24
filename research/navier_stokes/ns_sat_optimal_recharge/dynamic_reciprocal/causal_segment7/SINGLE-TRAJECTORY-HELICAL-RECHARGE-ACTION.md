# Single trajectory: joint helical recharge and residence action

24 December 2026. **Uniform, proved whole-history constraint on actual complete-triad renewals on R^3.** Not a proof of the remaining record-action bound or global regularity. Retains the fixed-energy short strong-episode counterexample and all previous signed partitions. Crucially this is for one actual solution, with arbitrarily many renewals, including phase reversal and persistently positive feeding.

## 1. The single existing fractional temporal/viscous action

Use the project's conventions E=||u||_2^2/2, Z=||curl u||_2^2, D=nu||Delta u||_2^2, P=< -Delta u,b>, H=P-D=Z'/2, M(t)=max_{s<=t} Z(s), L=log(M/Z0), g=M^-3, for a nontrivial smooth solenoidal finite-energy H^1-continuation prefix. The actual Navier-Stokes equation is

 u_t + nu Lambda^2 u = b = Leray(u cross omega), Lambda=sqrt(-Delta).

Preserve the earlier energy and weighted palinstrophy clocks, and the fractional nonlinear estimate ||Lambda^(1/2)b||^2 <= C Z D/nu (from Fourier convolution Cauchy-Schwarz, with integral |p|^-2|k-p|^-2 dp=C/|k|). Squaring the full equation exactly gives

 ||Lambda^(1/2)u_t||^2 + nu^2||Lambda^(5/2)u||^2
       + nu dX/dt = ||Lambda^(1/2)b||^2,  X=||Lambda^(3/2)u||^2.

Since g is nonincreasing, the previous GLOBAL-FRACTIONAL-RESPONSE-CLOCK.md yields

 A(T)=int_0^T g [||Lambda^(1/2)u_t||^2 + nu^2||Lambda^(5/2)u||^2] dt <= C(u0,nu),
 nu g(T)X(T) + nu int_0^T (-g')X dt <= C(u0,nu).

The same proof uses int D/M^2 finite and Z<=M. Initial X can be taken finite for admissible smooth data; with only H^1 regularity, start at a positive smooth time and use its data as reference. No bound on a minimum energy or on number of record episodes is assumed. The second clock is normalization bookkeeping, not a second physical heat term. The first is ONE joint positive action, used below once with a fixed constant.

## 2. A signed complete-triad state, with no moving cutoff

For wavevectors a+b+c=0 assign the helicities, U_i=hat u_(sigma_i)(i) for i in {a,b,c}, rho_i=|i|, r_i=rho_i^3|U_i|, r=min(r_a,r_b,r_c). Use the exact symmetric real gamma from ACTIVE-HELICAL-TRIAD-EFFECTIVE-AMPLITUDE.md: all six signed deformation contractions divided by rho_a rho_b rho_c, evaluated using actual unit complex vectors U_i/|U_i|. In particular |gamma|<=1, and its sign includes the actual relative phases, geometry and cancellations of each complete triad. Use the same fixed Fourier normalization.

Define y=gamma r (a SIGNED state), W=(rho_a^2 rho_b^2 rho_c^2)^-1 and K=rho_a^2+rho_b^2+rho_c^2. The exact complete triad's contribution to P is C_F W y r_mid r_max, where r_mid and r_max are the two other ordered amplitudes. Define y=0 if any mode vanishes (the production then also vanishes). All formulas use the instantaneous full field; no differentiation of changing high/weak/strong masks is taken. In particular crossing a classification threshold by normalization alone does not count as real helical renewal.

Along any actual temporal path,

 |y|^2 <= min_i (rho_i^6 |U_i|^2),
 |dy/dt| <= C sum_i rho_i^3 |dU_i/dt|.                         (1)

Proof: away from zeros, |dr/dt|<=sum rho_i^3 |dU_i/dt| a.e. (minimum of finitely many absolutely continuous functions); derivative of each normalized complex vector is bounded by 2|dU_i/dt|/|U_i|. Each term in gamma is a bounded trilinear contraction, hence |d gamma/dt|<=C sum |dU_i/dt|/|U_i|. Multiplication by r cancels all small denominators since r<=rho_i^3|U_i|. At zero amplitudes use continuity y=0; the estimate extends across all vanishing intervals by absolute continuity. Finite smooth prefixes allow measurable Fourier representatives absolutely continuous in time almost everywhere, and Fubini gives the same for almost every triad. Thus (1) holds without monotonicity or lower bound on any helical amplitude.

## 3. Finite joint triad action over the ENTIRE history

Let dTri denote integration over a,b with c=-a-b, summed over all eight helical assignments; null zero-frequency sets may be ignored on R^3. The convolution identity

 int R^3 W(a,b,-a-b) db = C rho_a^-3,
 int R^3 (W/K)(a,b,-a-b) db <= C rho_a^-5

holds by scaling, rotation and integrability of |b|^-2|a+b|^-2, and K>=rho_a^2. The analogous identity holds for any of the three receiving labels. Using (1), then integrating the other two partners before a modal bound, gives

 int dTri (W/K) |y_t|^2  <= C sum_sigma int rho |dU_sigma/dt|^2 dk,
 int dTri W K |y|^2      <= C sum_sigma int rho^5 |U_sigma|^2 dk.

For the first line the factor rho_i^6 multiplying |dU_i/dt|^2 integrates to at most C rho_i after the W/K partner integral. For the second, K|y|^2<=sum_i rho_i^8|U_i|^2 and the W integral gives rho_i^5. Helical orthogonality leaves exactly the fractional norms of u_t and u. All nonnegative integrals are justified by truncation/Tonelli, with no frequency-dependent count of participating partners. In particular,

 Q(T)=int_0^T g int dTri W [ |y_t|^2/K + nu^2 K |y|^2 ] dt
       <= C A(T) <= C(u0,nu).                                  (2)

This is the actual full-history joint recharge/occupation action. It accounts for phase rotation as well as helical modal amplitude and its viscous response. The Fourier partner measure is essential: it prevents multiplying the cost of one mode by an uncontrolled number of triads. All helicities, all wavevectors, all transfers, and simultaneous reactivations are included. Pressure is retained in the projected actual time derivative; we have not assigned the same physical D as a new independent drain in each triad.

## 4. Explicit duration-dependent cost of each real renewal or reversal

For ANY measurable family of disjoint time intervals [s_j,t_j] per triad (intervals of different triads may overlap arbitrarily), put tau_j=t_j-s_j, A_j=y(s_j), B_j=y(t_j), lambda_tri=nu K. Since g(t) is nonincreasing, the contribution to (2) over a single interval is bounded below by the following exact endpoint action:

 g(t_j) W nu [ (A_j^2+B_j^2)coth(lambda_tri tau_j)
                   - 2 A_j B_j csch(lambda_tri tau_j) ].       (3)

Proof: for fixed endpoints and K, the unweighted positive quadratic action is minimized by
 z(s) = [ A_j sinh(lambda_tri(t_j-s)) + B_j sinh(lambda_tri(s-s_j)) ] / sinh(lambda_tri tau_j).
Then z''=lambda_tri^2 z. Writing y=z+h with h zero at both endpoints makes the cross term vanish by integration by parts. The exact action of z follows from [z z']/K at the endpoints. This proves (3) for all paths, not only a guessed optimum or a presumed exponential relaxation of the actual fluid.

Summing (3) over every interval and integrating dTri gives a bound by the SAME Q(T) in (2), uniformly for arbitrarily many reactivations. In particular the following simpler lower costs are ALSO true (alternatives from the same action, not independent additional expenditures):

 g(t_j) W (B_j-A_j)^2/(K tau_j),
 g(t_j) W nu |B_j^2-A_j^2|.

The first is Cauchy-Schwarz on the actual temporal derivative, the second is 2 nu |y y_t| <= |y_t|^2/K+nu^2K y^2. The exact expression (3) captures both very short and prolonged episodes, and a reversal from negative to positive feeding costs more at identical endpoint magnitudes because the signed cross term changes sign. None of these requires that the next episode be weaker.

For a genuine positive recharge from A_j<=theta B_j, B_j>0 with 0<=theta<1, and B_j above the previously defined effective strong threshold alpha(t_j), the first bound gives a contribution at least

 g(t_j) W (1-theta)^2 alpha(t_j)^2/(K tau_j).

Thus a faster actual recharge has a quantifiable inverse-duration price for that same frequency triad and actual field history. Membership changes caused only by a shrinking threshold do not meet the recharge premise. The bound also includes sustained positive feeding with no actual renewal through the occupation term in (2).

## 5. A joint nonnegative stock and its true signed telescoping

Let Y_+=(y_+)^2, Y_-=((-y)_+)^2 and S_+/-=nu g int W Y_+/- dTri. These stocks are nonnegative and finite: W partner integration gives int W y^2 <= C X. Because y is signed, Y_+, Y_- distinguish actual positive and negative complete-triad production. Their raw variation is bounded without differentiating g:

 nu int g int W (|dY_+/dt|+|dY_-/dt|) dTri
      = 2 nu int g int W |y y_t| dTri <= Q(T).

The equality holds a.e. also at zero by absolute continuity. In particular the actual total filling and discharge of these stocks are finite with the single history weight. Exactly

 S_+/-' = nu g int W (dY_+/-/dt) dTri + nu g' int W Y_+/- dTri.

The first term is the signed raw stock change, including the actual phase/recharge dynamics. Its positive and negative variations telescope; the second is solely increasing-record normalization, never called heat. Its integral is bounded by the previous nu int (-g')X clock. Both signs can be integrated without any claim of monotone discharge. The inequality for raw variations is a consequence of the same (2); adding it as a new independent heat reservoir would be incorrect.

## 6. Exact retained production ledger and the outstanding difficulty

This directly answers a necessary part of the one-trajectory question: actual effective triad renewal, phase reversal, and residence cannot have divergent combined action (2) on that solution. It is an unconditional theorem from the full NS dynamics, with uniform constants on smooth prefixes and no finite-grid assumption. The proof does not infer a future braking sign.

It still does NOT prove the desired bound for the strong record-production complement. That integrand contains W y r_mid r_max: the other two participating amplitudes can be very large even if the minimal effective amplitude y varies little. Nor does (3) give a fixed positive unweighted charge for every episode: frequency, partner weight, record normalization and actual episode duration all matter. Different triads can be active at different times. The exact previously established signed record identity stays

 J_r = int_record g H(P_closed+P_R-D) dt,

with P_closed bounded by epsilon J_r+C_epsilon(1+L^2). No substitution of the triad action for P_R has been justified. The still-open step is to bound the actual cumulative cubic production in that strong sector, taking into account the partner amplitudes and their delayed signed feedback. The fixed-energy continuum stress family remains a mandatory local-adversarial control; it is consistent with the datum-dependent action here. No claim of global regularity is made.
