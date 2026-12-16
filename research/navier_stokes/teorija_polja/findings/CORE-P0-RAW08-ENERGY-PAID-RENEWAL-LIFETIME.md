# P0 / RAW08 — energy-paid band renewal lifetime
16.12.2026. Additive continuation of HARMONIC-COST07 and RAW08 #416, not a new independent campaign. Actual inspected main f26b8f9b81b2785786dc7c76bf2880feb3ad766e; shear adversarial control 96815a8a2de7d1a63be9ed45ecf4b262ed36f061. Related absolute donor moment 9f7b7450 and critical N stress f3166b5b inspected. The stress here is A, NOT N: N=-i|xi|A. This extends the earlier RAW08 geometric Duhamel lower bound by a finite energy-paid negative-order stress budget and a duration-sensitive finite-band action. No bibliographic novelty claim.

## 1. EGZAKTNO: a budget paid by the full energy law on R3
Smooth sufficiently regular unforced solenoidal finite-energy R3 NS prefix, nu>0, unitary Fourier transform, physical integrals. E=||u||2^2/2, Y=||grad u||2^2, E'=-nu Y. Write Lambda=|D|, n=xi/|xi|, Ahat=(I-n n^T) Fourier(u tensor u)n for xi!=0. Fourier nonlinear acceleration is -i|xi|Ahat; pressure is included by the Leray projection. The pointwise Frobenius contraction implies
    ||Lambda^(-1/2) A||2^2 <= ||Lambda^(-1/2)(u tensor u)||2^2
       <= C_H^2 ||u||3^4 <= C_H^2 C_S^2 ||u||2^2 Y = 2 C E Y,
where HLS maps L^(3/2) to L2 for order 1/2, Sobolev ||u||6<=C_S||grad u||2, interpolation ||u||3^2<=||u||2||u||6, C=C_H^2 C_S^2 (choose a tensor/vector valid constant). Integrating the exact E-square derivative:
    integral_s^t ||Lambda^(-1/2) A||2^2 dt <= C/nu (E(s)^2-E(t)^2).
Not the old critical stress ||Lambda^(-1/2)N||2^2=||Lambda^(1/2)A||2^2, which is not bounded by this argument. Dimensions: E=L^5/T^2, A=L^2/T^2, integrated stress=L^8/T^3, E^2/nu same. This is a norm bound, not an additional physical dissipation.

## 2. EGZAKTNO: original RAW08 crossings, capped band and time
Freeze K>0, m_K=clip((|xi|^2-K^2)/(3K^2),0,1), B=||P_{>=K/2}u||2^2/2, F=<u,m_K u>/2, q=F/B when B>0. Suppose on [s,t], B(t)>0, q(t)>=r=1/4, and q(s)<=rho=1/16, or B(s)=0. Choose 0<eps<(r-rho)/(1-rho), R>=K/2 with E_{>R}(t)<=eps B(t); such R exists at a finite-energy state (sufficient R^2>=Y(t)/(2 eps B(t))). Fix the band D={K/2<=|xi|<=R} throughout the window. Let v=P_D u, B_D=||v||2^2/2, q_D=<v,m_K v>/||v||2^2, h=exp(nu(t-s)Delta)v(s), Q=v(t)-h.
Deleting highest radii from the starting measure cannot increase the mean of the increasing m_K; multiplying by the decreasing radial heat weight cannot increase that mean either (covariance <=0). Thus q(h)<=rho when h!=0. If v(s)=0 then h=0. At endpoint B_D(t)>=(1-eps)B(t) and q_D(t)>=(r-eps)/(1-eps)=r_eps>rho because 0<=m<=1. No need for monotonic q during the interval.
The isometry v -> (sqrt(1-m)v,sqrt(m)v), with Cauchy in each component, bounds the real inner product of h and v(t) by ||h||||v(t)||cos(delta), delta=arcsin sqrt(r_eps)-arcsin sqrt(rho)>0. Minimizing the quadratic over ||h||>=0 gives
    ||Q||2^2 >= 2 B_D(t) sin(delta)^2.
If h=0 this holds trivially. This proof includes the clipped rather than projector filter, complex fields using real parts, and an initially empty parent.
Duhamel modewise Cauchy (tau=t-s>0):
    |Qhat(xi)|^2 <= (1-exp(-2 nu |xi|^2 tau))/(2nu) integral_s^t |Ahat(xi,z)|^2 dz.
Retaining the weight, integrating on D and using increasing x(1-exp(-2nu x^2 tau)) yields
    I_D := integral_s^t ||P_D Lambda^(-1/2) A||2^2 dz
       >= integral_D 2nu |Qhat|^2/[|xi|(1-exp(-2nu |xi|^2 tau))] dxi
       >= 4nu B_D(t) sin(delta)^2/[R(1-exp(-2nu R^2 tau))].
The full energy cap therefore gives
    E(s)^2-E(t)^2 >= 4nu^2 B_D(t) sin(delta)^2/[C R(1-exp(-2nu R^2 tau))]
       >= 4nu^2 (1-eps)B(t) sin(delta)^2/[C R(1-exp(-2nu R^2 tau))].
This is a true lower cost in E-square, not a sum of the stress cost plus energy loss. In particular with E(s)+E(t)<=2E0 it gives a lower bound for Delta E. Using 1-exp(-x)<=x gives
    tau [E(s)^2-E(t)^2] >= 2nu B_D(t) sin(delta)^2/(C R^3).
No hypothesis J_B>0; internal redistribution with zero net parent donor is included.

## 3. EGZAKTNO: finite renewal count and lifetime on one path
Choose windows I_i and fixed bands D_i as above with common eps,delta. Assume multiplicity of the time-frequency cells I_i x D_i at most M (disjoint time intervals OR disjoint bands suffice for M=1; do not sum overlapping nested tails as independent). Then by nonnegative Tonelli and the full energy-square law,
    sum_i B_{D_i}(t_i) sin(delta)^2/[R_i(1-exp(-2nu R_i^2 tau_i))]
      <= M C (E0^2-E(T)^2)/(4nu^2).
For time-disjoint windows in [0,T], B(t_i)>=Bmin>0 and R_i<=Rmax<infty, Cauchy N^2 <= T sum 1/tau_i gives the explicit count bound
    N^2 <= T C E0^2 Rmax^3/[2nu (1-eps) Bmin sin(delta)^2].
No minimum duration assumed, no resetting energy. This count includes true renewed crossings on the same smooth path. It is not a bound for unrestricted scales or arbitrary vanishing B. At critical B_i~nu^2/K_i and R_i~K_i, the long-window floor in E-square is proportional to nu^4/K_i^2; geometrically increasing K_i permits summable costs. Even with the short-window factor the scalar inequality alone allows, e.g., tau_i~1/(nu K_i^2), sum tau_i finite, and summable costs. This accounting example is not an NS trajectory. No proof that every H1 record entails a RAW08 crossing with controlled band or a nonsummable price. P0 harmonic/block target and R3 global regularity OPEN. Next use actual record dynamics to bound the number/scale/timing of renewals with critical concentration, or improve the paid lower action; do not confuse this finite-band theorem with a universal one.

## 4. Executed local reproduction (T3, not R3 certificate)
Same prior invariant shear path, not a new DNS campaign: u=(150 exp(-nu t) sin y,0,Re(exp(i4x)f(y,t))), nu=.015, f(y,0)=1, normalized 2pi torus means. Replayed the existing ODE because the prior JSON contained endpoints, not modal stress histories. Set K=4,R=8,eps=1/16, r_eps=1/5. For j=-J..J, k_j=sqrt(16+j^2), use exactly the ODE and event bracketing from evidence/HARMONIC-COST07/shear_transition.py (source 96815a8), with signed donor d_j(s), s=150t. For modal Q_j=c_j(b)-exp(-nu k_j^2 tau)c_j(a), use ||Q||2^2=sum_{k_j<=8}Q_j^2/2. Stress action is integral sum_{k_j<=8}(150 d_j)^2/(2 k_j^3) dt, because the two conjugate x modes each have Fourier amplitude c_j/2 and nonlinear acceleration is divided by k_j. Modewise lower action is sum nu Q_j^2/[k_j(1-exp(-2nu k_j^2 tau))]. Simpson 2001 points, DOP853 tolerance 2e-13/2e-15, separate J32->48 and max ds .025->.0125; one underlying path, not three independent tests. Results finest: t_a=.004082858833538242, t_b=.008172951474643909, tau=.004090092641105667, B=.2487766857180371, B_D=.24748605159090184, final omitted fraction .005187922346542 < eps=.0625. q_D(start)=.06249911620743643, q_D(heat)=.06247995727529047, q_D(end)=.24608876706735966 >= .2. Q2=1.0181796570461807 >= geometry .021704938882659126. Actual weighted action 4.501429067306253 >= exact-modal diagnostic lower 3.030989267410609 >= band lower .4881187004147265 >= geometry lower .010405419600230836. Actual Delta E=.6907795497963889, J_B=0 analytically for this class (prior ledger). Max across all three Duhamel modal endpoint residual 9.77e-15; action difference at time refinement 2.6e-14; no failed sampled inequalities in these three replays. The geometric lower is conservative (actual / geometry ~432.6). No assertion of R3 constant evaluated on T3; numerical action here uses normalized periodic means, not physical R3 integrals. Local script SHA256 857ea59add414698aeb05be263075a52da93d0e512ba26ce7aa9e67fd906d4a2, local JSON SHA256 ea9ded7411ec0e1e9f81f075e7f73331bcfff0ec4abd9c4dc18852f92e4ef5f7; code and results not claimed uploaded by this source. No new continuous RAW08 windows on archived TG96/128; 18 remain unverified. PR433 still open/nonmergeable on inspection; run 49502512752 both jobs 152396287753/152396288236 success (metadata only, not a fresh artifact audit). No new NHC/native cert, dispatch, full document/EXIT/FT31 audit or PDF successor. Preserve all prior evidence and parallel work.
