# NS R3 VORTEX-LOCK17 — adaptive high-speed pressure-source duty-cycle bound

Research-only successor to LOCK16 #250, exact head 9a202981315f8899ae0694493aae633697af4fb9; its arithmetic audit 47503575475 succeeded. Refs #246, #245, #243, GRAND #153. Scope: smooth finite-energy unforced incompressible R3 solution on [t0,T), fixed nu>0, normalized Poisson pressure, sufficiently high Sobolev regularity on compact smooth prefixes, energy equality and usual strong continuation hypotheses. No proof of universal regularity or claim of novelty. No new schedule, main/registry/certificate changes.

## 1. Split pressure by source speed, not by vortex shape
Set m=|u|, W=int m^3, D=int m(|grad u|^2+|grad m|^2), G=||grad u||_2^2, E=||u||_2^2/2. For a measurable positive threshold L(t), let A={m>L}, X_A=||u 1_A||_3. Split normalized p=p_lo+p_hi, where p_lo=R_i R_j(u_i u_j 1_{m<=L}), p_hi=R_i R_j(u_i u_j 1_A). No pressure output is truncated. Let g=(u/m).grad m for m>0 and zero at m=0, Q=int m g^2. Denote P_j=int m p_j g. The exact cubic identity W'/3=P_lo+P_hi-nu D follows from NS; D>=Q (indeed LOCK13's sharper coefficient 5/2 holds). No time derivative of an indicator or threshold is taken.
All C below denote finite universal constants depending only on the indicated fixed inequalities; they can be enlarged consistently, not numerical fitted constants. Riesz L3 boundedness yields ||p_lo||_3<=C L||u||_3, hence by Holder int m p_lo^2<=C L^2 W. Cauchy and Young then give
 |P_lo| <= (nu/4)D + C (L^2/nu) W.
For the high source, Riesz L^(9/4) boundedness and interpolation give ||p_hi||_(9/4)<=C ||u 1_A||_(9/2)^2<=C X_A ||u||_9. With 1=1/9+2/(9/4), and homogeneous Sobolev applied to m^(3/2), 
 V_hi=int m p_hi^2 <= C X_A^2 ||u||_9^3 <= C X_A^2 D.
Define chi_hi=P_hi/sqrt(V_hi Q) when both factors positive, zero otherwise; |chi_hi|<=1. Thus (P_hi)_+<=C (chi_hi)_+ X_A D. The exact pressure residual of LOCK13 can be used to reduce V_hi by projection onto functions of speed, but is not needed here.
Let I={t: P_hi>nu D/2}. If D=0 then P_hi=0 and the time is not in I. On I necessarily (chi_hi)_+ X_A>=c nu with c>0 universal. In particular X_A>=c nu. Also, by Sobolev on (m-L/2)_+, ||u 1_A||_6^2<=C G_hi, G_hi=int_{m>L/2}|grad m|^2<=G. Riesz L3 and Holder 1/3+1/6+1/2=1 give
 |P_hi|<=C G_hi G.
This retains full nonlocal pressure. The inequality does not imply the pressure is localized where its source is high.

## 2. Adaptive threshold from remaining ordinary dissipation
Let H(t)=int_t^T G(s) ds, H0=H(t0)>0. It is absolutely continuous, H'=-G a.e., H(t)->0, H0<=E(t0)/nu. Fix a positive length ell0 and exponent 0<gamma<1. On H>0 and G>0 choose
 L^2=(G/ell0)(H0/H)^gamma.
On G=0 the L2 solenoidal field is zero, all fluxes vanish; define the threshold arbitrarily, e.g. zero. If H=0 the field is zero a.e. on the remaining interval by the same reasoning and no singularity occurs there. Then
 integral_t^T L^2 ds = H0^gamma H(t)^(1-gamma)/(ell0(1-gamma)).
In particular the normalized slow-source recharge integral is absolutely controlled from ordinary energy, without assuming a uniform pointwise bound on L. From ||u||_6^6<=C G^3 follows
 |A|<=C G^3/L^6=C ell0^3 (H/H0)^(3 gamma).
This is a shrinking volume bound, not a ball, fixed center, or geometric isolation. On I, c^3 nu^3<=X_A^3<=L^-3||u||_6^6<=C G^3/L^3. Rearrangement and substitution of L give
 G>=c' nu^2/ell0 (H0/H)^gamma on I.
Consequently the remaining physical duration satisfies the unconditional bound
 |I intersect (t,T)| <= C ell0 H(t)^(1+gamma)/[nu^2 H0^gamma (1+gamma)].
Derive by integrating 1_I <= C ell0 G (H/H0)^gamma/nu^2 and using H'=-G. The high-source volume and active duration shrink to zero, with the latter faster than H in normalized units. Constants independent of geometry, center and number of renewals. Scaling check: G scales lambda, H scales lambda^-1, ell0 scales lambda^-1, L scales lambda, volume scales lambda^-3, duration scales lambda^-2. Threshold chosen from hypothetical future dissipation for analysis, not a predictor.

## 3. Exact remaining conditional global gate
Define Z=log(1+W/nu^3)/3. From section 1,
 Z' <= C L^2/nu + [(P_hi-nu D/2)_+]/(nu^3+W) -nu D/[4(nu^3+W)].
The positive part is supported on I. Hence if
 integral_I G_hi G/(nu^3+W) dt < infinity,
 then Z uniformly bounded, hence uniform L3 on the finite prefix and continuation by Escauriaza-Seregin-Sverak (2003), doi:10.1070/RM2003v058n02ABEH000609, under the stated usual hypotheses. Conversely any finite maximal singular time forces the displayed integral to diverge and forces infinite normalized high-source positive excess. A sufficient condition for that gate (not established) is G_hi/(nu^3+W) <= C H^-p with p<1 on late active times, since integrate against G dt=-dH; a dimensionally consistent constant can depend on the full datum, nu, ell0, T. Logarithmic improvements at p=1 can also suffice. Small active duration alone does NOT give the gate: the instantaneous gain may grow fast enough. No claim that all positive net work lies in I; only work not already bounded by the integrable low-source term is controlled by this set.

## 4. Scalar stress control to reject a false closure
Normalize nu=ell0=H0=1, t0=0,T=1 and gamma=1/2. Let H=sqrt(1-t), G=1/(2H), L^2=1/(2 H^(3/2)), W=1+log(1/H). Then H'=-G and W'=2 G^2. Integral L^2 dt=2 and remaining time 1-t=H^2<=H^(3/2) for 0<H<=1. The lower active G constraint is compatible for all sufficiently late times. Nevertheless
 integral G^2/(1+W) dt = (1/2) log[(2+log(1/H))/2] -> infinity.
Thus a shrinking duty window plus finite ordinary dissipation and the normalized high power upper scale G^2 do not imply bounded cumulative gain. This is ONLY a scalar ledger, not a pressure solution, not a realized velocity field and not an NS singularity. For exact rational controls use H_j=4^-j, t_j=1-H_j^2. Each bin's low budget equals 2^-j; integral G^2 dt is >=15/64 by the minimum G on the bin, while 1+W<=2j+4 because log4<2. The harmonic lower bound for normalized gain diverges. No finite grid extrapolation is needed for either analytic conclusion.
Next: derive actual dynamic control of the high-source gradient activity G_hi, or exploit the signed pressure phase/mismatch to bound the remaining integral. Must use the full PDE, not assign independent time histories to W,G,chi. No universal closure obtained.

## 5. Executed checks and status
Executed exact BigInt rational arithmetic in this turn before committing: {"dyadic_bins":128,"adaptive_threshold_checks":128,"low_budget_checks":128,"duty_checks":128,"adverse_power_checks":128,"holder_index_checks":2,"young_square_checks":512,"scope":"exact scalar ledger and inequality algebra only; no NS simulation, pressure solve or native SAT","universal_regularity":"UNKNOWN"}. These checks cover scalar identities, exponents, Young square and the adverse ledger; they do not verify the PDE inequalities independently and do not compute an NS trajectory. Reproduce node research/challenges/ns_r3_vortex_lock17.js. Independent analytic review pending; native CORE NOT_RUN. PR-only reproducibility audit. Global regularity UNKNOWN. Existing schedule, active registry, proof memory and main unchanged.
