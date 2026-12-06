# NS R3 GLOBAL-BRIDGE02 — localized critical vorticity mass and speed-doubling handoff

One manual, non-recurring research iteration under shared issue #291. No changes to schedules, existing workers, main, active registry, proof memory or prior certificates. Domain: same classical unforced incompressible R3 NS solution with viscosity nu>0, smooth finite-energy prefix with sufficient derivatives and decay; T is hypothetical finite first maximal time. No claim of novelty or global regularity. Read #290 at 18e0a36b060e486a299e6f0e646f134a8388325a, #289 at 7b04eb1286c16f4142aa1fe694269dd10e822b97 and #283 recent comments including 7458030350. #290 dedicated run 47654173750 arithmetic PASS; #289 dedicated run 47643749370 success metadata, continuum review pending. This is a new inactive bridge, not a CORE admission.

## 1. Universal instantaneous local velocity-vorticity estimate

At any smooth time, any center x, and physical radii 0<r<=R/2, let chi equal 1 on B_R(x), be supported on B_2R(x), with 0<=chi<=1. Write omega=curl u, M=sup_t ||u||_2. Let v=curl(-Delta)^(-1)(chi omega). The whole-space Biot-Savart kernel is bounded in absolute value by C |z|^(-2), so the classical Hardy-Littlewood-Sobolev inequality I_1:L^(3/2)->L^3 gives
    ||v||_3 <= C ||omega||_L^(3/2)(B_2R).
Since -Delta u=curl omega by div u=0, h=u-v is componentwise harmonic on B_R; no solenoidality of chi omega is required for this identity. The harmonic mean-value estimate and Cauchy-Schwarz give
    sup_B_(R/2) |h| <= C R^(-3/2) ||h||_L2(B_R)
      <= C R^(-3/2)(M+C R^(1/2)||v||_3).
Hence
    ||u||_L3(B_r(x)) <= C0 ( ||omega||_L^(3/2)(B_2R(x)) + M r/R^(3/2)).
Constants are independent of center, radii, viscosity and time. Instantaneous localization, no moving-cutoff derivatives. The second term accounts for the harmonic velocity generated outside the vorticity reconstruction region; it is not mechanical energy input. This estimate uses exact PDE kinematics, not a finite periodic grid or presumed vortex symmetry. Standard references: Hardy-Littlewood-Sobolev theorem and harmonic mean value property.

## 2. P/K handoff: a critical localized vorticity-mass criterion

Use the K-POTENTIAL fixed truncation f_Lambda(q)=q^2/(2 sqrt(Lambda)) for q<=Lambda, and (2/3)q^(3/2)-Lambda^(3/2)/6 above. Define the actual high-vorticity mass
    Q_Lambda(t,x,R)=int_{B_2R(x)} 1_{|omega|>Lambda} f_Lambda(|omega|) dx.
For q>=Lambda, f_Lambda(q)>=q^(3/2)/2. Split the norm in section 1 at Lambda; low part <=C Lambda R^2. Consequently
    ||u||_L3(B_r(x)) <= C1[Q_Lambda(t,x,R)^(2/3)+Lambda R^2+M r/R^(3/2)].
No assumed K-potential threshold is used. Do not equate this local mass with K, W, H or phase dissipation. Normalize viscosity to 1 for the following P interface: v(x,t')=u(x,t)/nu, t'=nu t, normalized pressure p/nu^2; all subsequent M, omega, Lambda and times in this paragraph refer to v. For nonzero M set ell=M^2, r=2rho=2a(T-t)^alpha with 0<alpha<1/8, R=sqrt(ell r); eventually r<=R/2. Then
    L(s)=||v||_L3(B_r) <= C1 Q_Lambda^(2/3)+epsilon(t),
    epsilon(t)=C1[Lambda ell r+(r/ell)^(1/4)] ->0.
Here ell is the energy length in viscosity-one units; dimensional version ell=M^2/nu^2 and the harmonic term is nu(r/ell)^(1/4).

Subject to independent review of #290's uncut identity, outer-pressure estimate and weighted absorption, define g(z)=(z+z^2/2-1)_+ and C_P as its analytic absorption constant. Monotonicity gives the new sufficient pointwise-in-center criterion
    int_{s0}^infinity g(C_P[C1 Q_Lambda^(2/3)+epsilon(t)]) D_phase(s) ds < infinity.
This implies #290's criterion and local regularity at that center under its suitable continuation hypotheses. In particular eventual Q_Lambda below a sufficiently small fixed positive mass makes the integrand zero; at a hypothetical singular point the weighted excess must diverge. No claim that Q is universally small or that K's weighted excess controls this new integral. This is a concrete dependency for K/Z to attack with actual signed vorticity-mass evolution, accounting for all transport, cutoff terms and concentration.

## 3. B/K/Z handoff: necessary persistence of local high-vorticity mass on speed-doubling windows

Return to physical nu>0, M=sup||u||_2, ell=M^2/nu^2. Let [a,b] be actual consecutive first speed-hitting times L and 2L as in #289, all on one smooth solution. Use #289's mild estimates with constants C_B=14, C_H=2, K_g=104 C_H C_B=2912, conditional on their independent continuum review; rederive the finite-window use here. Delta=b-a>=nu/(64 C_B^2 L^2). Set
    w=nu/(256 C_B^2 L^2), h=nu/(26 C_B L)^2.
Since h+w<Delta, the Lipschitz estimate of #289 on [t-h,t] applies for every t in [b-w,b] (the bound ||u||inf<=2L holds throughout). Thus ||grad u(t)||inf<=K_g L^2/nu uniformly there. The mild formula from t to b gives 2L<=||u(t)||inf+8C_B L^2 sqrt((b-t)/nu), hence ||u(t)||inf>=3L/2 throughout this terminal subwindow. At each such t choose x_t with |u(t,x_t)|>=5L/4, no need to attain a supremum. On B_r(x_t), r=nu/(4K_g L), Lipschitz continuity yields |u|>=L and
    ||u||_L3(B_r(x_t)) >= c_v nu, c_v=(4pi/3)^(1/3)/(4K_g)>0.
Take R=sqrt(ell r). For sufficiently large L (depending on M,nu,Lambda), r<=R/2 and C1[Lambda R^2+nu(r/ell)^(1/4)]<=c_v nu/2. Section 2 then forces
    Q_Lambda(t,x_t,R) >= (c_v nu/(2 C1))^(3/2)>0
for every t in [b-w,b]. In particular the supremum of Q over centers stays above this critical mass for the whole subwindow, on arbitrarily small spatial scales in a hypothetical sequence of completed first speed doublings. Centers can move; this is not a fixed-center PHASE trajectory. At each such window #289 also gives its independent positive net band-work charge c_* nu^3. There is no established bound on sums of these charges.

Thus a uniform local-mass tightness criterion
    lim_{R downarrow 0} limsup_{t up T} sup_x Q_Lambda(t,x,R)=0
would exclude finite maximal time (using unbounded speed at first breakdown as in #289). A weaker sufficiently-small limsup at the relevant window scales also suffices. This is a conditional cross-campaign regularity route; no uniform tightness has been proved. A fixed center with small mass does not exclude other centers.

## 4. NEMESIS: exact scaling and energy-only obstruction

For a fixed nonzero compact smooth divergence-free profile w, u_a(x)=a^(-1)w(x/a), omega_a=a^(-2) curl w(x/a). Then ||u_a||_2^2=a||w||_2^2->0, while int |omega_a|^(3/2)=int |curl w|^(3/2)>0, and Q_Lambda(t,0,R) tends to (2/3)int |curl w|^(3/2) as a->0 whenever B_2R contains its shrinking support. This follows by scaling and dominated convergence at fixed Lambda. Scaling the amplitude of w can make the limiting critical mass arbitrarily large. These are different initial fields, not one actual NS trajectory. Thus global energy bounds, shrinking geometry, or a bounded global truncated mass alone cannot imply local mass tightness uniformly across such fields. Do not infer a finite-time blowup from this control. Also ordinary time-integrated Q can be finite despite a positive critical mass on each subwindow of length O(L^-2); time weighting matters. No claim that the #290 weighted integral is forced to diverge by the moving-center window lower bound alone.

## 5. Next gate

K-POTENTIAL and Z-COLLAPSE: derive a bound on local Q excess (or tightness) from actual vorticity dynamics on successive first-doubling windows, or falsify a proposed bridge. PRESSURE-BAND: connect signed net pressure charge to evolution of Q, not by identifying inequivalent functionals; keep all spatial transport terms. PHASE: audit #290 and use only a verified sufficient bound on the same weighted time/center. G: the independent ESS route remains available (bounded global L3 implies continuation, Escauriaza-Seregin-Sverak 2003 DOI 10.1070/RM2003v058n02ABEH000609); no need for every route to close. Global regularity UNKNOWN.

Local exact arithmetic replay: 289 scaling/first-window cases, 256 truncation cases and 64 scale/ledger cases; source SHA256 65912364037f65e287ef903b24eefaa622ffac23423cc6945c99147d805ecb79. This only tests constants/exponents/finite controls, not HLS, harmonic PDE, the continuum proof, trajectory or native CORE. CI requested via PR-only workflow. Independent continuum/NHC review pending; no admission, no novelty claim.
