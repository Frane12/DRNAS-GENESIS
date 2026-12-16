# NEMESIS — critical-window flux renewal and duration
17 Dec 2026 local. Prewrite HEAD fe69b6c0594058a04e74e1bb06b6121a36ccd670. Additive to fe69b6c0. No bibliographic novelty claim; no AB refutation.

For the critical similarity Gaussian width nu, use k, U, P, J and E=D-k from fe69b6c0. Derivatives of covariance give grad k=E_G[(W-U).(grad W-grad U)] (E_G Gaussian average). By Cauchy and Hermite loss identity,
    |grad k|² <= 2k [H_nu|grad W|²-|grad U|²]
               <= 4k E/nu,
because nu[H_nu|grad W|²-|grad U|²] = E+(k-nu|grad U|²)<=2E. Here E>=0 is the extra Hermite loss, not kinetic energy. Thus for eta>0,
    2 grad k.J <= 2 eta k E + 2|J|²/(eta nu).
For B=int k² and div(U+y/2)=3/2, exact B'=-5B/2+2 int k(P-E)+2 int grad k.J. Choose eta=1 and absorb the loss ONCE:
    B' <= -5B/2+2 int kP+(2/nu) int |J|².
Define a(s)=5/2-2 int kP/B, f(s)=2 int |J|²/nu. Then
    B(s) <= B(a0) exp(-int_a0^s a) + int_a0^s exp(-int_r^s a) f(r) dr.
For any nonzero rotated DSS profile B>0 periodic, necessarily
    (2/nu) mean_s [int |J|²/B] >= 5/2-2 mean_s [int kP/B].
If RHS is positive, it quantifies required cumulative renewal. The signed production is retained; this does not imply positive signed pressure work or identify flux norm with signed net input. For any interval with 2 int kP/B + 2 int |J|²/(nu B)<=5/2-epsilon, B decays at least exp(-epsilon delta_s), incompatible with recurrence if integrated deficit positive over a period. Upper bounding P by prior covariance estimate yields the sufficient decay condition with 16/(9sqrt(nu))*int k^(5/2)/B in place of its signed contribution. No universal bound on the flux norm is proved. In particular this is conditional, not a duration bound for arbitrary solutions.

Flux decomposition: J=E_G[(W-U)(|W-U|²/2+q-H_nu q)]. If g is the scalar in parentheses, |J|²<=lambda_max(T) Var_G(g)<=2k Var_G(g) by covariance Cauchy. This makes the remaining pressure/third-order fluctuation burden explicit but does not close it from kinetic energy. It is not a second budget. 

Physical moving filter h=nu(T_ref-t), tau=T_ref-t: no similarity drift, E_h=h H_h|grad u|²-k. Same calculation yields |grad k|²<=4k E_h/h, and
    B_t=2 int k(P-(k+E_h)/tau)+2 int grad k.J
       <=-2B/tau+2 int kP+(2/nu) int |J|².
This is the tested identity, not the DSS identity (the extra -B/2 is due to similarity rescaling).

New executed evolved periodic numerical control: unforced 2pi T3, normalized spatial means, nu=.05, T_ref=1, initial u=(sin y+.25 cos z, .2 sin(z+.2)+.15 cos x, sin x+.3 cos y). Fourier-Galerkin RK4, tensor box cutoff max_i |k_i|<=N//3-1; project convective FFT using Leray and calculate pressure qhat=i k dot convhat/|k|² (zero mean). Gaussian filter factor exp(-h |k|²). Evaluate full covariance, flux, exact time derivative from the ODE and h'=-nu at 5 samples t=0,.1,.2,.3,.4. These are separately evolved grids and steps, not same-state padding. N, dt, max absolute B_t balance defect, max sampled violation of B_t upper bound:
    16,.01,2.22315e-10,-.00178420185
    24,.005,3.03577e-18,-.00178420206
    24,.0025,3.46945e-18,-.00178420206
    32,.0025,1.73472e-18,-.00178420206
For N32, dt=.0025, (t,Q,B,Q/V):
    0,.0526962797625873,.0031903658618085,.0605425255099994
    .1,.0472780361027554,.0025766550792224,.0545000446639132
    .2,.0420539695634117,.0020487710132938,.0487176605339132
    .3,.0369590186353328,.0015928390902559,.0430974400188262
    .4,.0319304396772783,.0011987141409136,.0375414229502944
Maximum sampled pointwise difference |grad k|²-4kE_h/h = -.00118639242, and 2grad k.J-2kE_h/tau-2|J|²/nu=-.0000655545343, on N32.
Final normalized B rate terms (physical inverse time): signed production 2 int kP/B=.37124528292814; norm flux bound 2 int |J|²/(nu B)=1.39960369843532; actual signed flux 2 int grad k.J/B=-.01094489537325 = pressure -.00327674642947 + advective -.00766814894378. Hermite loss debit 2 int kE_h/(tau B)=.0778813822690. At t=.1,.2,.3,.4 the signed flux and pressure component are both negative. The norm bound is very loose relative to actual signed transport, so priority should be the signed weighted covariance, not solely the norm. B drops ~62.4%, Q/V ~38.0%. Observed agreement across these small smooth evolved controls does not certify continuum convergence, general behavior or R3. Products in diagnostics evaluated by grid quadrature; no rigorous alias/tail enclosure. No actual AB profile or certified data.

Operational: recent workflow IDs unchanged; latest lemma continuation 49915322266. No workflow dispatched, no new archive analyzed. New analytic flux-duration inequality and actual local periodic RK4 tests executed. Next priority: retain signed pressure/advection in evolved adverse high-production controls or obtain actual AB profile; quantify time-integrated flux deficit. Global R3 remains open.
