# NEMESIS — critical-window time evolution, Gaussian Hermite loss and renewal
17 Dec 2026 local. Prewrite HEAD 7702d0d8c96e648e4ceb4dcb3672c9e3997ae484. Additive to 471a930f and 7702d0d8, not a new spectral budget. No bibliographic novelty claim. DSS hypotheses as before: smooth divergence-free rotated-periodic W, sufficient decay of W, q and derivatives, all displayed integrals finite. Nonzero profile, viscosity nu>0.

At critical similarity filter sigma=nu, write U=H_nu W, T=H_nu(W tensor W)-U tensor U, k=tr T/2, P=-sym grad U:T, D=nu H_nu(|grad W|²). The flux of the prior local equation equals kU+J, where at each center y, dW=W(y+Z)-U(y), Gaussian Z~N(0,2nu I),
    J= (1/2) E[|dW|² dW]+E[(q(y+Z)-H_nu q(y)) dW].
This follows by expanding the third-order filtered energy flux. It includes the full advection and pressure covariance, not just pressure. Put v=U+y/2. Then
    (partial_s+v.grad) k=-k+P-D-div J.
Gaussian Poincare gives D>=k pointwise. A stronger exact loss decomposition follows from expansion W(y+sqrt(2nu)z) in normalized multivariate probabilists' Hermite polynomials of standard Gaussian z. Let c_alpha be vector coefficients; the degree-zero coefficient is U, degree-one coefficients are sqrt(2nu) partial_j U by Gaussian integration by parts. Parseval and Gaussian derivative identity yield
    2k=sum_{|alpha|>=1}|c_alpha|²,
    D=(1/2)sum_{|alpha|>=1}|alpha| |c_alpha|²,
    E=D-k=(1/2)sum_{|alpha|>=2} (|alpha|-1)|c_alpha|² >= k-nu|grad U|² >=0.
All are pointwise center identities (Gaussian Sobolev H1 suffices); E is not an extra physical energy loss, just a split of D. The first-degree covariance is precisely the matrix used in 7702d0d8. Higher degrees quantify nonaffine velocity fluctuations and the extra loss relative to Gaussian Poincare. Thus exact local dynamics
    D_v k=-2k+P-E-div J.
Using prior sharp relaxed matrix inequality P<=8/(9sqrt(nu)) k^(3/2), get
    D_v k <= -2k+8/(9sqrt(nu)) k^(3/2)-E-div J.
Conditional trajectory statement: if div J>=0 along a v-trajectory and k starts below 81nu/16, k decays at least exponentially with rate 2-8sqrt(k_initial)/(9sqrt(nu))>0 on that interval. More generally if -div J<=gamma k, gamma<2, threshold is k< (9(2-gamma)/8)^2 nu. This does not control flux divergence from NS. At a positive space-time maximum of a smooth rotated-periodic k (attained by spatial decay), D_v k=0, so inward unresolved flux must satisfy
    -div J >= 2k-8/(9sqrt(nu)) k^(3/2)+E.
In particular, at peak below 81nu/16 there must be strict inward flux. No universal peak bound or flux sign proved.

Time history of concentration: put Q=int k, Z2=int k², V=Q²/Z2, R=Q/V=Z2/Q. On compact smooth time intervals, integration using div v=3/2 gives exactly
    Q'=-Q/2+int(P-E),
    Z2'=-(5/2) Z2+2 int k(P-E)+2 int grad k.J,
    (log R)'=-2+2 int k(P-E)/Z2-int(P-E)/Q+2 int grad k.J/Z2.
These distinct weights show why signed energy balance alone does not determine concentration: the same P-E is weighted by k in the second moment and unweighted in Q. The pressure part is 2 int grad k.J_p/Z2; sign not universal. At a hypothetical DSS cycle the mean of the three source terms in the last line must be exactly 2. This identity is equivalent to the prior Q and volume balance, not an independent extra budget. Along a characteristic the exact integrating-factor formula is
    k(s)=exp(-2(s-a)) k(a)+int_a^s exp(-2(s-r))[P-E-div J](r,y(r)) dr.
No pressure/transport sign assumed. The unresolved dynamical target is the joint source and flux at concentrating regions rather than more static shape bounds.

Actual time-dependent exact NS control (new diagnostic, not new DNS): on normalized (2pi T)^3 use u=(exp(-nu t)cos y+0.7 exp(-4nu t)cos(2y),0,0), nu=.1, physical moving heat width h=nu(2-t), 0<=t<2. This is an exact smooth unforced heat shear; pressure and nonlinear transport contribution vanish. Filtered velocity is independent of t because h'=-nu. Direct physical critical-window balance k_t=-nu H_h(|grad u|²), with no dilation term in physical coordinates. Gaussian Hermite bound D_phys>= (2k-h|grad U|²)/(2-t) by applying the same variance identities at width h. Executed independent numpy spectral quadrature over 191 time samples in [0,1.9], N=32,64,128 y nodes (analytic solution, modes resolved exactly in ideal arithmetic, no evolved grid or dt). Analytic derivative of filter and field evaluated separately. Maximum absolute residual of k_t+D_phys 5.4124e-16,3.4695e-16,2.5674e-16 respectively. Minimum gap of stronger dissipation bound 1.1843777e-6 on all three. At t=0,.5,1,1.5,1.9, Q physical normalized means .180187665,.116011225,.067413151,.029788511,.005445223; V=.660550936,.616202202,.567731511,.513972715,.466830573; R=.272783907,.188268112,.118741254,.057957378,.011664239. Thus V can shrink while k, Q and density R decline; shrinking effective volume alone is not blowup. Numerical evaluation of exact analytic time history, not actual AB data, no R3 inference or independent continuum certificate.

Operational: main and recent Actions checked, latest run 49915322266 unchanged; no new artifacts analyzed or workflow dispatched. Actual AB certificate/profile still unavailable from last audit. No DNS, interval certificate or evolved grid/dt refinement. Next single priority: obtain phase-resolved joint signed P-E and J at maxima and in moment integrals for actual AB profile or independent full-field evolved controls; no further static bounds without new information. No contradiction; global R3 open.
