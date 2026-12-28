# Fast-stage three-slot signed transfer: direct low reservoir and remote high tails
28 Dec 2026. **PROVED conditional scale-locality of the actual signed flux; no global closure.** In conjunction with 02c3aa4 and 8624e31, under their explicit full rescaled derivative gates. No simulation, no separate dissipation debit.

## Exact diagnostic
For the actual rescaled velocity V on a unit record slab, or its Euler profile, L=-Delta, assume sup_s(||grad V||_2+||LV||_2)<=B. Let m(lambda)=int_0^lambda psi(r)dr be exactly the nonnegative bounded, monotone weighted high-pass multiplier in FAST_STAGE_EULER_PROFILE_SIGNED_FLUX_AND_TIGHTNESS.md, m<=lambda. The same trilinear signed integral is
  F_m(V)=-2 int_0^1 <(V.grad)V,m(L)V>ds.
Leray pressure drops against the full solenoidal m(L)V. No individual donor interaction is suppressed in the actual PDE. Use V_C=P_{r<=|k|<=H}V with 0<r<1<H purely as a diagnostic after evaluating the full velocities. Denote T(a,b,c)=int <(a.grad)b,m(L)c>ds, so that the EXACT difference
  T(V,V,V)-T(V_C,V_C,V_C)
   =T(V-V_C,V,V)+T(V_C,V-V_C,V)+T(V_C,V_C,V-V_C).
This telescopes all three slots without counting overlapping discarded triples twice. Each term in the Fourier representation uses k=l+m with its original complex amplitudes and signs, and translation phases cancel.

## Uniform bound of the signed complement
All unfiltered/projected fields in these terms satisfy ||V||_6<=CB, ||V||_infty<=CB by homogeneous Sobolev/Fourier split, ||grad V||_2<=B and ||m(L)V||_2<=C_m B since |m(lambda)|^2<=C_m lambda. These bounds do not require ||V||_2 finite or uniformly bounded.

Write V-V_C=V_low+V_high. The six required slot estimates are (with fixed dimensional constants):
* low first: ||V_low||_infty<=C sqrt(r)||grad V||_2, since integral_{|k|<r}|k|^-2 dk=4pi r in 3D; pair with ||grad b||_2 and ||m(L)c||_2.
* low middle: ||grad V_low||_3<=C sqrt(r)||grad V||_2 by Bernstein on the ball. Pair with ||a||_6, ||m(L)c||_2.
* low test: ||m(L)V_low||_2<=r||grad V||_2 from m(lambda)<=lambda.
* high first: ||V_high||_infty<=C H^-1/2 ||LV||_2, since integral_{|k|>H}|k|^-4 dk=4pi/H.
* high middle: ||grad V_high||_2<=H^-1||LV||_2.
* high test: ||m(L)V_high||_2<=||m||_infty H^-1||grad V||_2.
The remaining slots retain their bounds and integration over the unit interval costs at most 1. Thus
  |F_m(V)-F_m(V_C)| <= C_(m,B) (sqrt(r)+H^-1/2).
The bound uses unsigned norms only for the error; the exact retained transfer and complement are signed. It also holds for actual viscous rescaled stages near p=1, not just Euler limits.

Under the earlier actual scale gates, F_m(V_j)>=c0/2. Freeze one r,H so the error is <=c0/4. It follows that
  F_m(V_C,j)>=c0/4>0
on every gated complete stage. All three wavevector magnitudes in the retained triads lie in the same fixed relative interval [r,H], or in original units [r K_j,H K_j]. This establishes genuine comparable-scale activity, not positivity of each triad. It does NOT identify this m-ledger with the heat-adjoint product P: the multiplier and functional are different; no extra physical energy is booked.

## Necessary actual band mass
Because V_C is genuinely band supported, ||V_C||_infty<=C H^(3/2)||V_C||_2, ||grad V_C||_2<=H||V_C||_2, ||m(L)V_C||_2<=||m||_infty||V_C||_2. Also ||V_C||_2<=B/r. So
  |F_m(V_C)|<=C_(r,H,m,B) int_0^1 ||V_C||_2^2 ds.
Consequently int_0^1||V_C,j||_2^2 ds>=c_(r,H,m,B,c0)>0. Returning to the original physical field,
  (1/Delta_j) int_(I_j) ||P_[rK_j,HK_j] u||_2^2 dt >= c/(K_j^5 Delta_j^2),
  int_(I_j) ||grad P_[rK_j,HK_j] u||_2^2 dt >= c r^2/(K_j^3 Delta_j).
For the proposed scale orders K~M^(2p-1), Delta~M^(1-3p), these lower costs have powers respectively M^(3-4p) and M^(2-3p). The latter is a portion of the SAME Eclock on disjoint record stages, but its sum is finite for fixed p>3/4; it does not supply a non-summable additional cost. No positive lower bound on U or rescaled U entered.

## Meaning for the growing low reservoir and unresolved causal history
In the coherent finite-energy Euler chain of 8624e31 the normalized kinetic mass grows at p>3/4 and its energy fraction below any fixed nonzero frequency threshold tends to one. The bound here distinguishes mass from direct transfer. A fixed physical infrared band |k|<=Lambda contributes at most C sqrt(Lambda/K_j) to the normalized signed transfer difference when all its appearances in all slots are removed. This follows by the same telescoping with r=Lambda/K_j and no high cutoff; the three low errors already suffice. The series is geometric along the gated late stages for any fixed Lambda, or any growing physical Lambda_j with Lambda_j/K_j decaying geometrically. Thus a fixed low reservoir, however large relative to the small active mass, cannot itself provide the leading direct comparable-scale signed transfer in this test. The heat-adjoint e_j is affected by sweeping differently, so this is not a Galilean-invariance claim for P_j.

What remains is exactly the same-fluids chain of transfers through successive comparable scales: intermediate donors may regenerate, phases can survive a record, and distinct active profiles may migrate/fragment. The estimate does not exclude multistep feeding by the reservoir, nonconforming stages, or the possibility that each new event is financed by decreasing physical mass. It does not derive the gates from P alone, nor prove that all W_h in a coherent chain carry positive flux. It does not prove a global uniform bound or that p>3/4 is physically impossible. It closes the narrower question whether all genuine gated direct transfer can reside outside a fixed relative annulus. Protected 3/4 D3 untouched; global regularity OPEN.
