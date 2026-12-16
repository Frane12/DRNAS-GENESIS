# 16.12.2026 — HALF-BAND PROJECTION audit (SLOW-HIGH32 follow-up, no new DNS)

Base main b0f07e9463003f3f1a73204de158f16ed0cb91ba (6.46R). Existing run 49711049700: smoke SUCCESS; TG64 dt1/.5 jobs 153131584608/153131584676 SUCCESS, artifacts 16959857027/16961225243 already authenticated and replayed by 6.46R, not counted anew. TG96 jobs 153131584592/153131584761 in progress; ABC64 jobs 153131584550/153131584626 queued. NS-SAT run 49690745270 completed, global_clock42_audit skipped; lemma continuation 49714210020 completed. No duplicate dispatch, no new continuum claim.

## Exact diagnostic blind spot, not a new proof route

The present SLOW-HIGH32 tail diagnostic is |k|_infty >= 2N/9, within the retained mask |k|_infty < N/3. It cannot alone bound omitted quadratic-stress work. Take the 6.46R rational control, double every wave vector, and choose N=24, mask |k|_infty<=7 (zero mode irrelevant to divergence). On [0,2pi]^3, Fourier coefficients:
- k=(4,-2,-2), u_k=(-1,-1,-1)
- k=(2,0,2), u_k=(-1,-1,1)
- k=(4,0,4), u_k=(-i,0,i)
- negative k by conjugacy; all others zero.

Each k dot u_k=0, real smooth solenoidal field. All occupied modes have |k|_infty<=4, below 2N/9=16/3, hence recorded tail enstrophy exactly ZERO. Use m=0, U=u tensor u, e=|u|²/2, Phi=eu, d=div U, Pi Leray, M mask. For periodic means the exact real Fourier pairings by shell are:

| shell | <Phi,d> | <Phi,Pi d> | <Phi,(I-Pi)d> |
|---|---:|---:|---:|
|2|0|0|0|
|4|16|32/3|16/3|
|6|-114|-266/5|-304/5|
|8|98|166/3|128/3|

Full contact=0; masked contact=-98; omitted contact=98. Full-pressure work P=-64/5, masked P_M=-832/15. The true unmasked-pressure Galerkin correction <Phi,(I-M)Pi d>=166/3, while the masked-pressure correction <Phi,(I-M)d>=98. Both give P+166/3=P_M+98=638/15. This is nonzero even with zero reported enstrophy tail. It is an exact diagnostic counterexample, not blowup, not an actual trajectory of the campaign, and not a claim that the current TG corrections equal these values. The previous 6.46R example refutes 'padding removes contact'; this modification specifically refutes 'vanishing reported upper-third tail removes projection work'.

Independent local execution with rational complex Fourier convolution (Fraction real/imag) gave the table exactly; assertions on zero full contact, retained -98, and omitted transverse 166/3 passed. NumPy FFT at N=24,48,64 on the identical polynomial gave contact -97.99999999999989, -97.99999999999987, -98.0; transverse correction 55.33333333333325, 55.33333333333327, 55.33333333333333. Thus padding does not remove this effect. m=0 is a control; continuity in small m>0 preserves nonzero contact but the quantitative control is not a bound for the actual clipped stress at m=U/4.

## Exact a posteriori bound for uncut quadratic stress

Let b be the maximum retained cubical wavenumber (in physical inverse-length units), l=P_{|k|_infty<=b/2}u, h=u-l. Then (I-M)(l tensor l)=0 by support (the omitted zero mode can be ignored in divergence pairings), and U-l tensor l=h tensor u+l tensor h. Therefore the nonzero-mode omitted stress satisfies

||U_om||_2 <= (||u||_infty+||l||_infty)||h||_2.

On a smooth finite Galerkin state, integration by parts and orthogonality yield

|<Phi,(I-M)Pi div U>| <= ||(I-M) grad Pi Phi||_2 (||u||_infty+||l||_infty)||h||_2.

For the masked-pressure correction drop Pi on Phi. The zero-mode gradient is zero. One may upper-bound the gradient factor by ||grad Phi||_2 <= ||u||_infty (sqrt(G)+sqrt(W/2)), since grad Phi = u tensor grad e + e grad u and e<=||u||_infty²/2. Further ||h||_2 <= (2/b)||grad h||_2. The half-band velocity/enstrophy tail is therefore a useful diagnostic input; the existing upper-third tail cannot replace it. The bound is dimensionally work (Q/time), so 2/(Q+Q0) and time integration make it dimensionless. It does NOT control the general clipped F_m by half-band support (non-polynomial clipping generates extra harmonics); for F_m retain the exact complementary stress pairing and padded convergence. Nor does it establish uniform decay on arbitrary R³ trajectories.

## Operational decision

No new DNS, no change to running worker. When a targeted checkpoint audit is justified, preserve the same Fourier state (no separate initial normalization), compute full/masked polynomial pressure and Galerkin correction on padded grid >5b, half-band velocity/enstrophy tail plus ||l||_infty and omitted grad Phi/grad Pi Phi; independently refine clipped-stress coefficients and quadrature. Compare integrated corrections on existing record windows with the signed pressure/viscosity budget and report both signs; do not infer continuum convergence from dt refinement or the original upper-third tail alone. Current archive scalars lack those coefficients; cannot reconstruct them reliably. Main P0 remains H_net with slow-work correction (6.45R), or non-summable energy price, globally OPEN. This audit is a validation obligation only, not a new proof premise.
