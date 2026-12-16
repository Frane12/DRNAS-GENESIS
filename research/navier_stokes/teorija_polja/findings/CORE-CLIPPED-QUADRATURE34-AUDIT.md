# 16.12.2026 — SLOW-HIGH32 completion and clipped-stress quadrature contract (no new DNS)

Base main dce51a72b843c6d666642de92298a306f0cc2fd0, 6.47R. Read STATUS, GLOBAL_SYNTHESIS, HARMONIC-COST07, CORE-SLOW-HIGH32 and HALF-BAND33. 6.47R already processed TG96 dt1 and ABC64 dt1 artifacts, so only two dt0.5 jobs are new here. Run 49711049700 now smoke+6/6 evolution jobs SUCCESS. No dispatch. All six earlier campaigns remain historical 75/75 jobs, not independent samples.

## New log/metadata ledger
- TG96 dt0.5: job 153131584761, artifact 16964729138, uploaded 05:20:32 UTC. Standard dt comparator job 153131584592/artifact 16963368437 (already 6.47R).
- ABC64 dt0.5: job 153131584550, artifact 16966416303, uploaded 05:22:29 UTC. Standard dt comparator job 153131584626/artifact 16964458136 (already 6.47R).
- Read SLOW_HIGH32_FINAL JSON from all four logs and artifact listing. ZIP bytes not re-downloaded, no CRC or raw 289-row replay claimed.

| quantity | TG96 dt1 | TG96 dt0.5 | ABC64 dt1 | ABC64 dt0.5 |
|---|---:|---:|---:|---:|
| Q/Q0 | .7641298783304633 | .7641298782755515 | .9007715706485542 | .9007715705949411 |
| Y/Y0 | 11.576818613280764 | 11.576818617243019 | 3.467809314295236 | 3.4678093104030117 |
| E/E0 | .9041728807908481 | .9041728807605559 | .9510172958355398 | .9510172958133453 |
| A physical | -.11604469874339642 | -.11604469868882866 | -.05123882560663765 | -.05123882557107345 |
| A numerical | -.009442960929812503 | -.009442960935504004 | .0003514620285670916 | .0003514620273751615 |
| A quadrature defect | -1.9388410e-6 | -1.9389210e-6 | 7.6573395e-8 | 7.6510817e-8 |

Absolute paired Q differences <=5.5e-11, Y <=4e-9; numerical correction changes <=5.7e-12, not vanishing with dt. TG96 tail_max .2238992; ABC64 .1292663; same peak normalization issue for between-grid comparisons. Neither is certified spatially converged.

At factor=1, TG96 dt0.5 full time H_net=-.11260788098645, S=-.00343681770238; ABC64 H_net=-.05115413845239, S=-.00008468711868. On reached record blocks (four TG, three ABC), H_net longitudinal is negative at all 21 combinations of block and cutoff in the two new logs. They are overlapping diagnostics, not independent observations. TG96 at L=ln2, H_net=-.01594754118460, H_net_T=+.02222973257894, S=-.10569317989682, Abar=-.12188005217337. ABC64 at L=.1, H_net=-.00829143572877, S=+.01134503465407, Abar=+.00305381292724, numerical residual +3.0363560e-8. Thus neither negative longitudinal high work nor negative full-time A implies negative record-window net budget. ABC has positive slow action at all nine reached factor/block pairs even though full-time S<0. TG has positive transverse high net at factor1 on all four reached blocks. Preserve signs and branch distinctions, and do not infer monotonic Q. No new continuous certificate; max reached L=ln2, far from an unbounded sequence. P0 unchanged.

## EGZAKTNO: a computable spatial quadrature bound for clipped stress at a fixed Fourier state
This is a validation lemma for HALF-BAND33/6.47R, not a new regularity premise. Let u be a real solenoidal trigonometric polynomial, support |k|_infty<=b in physical Fourier units (integer modes for 2pi torus). Fix m>=0 in space. F_m=(1-m/|u|)_+^2 u tensor u (zero at u=0). Set B=grad (I-M_b) A Phi, Phi=(|u|^2/2)u, A=I, Pi, or I-Pi. The continuous complementary pairing is D_b^A(F_m)=-mean(B:F_m) on periodic box. B is a polynomial; calculate its coefficients by exact convolution or sufficiently padded arithmetic, not by clipping or masking Phi first. On 2pi torus B support <=3b. For polynomial U=u tensor u, quadrature of B:U is exact in real arithmetic on N>5b uniform nodes per direction if B and U evaluated exactly; N>6b also allows direct unaliased FFT representation of B itself. No such finite exactness holds generally for clipped F_m.

Write s=|u|, a(s)=(1-m/s)^2 for s>m. There |a|<=1, |a'|<=2/s, |a''|<=10/s^2; |s_i|<=|u_i| and |s_ii|<=|u_ii|+|u_i|^2/s. Also |(u tensor u)_i|<=2s|u_i| and |(u tensor u)_ii|<=2|u_i|^2+2s|u_ii| (Frobenius). Product rule gives |F_m|<=s^2, |partial_i F_m|<=4s|u_i|, |partial_ii F_m|<=22|u_i|^2+4s|u_ii|. Across s=m>0, F and its first derivative vanish on both sides; no surface delta. For m=0 F=U polynomial. Thus these are weak W^{2,infinity} bounds, including zeros and threshold crossings.

Define U0=||u||_inf, V_i=||partial_i u||_inf, W_i=||partial_ii u||_inf, C0=||B||_inf,F, C_i=||partial_i B||_inf,F, C_ii=||partial_ii B||_inf,F. For g=B:F_m,
    ||partial_ii g||_inf <= T_i := C_ii U0^2+8 C_i U0 V_i+C0(22 V_i^2+4 U0 W_i).
For the periodic mean and uniform centered cells of side h_i, tensor-product midpoint quadrature Q_h satisfies
    |mean(g)-Q_h(g)| <= sum_i h_i^2 T_i/24.
Proof: 1D midpoint Taylor integral bound h_i^2||g''||_inf/24 (linear term integrates to zero); telescope the three positive norm-one averaging/quadrature operators. Valid for W^{2,infinity} with weak derivatives. No mixed derivatives needed. Each norm can be upper bounded by a Fourier coefficient absolute sum with factors |k_i| or |k_i|^2, so the error is computable at a stored finite state, independent of clipping m. [h_i^2 T_i]=[Q rate density]. Multiply by physical volume for integrals, not for normalized means. Include FFT/roundoff bounds separately for certified arithmetic. This estimates spatial quadrature of the complementary pairing, not the Galerkin-to-continuum PDE error, not temporal quadrature, and not a uniform-in-state R3 estimate.

## Local calculation and negative result on sharpness
For the existing HALF-BAND33 control (same polynomial, not new independent field), used sparse Fourier convolution for B, computed sums of Euclidean/Frobenius norms. U0 bound 9.7566303550; sum T_i ~6.940938427e7. Global midpoint bound at N=48/64/96 is ~49554.63/27874.48/12388.66 (periodic means), far too loose for actual pairing ~33.1 with m=2. Direct quadratures reproduced 33.0798249317,33.0853593217,33.0966076269; m=0 gives 166/3 to roundoff; m=8 gives zero for sampled control. These are repeated control values, not new DNS evidence. New floating test of second-derivative majorant on 20000 random vectors u,u_i,u_ii and m in [0,2|u|] gave max measured ratio .392277; not an interval certificate or proof (analytic proof above). The loose bound itself is a negative finding: naive global sup-norm certificate is not practical. For local cellwise quadrature, same proof bounds each cell by its own directional suprema and averages them with volume weights; refine only poorly bounded cells (threshold-crossing cells included). No new parameter or proof path.

## Decision
No reruns or new workflow. Need same-state full Fourier checkpoints, certified or at least paired padded diagnostic quadrature (not more dt refinements), plus local interval bounds or sharper quadrature estimate. Existing scalar logs cannot supply these; actual checkpoint availability not independently confirmed beyond existing archive audits. Preserve P0: H_net plus slow-work/viscosity correction on unbounded reached record blocks or nonsummable energy price; no proof of R3 global regularity. Do not treat 6/6 success or two new dt logs as two new physical trajectories.
