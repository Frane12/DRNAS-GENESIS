# P0 REV3.6 — energy/helicity-null test credit and energy-paid low-output force norm
16 Dec 2026. Start and pre-write main 18e1de1be70bcd6a0b9734ce89c0e153173e20a6. Read additions cab7f905 (convex test), efb1d199 (Lamb vector and helicity defect), 1c7f6a7 (index) and 18e1de1 (12 static panels). This is an additive analytic reduction of the same P0 cubic criterion, not a second accounting of their results, not a bibliographic novelty claim, no new DNS.

## Exact: remove both invariant directions from the signed test
On a smooth decaying unforced solenoidal R3 prefix, nu>0, retain first-hit intervals I_n, frozen k_n and input cutoff Lambda_n, D_n=(n+1)^2 Y_n^2, T=||F||2^2, F=sqrt(|S|²+k²)-k, G=F S/sqrt(|S|²+k²), q=T²/D_n, W=T³/D_n, C=A+V=int grad G:grad S. Let a=P_<Lambda u, b=u-a, omega_b=curl b, H0=Leray(b cross omega_b) be the FULL high-high force (including its low outputs), d0=Leray div G. From the pointwise cross product and self-adjointness of Leray, exactly
    <H0,b>=<H0,omega_b>=0.
These are instantaneous cancellations of the high-high contribution, not conservation of the time-dependent high-pass energy or helicity of the full NS trajectory.

Set B_b=||b||2², alpha=<b,omega_b>/B_b and v=omega_b-alpha b, D_b=||v||2². For B_b=0 take alpha=0; all zero-denominator projections below are omitted. Then b and v are L2-orthogonal, and
    d_perp=d0-<d0,b>b/B_b-<d0,v>v/D_b,
    U_H0=-2<d0,H0>=-2<d_perp,H0>,
    ||d_perp||2²=||d0||2²-Rtest,
    Rtest=|<d0,b>|²/B_b+|<d0,v>|²/D_b.
Convex Hessian and symmetric transverse projection estimates already proved imply 2||d0||2²<=C, hence 2||d_perp||2²<=C-2Rtest. No pressure sign imposed; H0 retains full Leray pressure correction. This is a different credit from projecting the force itself longitudinally, and is not physical energy dissipation.

A direct lower estimate for the first removed direction uses <d0,b>=-int G:(S-S_a), where S_a=sym grad a. Since G:S=F²(1+k/r) pointwise (r=sqrt(|S|²+k²)), and ||G||1<=Y/(4k),
    delta=Y ||S_a||inf/(4k),
    Rtest >= (T-delta)_+²/B_b >= (T-delta)_+²/(2E)
when b nonzero. If b=0 then T<=delta, so the last bound still holds for E>0. The low-input Bernstein estimate bounds delta by Y sqrt(E) Lambda^(5/2)/(4k pi sqrt(5)). No universal positive fraction of C is claimed.

Use the original cubic identity W'/3=q[U_mix+U_H0-2nu C], where only the already energy-paid low-input work is subtracted. Define cumulative integrals C_N=sum int q C, Dperp_N=sum int q||d_perp||², Rtest_N=sum int q Rtest, Qfull_N=sum int q||H0||² on all completed I_n, including dips. The same reset accounting yields, with K0=K_mix+W0/3,
    2nu C_N-K0 <= sum int q U_H0 <= 2 sqrt(Dperp_N Qfull_N).
Hence when Dperp_N>0,
    Qfull_N >= (2nu C_N-K0)_+²/(4 Dperp_N)
             >= (2nu C_N-K0)_+²/(2 C_N-4 Rtest_N).
If Dperp_N=0, C_N<=K0/(2nu). Zero denominator cases are treated by this implication, not by division. The sharper square completion is U_H0-nu C=||H0||²/(2nu)-2nu||d_perp+H0/(2nu)||²-nu(C-2||d_perp||²). Thus the sign remains in the exact identity. At hypothetical breakdown C_N>=I_N grows at least harmonically by the existing P0 theorem. This makes the necessary force requirement stronger when the test credit is appreciable. It does NOT prove a universal upper bound for the force or a universal nonzero credit ratio.

## Exact: pay the low-output squared force with a separate, slightly slower cutoff
To use the full-force criterion without hiding a divergent low-output norm, introduce Mtilde_n=M0 (Y_n/Y0)^(1/5)(n+1)^(2/5), frozen on I_n. This is a deliberately different cutoff from the earlier work cutoff M_n with exponent 3/5; no assertion of the same squared-norm cap at M_n. For Fourier unitary normalization, ||b tensor b||1<=2E implies
    ||P_<Mtilde H0||2² <= 2 E² Mtilde^5/(5pi²).
It is essential not to replace Y_n by Y on descents. Use q<=Y²/[4(n+1)²Y_n²] and Y<=2Y_n on the full I_n to obtain
    q||P_<Mtilde H0||2² <= M0^5 E² Y/(5pi² Y0).
By E'=-nu Y the cumulative low force norm is bounded by
    Qlow_N <= M0^5 (E0³-E(t_N)³)/(15pi² nu Y0).
Orthogonality gives Qfull_N=Qhi_tilde_N+Qlow_N. Consequently a uniform finite Qhi_tilde_N suffices for continuation by the prior force criterion; at hypothetical breakdown its harmonic lower threshold is unchanged, and the above sharper lower bound can be reduced by this finite constant. The full-force invariant projections must not be used to claim <P_hi H0,P_hi b>=0 or the corresponding helicity identity; output filtering generally destroys the cancellation. No separate viscosity credit is spent twice. Units: Rtest and C have L/t², Dperp_N has L/t, Qfull_N and low-force bound have L^5/t³, T and delta have L³/t². All continuum constants are for physical R3 integrals.

## Executed independent static T3 test of the new test-direction credit
One analytic periodic field, three same-field spatial quadratures N=31,63,95, box side 2pi, normalized spatial means. u=sum_j v_j sin(p_j.x+phase_j), rows (p,v,phase):
(1,0,0),(0,.6,.2),.2;
(2,1,0),(1,-2,.7),.4;
(0,2,1),(.4,1,-2),.9;
(2,0,2),(1,.3,-1),1.2;
(1,2,2),(2,-1,0),.7.
Each p.v=0. k=1.1, Lambda=1.5, no output cutoff for H0. FFT differentiation and Leray projection of ell; evaluate C from the analytic DG chain rule, d0 via Fourier divergence and d_perp by the two scalar projections. Products for H0 resolve on all grids; G nonpolynomial requires quadrature refinement. No evolution, no first-hit trajectory, no dt test.
| N | C | ||d0||² | ||d_perp||² | Rtest | ||H0||² | U_H0 |
|---|---:|---:|---:|---:|---:|---:|
|31|162.5370443|66.55429088|5.874791077|60.67949980|52.41333908|-.00509924833|
|63|162.5334583|66.58168534|5.902139500|60.67954584|52.41333908|-.00508142946|
|95|162.5335917|66.58283526|5.903289546|60.67954571|52.41333908|-.00507961075|
Max absolute energy/helicity cancellation residual 7.64e-17, norm-removal identity residual 1.68e-14, signed-work change residual 3.82e-16. At N95 the removed test norm fraction is 91.13%, not a reduction in force or physical energy. N63->95 changes in C ~8.21e-7 relative, d_perp² ~1.95e-4, signed work ~3.58e-4. These are quadrature differences, not certified continuum errors. The sampled low strain maximum is not an interval-certified supremum. The exact supremum for this single low sine mode can also be evaluated directly as ||grad a||inf=sqrt(.4); it gives the same lower-credit bound to sampling accuracy using ||S_a||inf<=||grad a||inf. No comparison of these periodic means to R3 constants. Local code executed in container, not uploaded as code; field parameters and formulas above permit reproduction. The low squared-force budget is analytic, not inferred from these tests.

## Operational
Fresh job/artifact metadata for 10 scoped runs: 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes; 49777187164/49777255129 4/4 each; 49815176375 1/1; 49495633293 3/3; 49502512752 2/2 (68 jobs total). IDs and expiry unchanged from preceding ledger. Job 153350979184 log available (26254 chars), previously analyzed, not counted as new; no push runs for 18e1de1. No new artifact bytes, no broad workflow discovery/dispatch, no duplicate campaign, no new DNS, no independent interval/native certificate. Existing 18 RAW08 interior windows remain unverified. Next single priority: apply the invariant-null test to complete accepted-step high-high force histories with actual q,C, signed work, reset and Galerkin defect; test whether the cumulative credit ratio Rtest_N/C_N remains appreciable under matched dt/N refinement. No universal ratio assumed. Global R3 OPEN.
