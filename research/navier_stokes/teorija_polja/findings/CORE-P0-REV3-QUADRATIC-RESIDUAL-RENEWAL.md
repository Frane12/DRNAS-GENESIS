# P0 REV3.11 — exact quadratic renewal from zero geometric residual
16 Dec 2026. Additive continuation of actual main f1a10c7dda6b7c9cf8cafb79b4a8a606f388dca9 (REV3.10 residual memory), bd6f6f0 (two-eigenvalue control), 954fffaf (actual final ascents). This is an analytic local-time consequence of the full equations, not a second counting of the earlier static control, not a new DNS, and not a proof of global regularity.

## 1. Exact second derivative at a nondegenerate zero-residual state
Keep the fixed high-pass filter and C=curl. Write b_t=N_b-nu C²b, R=p_t(C)b, p_t(x)=x²-alpha(t)x-beta_reg(t), D=||R||². On a smooth interval with positive signed curl variance the least-squares coefficients are differentiable and R orthogonal to b,Cb. If D(0)=0, p_0(C)b(0)=0; the spectrum of b(0) is supported on two distinct signed curl eigenvalues in the nondegenerate case. Differentiate the two orthogonality identities at R=0: R'(0) is orthogonal to b(0),Cb(0). Also p_0(C)N_b(0) is orthogonal to both by self-adjointness, because p_0(C) annihilates both. The term p_0(C)C²b(0)=0. Thus the two coefficient-derivative terms vanish separately (invertible Gram matrix), giving
    alpha'(0)=beta_reg'(0)=0,
    R'(0)=p_0(C)N_b(0),
    D'(0)=0,
    D''(0)=2||p_0(C)N_b(0)||².
For Z_b(0)>0, rho''(0)=D''(0)/Z_b(0). Nonlinear force at new signed curl eigenvalues therefore creates residual at quadratic order even when D and instantaneous enstrophy production vanish. Viscosity alone does not create it at this order. A nonzero L2 R3 field cannot be supported on two exact curl eigenvalue spheres; the nontrivial exact-zero example below is T3 only. No universal positive lower renewal rate asserted for R3, approximate two-shell fields, or growing records.

## 2. Analytic local-time renewal in actual unforced T3 NS
Use the previous explicit control b1=(0,cos x,-sin x), b2=(cos 2y,0,sin 2y) on the 2pi torus, b(0)=b1+b2. Normalized spatial means. Cutoff Lambda=.5 includes every nonzero mode; zero mean is preserved, so N_b=H throughout the local solution, no discarded mixed input. Cb1=b1, Cb2=2b2, p_0(C)=C²-3C+2. Initially Y_b=5, Z_b=17, ||C³b||²=65. The cross product b x Cb=b1 x b2, with div(b1 x b2)=sin x sin 2y. Subtract the gradient of its inverse Laplacian:
    H=(6/5 cos x sin 2y, -3/5 sin x cos 2y, -cos x cos 2y).
All force modes have |xi|²=5. Direct integration yields ||H||²=7/10, <H,CH>=3/2, ||CH||²=7/2. Hence
    ||p_0(C)H||²=||7H-3CH||²=14/5,
    <p_0(C)H,H>=2/5.
Exact consequence for local NS at every fixed nu>0:
    D(t)=(14/5)t²+O(t³),
    rho(t)=(14/85)t²+O(t³),
    P_hh(t)=<R(t),H(t)>=(2/5)t+O(t²).
The last identity follows by differentiating the signed invariant-null pairing at R=0. Thus even actual positive nonlinear enstrophy production appears after the initial zero production. The full enstrophy derivative at t=0 remains -34nu, not positive. Using Z_b'=2<C²b,C²H>-2nu||C³b||², and disjoint Fourier supports initially, Z_b'(0)=-130nu. Consequently
    Y_b(t)=5-34nu t+(2/5+130nu²)t²+O(t³).
For nu tending to zero in these reference units the local smooth Sobolev estimates are uniform on a common short time interval, including a uniform third time derivative bound (smooth trigonometric initial data and enough Sobolev derivatives). Thus at t=c nu with fixed c>85, Y_b(t)-5=nu²[(2/5)c²-34c]+O(nu³)>0 for sufficiently small nu. This is an actual short recovery above the initial enstrophy after initial decline, not an asserted doubling, finite-time singularity, or any result about recurrence along an infinite sequence of records. The local Taylor argument is analytic, no numerical time evolution performed. Constants use nondimensional torus reference units; the general identity in section 1 has physical units [D]=L/t², [D'']=L/t⁴ with physical spatial integrals on R3.

## 3. Executed independent FFT check of the new second-order coefficient
Local Python/NumPy, odd grids N=15,31,63, same analytic T3 field, FFT Leray projection of b cross Cb and curl of H. Compute p_0(C)H=(|xi|²+2)H-3CH directly in Fourier space, normalized Parseval. All polynomial products resolved on every grid.
| N | ||H||² | ||p_0(C)H||² | D''(0) | rho''(0) |
|15|.6999999999999998|2.7999999999999985|5.599999999999997|.3294117647058822|
|31|.6999999999999997|2.800000000000004|5.600000000000008|.3294117647058828|
|63|.7|2.8000000000000043|5.6000000000000085|.32941176470588285|
Max absolute error in ||p_0(C)H||² against analytic 14/5 is 4.5e-15, rounding-scale, not a certified interval bound. These are spatial checks of exact Taylor coefficients, not three trajectories or a dt convergence test.

## 4. Consequence for P0
The invariant-null test cannot alone ensure persistent small rho. A state with exactly zero residual and no instantaneous nonlinear enstrophy production can regenerate both through its own full dynamics. The signed residual memory and final-ascent criterion of REV3.9/10 remain valid, but need control of renewal on actual complete record histories. No implication of blowup or falsification of global regularity. Next single priority: measure ||p(C)N_b||, signed <R,p(C)N_b>, residual viscosity, and rho||H||²/Y_b together on existing accepted-step final ascents; identify if the available archives support that computation or require only those extra diagnostics in existing record worker. Do not substitute static or short-time Taylor tests for uniform cumulative R3 bound.

## Operational
Actual start/prewrite main f1a10c7d, no push runs at that head. Fresh scoped job/artifact metadata for 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes; 49777187164 and 49777255129 4/4 each; 49815176375 1/1; 49495633293 3/3; 49502512752 2/2 (68 jobs total). IDs unchanged from prior ledger. No new log or artifact bytes inspected, no broad Actions discovery/dispatch, no duplicate campaign, no new DNS, dt convergence or native interval certificate. Existing 18 RAW08 interior windows remain unverified. Global R3 OPEN.
