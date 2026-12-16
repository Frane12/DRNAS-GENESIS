# P0 REV3 — absolute low-output cubic budget and high-output obstruction

16 Dec 2026. Additive continuation of e6bc776405c006f3755cc20c038b746bac60952e (slow envelope growth), the cubic ledger in CORE-P0-REV3-EFFECTIVE-ENVELOPE-RESET.md, and actual pre-write HEAD 034a8f6464b982157bded50d405ddabdbd7bdcca (dual projection budget). The concurrent note already records the dual identity and cumulative defect bound: do not count them as a second independent result. New here: an energy-paid growing low-OUTPUT cutoff for the entire Leray-projected nonlinearity in the cubic signed ledger. No new campaign, no claim of bibliographic novelty, no universal regularity proof.

## 1. Exact summability of the low nonlinear output on R3

Smooth decaying unforced solenoidal R3 prefix with sufficient derivatives and integrability, nu>0, E0>0, Y0>0. E=||u||2²/2, Y=||grad u||2², Z=||Delta u||2², S=sym grad u, f=|S|, E'=-nu Y. N=-P_Leray div(u tensor u). Use the existing first-hit records Yn=2^n Y0 and complete intervals I_n, so Y<=2Yn throughout I_n, including dips. Freeze k_n=beta(n+1)Yn/(6c0)>0, c0=4/(3sqrt(6)), beta>0 (units time/L³). Set r=sqrt(f²+k²), F=r-k, m=S/r, G=F m=S-km, T=int F², A=int |grad F|², B=Z/2, chi=A/B, D_n=(n+1)²Yn², q=T²/D_n. G is a tensor test, not the previously named envelope calG.

For any fixed output cutoff M>0, let N_l=P_{|xi|<M}N. Unitary Fourier transform and ||u tensor u||_{L1,Frobenius}=2E give ||Nhat(xi)||<= (2pi)^(-3/2) 2E |xi|. The Leray multiplier is an orthogonal contraction, also for complex vectors. Fourier inversion and integration on the ball yield

    ||grad N_l||inf,Frobenius <= (2pi)^(-3) 2E int_{|xi|<M} |xi|² dxi
                              = E M^5/(5pi²).

No boundedness of the sharp Fourier projector on general Lp is used. Because F=b/(r+k)<=f²/(2k), |G|<=F and int f²=Y/2, we have ||G||1<=Y/(4k). The exact nonlinear derivative of T splits linearly according to the output of N:

    T'_{N,l}=2 int G:sym grad N_l,
    |T'_{N,l}| <= E Y M^5/(10pi² k).

This contains the actual projected transport, strain, rotation and pressure influence at those output frequencies; it is not a statement that all interactions with a low input are small.

Choose M_n=M0 (Yn/Y0)^(1/5)(n+1)^(3/5), any fixed M0>0 (inverse length), frozen on I_n. Since T<=Y/2<=Yn, q<=1/(n+1)². Hence the low-output contribution to the actual cubic signed source satisfies pointwise on the ENTIRE I_n

    |L_l|=|q T'_{N,l}| <= [3 c0 M0^5/(5pi² beta Y0)] E Y.

Using only the original energy law and disjoint intervals gives the uniform bound

    sum_{n<N} int_In |L_l| dt
        <= 3 c0 M0^5/(10pi² beta nu Y0) [E0²-E(t_N)²]
        <= 3 c0 M0^5 E0²/(10pi² beta nu Y0).

This is a genuine absolute cumulative bound independent of the number of records, not another sufficient premise. No pressure sign, monotonicity of T, Z or Y, or additional energy sink assumed. Reset k only changes the diagnostic; no derivative of a moving cutoff is taken. Units: [G]=1/time, [grad N]=1/time², [T'_{N,l}]=L³/time³; integrated L_l and W have L³/time².

## 2. What is still open, in the same cubic criterion

Retain the exact previous cubic source L=q[U-2nu(V+A(1-chi²))], W=T³/D_n, I-density=q A chi². Here U=T'_N, V=int F C_k>=0 is the chain-rule viscosity credit (see previous cubic ledger). Write N_h=N-N_l, and D_vis=A+V-A chi²>=0. Orthogonality, solenoidality and integration by parts give exactly

    L=L_l+L_h,
    L_h=q[-2 <P_{>=M_n} P_Leray div G,N_h>-2nu D_vis].

No differentiating A, no gradient of the pressure Hessian, no positive-only replacement of the actual high-output work, and no loss of the exact reset credit. The prior P0 proof implies at hypothetical finite first H1 breakdown that the signed partial sums of int L grow without bound (indeed a harmonic lower growth plus the exact reset/endpoint term). Subtracting the bounded absolute low-output budget shows that the signed partial sums of int L_h must grow without bound as well. A uniform upper bound for these high-output sums along any unbounded sequence of completed-record counts suffices for continuation. It is not established by this note. In particular the growing M_n does not eliminate the genuinely high output. No universal finite-energy-only estimate for this signed product is asserted.

## 3. New fine-padding checks supplementing the concurrent dual audit

Current 034a8f already documents the exact omitted-output formula and smaller-padding endpoint checks. Preserve that file unchanged. The two additional same-state checks here used actual u_288 in the existing authenticated archives 16982212996 (96) and 16995626801 (128); SHA256 and ZIP CRC checked during execution. Normalized T3 means, nu=.015, periodic beta=.07001400420140048, nominal record index 3, identical frozen k as e6bc7764. No new time evolution. Original retained component mask; full product-resolving Fourier grid; reconstruct R=(1-P_N)N, m=S/r and C=(1-P_N)P_Leray div m. The existing dual identity T'_proj=-2k<R,C> is compared with the direct physical strain pairing.

| evolved / padded grid | ||R||2 | k||C||2 | signed T'_proj | abs pairing defect | signed L_proj | dual abs cap L |
|---|---:|---:|---:|---:|---:|---:|
|96 / 192|118.382844835|26.308588907|-1421.962891272|2.274e-13|-.017798041770|.077965107405|
|128 / 224|82.629081043|36.456224767|-1416.068119194|2.274e-13|-.021791580381|.092712692512|

Relative to the smaller padding on the SAME stored fields, abs T'_proj changes by about .00690% (96 pad144->192) and .0281% (128 pad192->224). The selective dual cap changes by about 1.02% and .633%, respectively. The actual signed pairing is negative at these two snapshots only. The omitted-mode test tail fraction 2k²||C||²/(B-A) is .00120448/.00194604. Neither the small fraction nor padding stability is a proof of small cumulative error or of continuum evolution convergence. The geometry-only absolute T'_proj caps are 179479.9261/136571.1516; dual caps 6228.9712/6024.6887. The bounds and independently assembled pairings passed the implemented checks. Two existing evolved states, four padding evaluations in this session (two smaller ones already recorded by the concurrent note), not four independent trajectories. No dt convergence, no time quadrature or R3 numerical certificate. The R3 low-output integral is analytic, not inferred from these periodic tests.

Executed local audit.py SHA256 2b90e10d1d15e00df87add87e8e95e8d208ab1ed524af740c55290e7c04a366c. Fine results JSON SHA256 7cc78751479f8cbf25132478f6ccde89f7f1d3808c23448046883cdd6da56001 and 106deede8b92c6512cbe309f96fa735802602cd3bef095c78ae60c1fa9725e49. Local files, no remote script upload claimed. Reproduction: run the existing dual diagnostic with n=96,pad=192 and n=128,pad=224, u_288, nominal index 3; compute the test Fourier divergence from all six symmetric tensor entries and Leray-project before pairing with R. The streaming execution route was unavailable; the actual synchronous calculations completed.

## Operational ledger

Actual start main e6bc7764; pre-write main 034a8f read and concurrent changes preserved. Fresh targeted jobs/artifact lists unchanged: priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 have 14/10/17/12/1 successes, RECORD-BLOCK49 and RECORD-WINDOW 4/4 each, NEMESIS 1/1, RECHARGE-ANGLE08 3/3, PR433 replay 2/2. No new relevant run/job/artifact ID established in these scoped lists. No new log replay, exhaustive run discovery, workflow dispatch, DNS or native/interval certificate. Existing 18 RAW08 interior windows remain unverified. Next one priority: isolate and bound the signed HIGH-output L_h on actual complete record histories, retaining viscosity and measured dual projection defect (or specify this diagnostic in the existing accepted-step worker if saved fields are insufficient), rather than repeat a low-output proof or an endpoint DNS campaign. Global R3 OPEN.
