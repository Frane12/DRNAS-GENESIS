# CORE SHELL-RATIO44 — relative recharge, exact viscosity ordering, and critical spectral steepness

Base observed 3c0778f157eae6e2bfcd357de7e8c949b9a82be7 (6.52R). Complements SHELL-RECHARGE43 and the existing P0, no new independent proof premise. Smooth decaying incompressible unforced R3 NS prefix, rho,nu>0. For a fixed k>0 write E_k=rho||P_{|xi|>=k}u||_2^2/2, D_k=rho nu||grad P_{>=k}u||_2^2, I_k signed cross-cut input; E_k'=I_k-D_k. Let A=E_k-E_{2k}, B=E_{2k}, E=A+B, D_A=D_k-D_{2k}, D_B=D_{2k}. A is the DISJOINT shell [k,2k), B the nested tail. For E>0 define q=B/E; when A,B>0 let gamma_A=D_A/A and gamma_B=D_B/B. Spectral support implies gamma_A<=8nu k²<=gamma_B; hence viscosity alone can never increase q. No universal positive lower gap because both can concentrate arbitrarily near 2k.

Exact ratio dynamics:
 q'=(I_{2k}-q I_k)/E - q(1-q)(gamma_B-gamma_A).
 Equivalently, when q>0,
 (log(2q))'=I_{2k}/E_{2k}-I_k/E_k -(D_{2k}/E_{2k}-D_k/E_k).
The first identity is interpreted by the undivided D_B-q D_k at zero reservoirs. At q=1/2, q'<=0 if I_{2k}-I_k/2 <= (D_B-D_A)/2. This is a sufficient boundary condition for an invariant q<=1/2 given initial q<=1/2 (e.g. impose the condition throughout q>=1/2 or a strict inward boundary inequality; a nonstrict condition only on the boundary of a single time path is not by itself a barrier). More generally if I_{2k}-q I_k <= q(1-q)E(gamma_B-gamma_A) on q>=q_*<1/2, then (q-q_*)_+ is nonincreasing and initially q<=q_* remains so. Uniform q_*<1/2 for all sufficiently large dyadic k on [s,T) implies R_{2k}<=2q_* R_k, where R_k=k E_k/(rho nu²), hence uniform small critical tail at sufficiently large cut and conditional continuation by SHELL43, subject to its prior hypotheses. This does NOT prove the boundary condition. No monotone Q assumption. Ratios q,2q dimensionless, rates 1/time.

## New postprocessing of existing SHELL43 final log, no new evolution

Run 49769451844 job 153324195965 (96), artifact 16983732922. At tau=12, the following are computed from the actual scalar instantaneous E,I,D (periodic means, no R3 constants):
k -> 2k | q | delta(I/E) | delta(D/E) | d(log(2q))/dt
4->8 | .3228075066 | 9.7039286210 | 3.8800285955 | +5.8239000255
8->16 | .2220579104 | 18.5600340363 | 11.1614982996 | +7.3985357367
16->32 | .1265122278 | 27.8470059424 | 22.2086818642 | +5.6383240781
For all 15 adjacent-cut pairs at three later checkpoints (tau=6.8333,9.9167,12), the log-rate is positive. At the final three high pairs the critical tail decreases geometrically across space (2q<1), but that relative spectral slope is currently flattening in time. This is NOT a counterexample to a boundary condition at q>=q_* or to global regularity; no interpolation between checkpoints and no universal claim. It directly refutes assuming q is instantaneously nonincreasing at all observed high cuts. Absolute recharge decreases at high k, yet recharge per stored energy rises faster than relative damping. Thus the useful target is an inward barrier near critical q=1/2 or a signed time-integrated ratio bound, not a universal pointwise I<D assertion. K32 is resolution sensitive. 128 job 153241302944 still active. The new 6.52R archive audit reports higher derivative differences Y +2.11%, P +24.58%, X +54.21% between 64 and 96; sparse temporal shell ledger residual 0.66113 (8.84% actual E loss), no reliable temporal integral. No new run or duplicate artifact processing; final log reread only to derive new ratios. Global R3 OPEN.
