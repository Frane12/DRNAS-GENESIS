# Primjena konačnog mosta na stvarni CORE-FLUID04

Source: PR #366, immutable head f157ab5b4be387f48db9b4c09b04466eefdbfeab, evidence/CORE-FLUID01/CORE-FLUID03.md and r3_picard.py. Upstream names CORE-FLUID05/06 refer to horizon and heat adapters; this PR is a separate finite-bridge exit adapter, not their replacement.

Source-reported run 48789619221: A=1/5, nu=2/25, T=1/10, p3, X_error=4167800675981249/250000000000000000. Subsequent source-reported p4 run 48793403333 fully covers 39/320; best prefix 5019/40960. Source inspected but native run certificates not independently replayed.

## Direct exit
At p3 endpoint the allowable reference norm is nu-X_error=0.063328797296075004. Extend the same positive Duhamel majorants to chi^-1 using the derivative-free convolution bound. Local rational replay yields p3 reference upper rounded upward to 362098351/500000000 = 0.724196702, sum upper about 0.740867905. This does not certify direct exit; it is an upper bound, not a measured actual norm or evidence of singularity.

## Energy exit
For the exact three unit-axis Gaussian vector potentials with widths 1,1,3/2 and centers (0,0,0),(1,0,0),(0,1,1), diagonal curl L2 squared sum before amplitude scaling is (7/2) pi^(3/2). Orthogonal-axis cross integrals for pairs 01 and 02 vanish; pair 12 is I/S², S=13/4, I=(2pi)^(3/2)(27/8) S^(-3/2) exp(-6/13). This follows by integrating Gaussian derivative products: integral partial_m phi_i partial_n phi_j=I(delta_mn/S-d_m d_n/S²). Consequently E0=(1/50)[(7/2)pi^(3/2)+2 I/S²]. Numerical evaluation E0≈0.411438459 (not a certified bound).

Using pi<22/7, sqrt(pi)<9/5, sqrt(2pi)<13/5, sqrt(S)>9/5, exp(-6/13)<=13/19 gives rational E0<=181731/432250≈0.420430307. Exact finite-bridge sufficient horizon with pi lower 333/106 is approximately 1366.473979, far beyond 39/320. Neither exit is established by the available source bounds.

Next priority: rigorously tighten the reference chi^-1 bound (angular and signed interactions, heat smoothing) and use direct exit at every certified endpoint; do not treat the conservative energy horizon as a required physical transition time. Preserve original data and carried error. No new DNS, no native Core execution, no global theorem, no main or schedule changes.