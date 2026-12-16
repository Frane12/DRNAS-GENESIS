# CORE CRITICAL-MOMENT46 — disjoint spectral accounting and cumulative recharge

Base observed 81a93cc03527d115479964314d5221b340f34b1e. Continues SHELL43, RATIO44, MULTISHELL45 and conditional P0. No claim of independent closure or literature novelty. On a smooth decaying unforced incompressible R3 prefix with constant rho,nu>0, K_j=2^j K0, E_j=rho||P_{>=K_j}u||2²/2, D_j=rho nu||grad P_{>=K_j}u||2², E_j'=I_j-D_j. Define R_j=K_j E_j/(rho nu²).

## Exact finite critical moment, without treating nested tails as independent energies
For m<=n set C_mn=sum_{j=m}^n K_j E_j. Let e_i=E_i-E_{i+1} for m<=i<n and e_n=E_n. Then
 C_mn=sum_{i=m}^n W_i e_i, W_i=sum_{j=m}^i K_j=2K_i-K_m.
The last bin includes the entire tail; this is a weighted moment, NOT total physical energy. If T_ij is the signed power from bin j to bin i using full u as solenoidal advector, T_ij=-T_ji, and include the bin below K_m with weight zero, then
 C_mn' = sum K_j I_j - sum K_j D_j
        = (1/2) sum_{i,j} (W_i-W_j) T_ij - sum K_j D_j.
No absolute transfer summation; each exchange weighted once by difference. This is the dyadic critical H^(1/2)-type moment, not a new conserved energy. For a smooth starting s, sum_{j>=m} K_j E_j(s) tends to zero as m->infinity, since sum K_j 1_{|xi|>=K_j}<=2|xi| and H1. Define signed cumulative recharge J_mn(t)=int_s^t sum K_j I_j dr. If limsup_{m->infinity} sup_{n>=m, s<=t<T} J_mn(t)<=0, the positive moment obeys sup_{n,t} C_mn(t)->0 by nonnegative dissipation. In particular sup_{t,j>=m} R_j(t)->0, and SHELL43's conditional small-tail continuation applies (dyadic bound extends to continuous cuts with factor 2). The bound on J is unproved; even n=m is a critical estimate. Do not treat this as proof of regularity. At a simultaneous corridor R_j>=r for m<=j<=n, C_mn>=rho nu² r(n-m+1), so the corresponding signed weighted input since s must pay at least C_mn(t)-C_mn(s) plus actual weighted dissipation.

## Exact energy-paid occupation budget
Using the geometric sum sum_{j>=m} K_j² 1_{|xi|>=K_j} <=(4/3)|xi|²,
 sum_{j>=m} K_j² E_j <= (2rho/3)||grad P_{>=K_m}u||2².
Integrating and using E'= -rho nu Y:
 sum_{j>=m} K_j integral_s^T R_j dt <= (2/(3nu²)) integral_s^T ||grad P_{>=K_m}u||2²dt.
For B_j={R_j>=r}, r>0, therefore sum_{j>=m} K_j |B_j| <= (2/(3r nu²)) integral_s^T ||grad P_{>=K_m}u||2²dt ->0 as m->infinity by dominated convergence. This accounts for all nested high-tail residence times with the geometric multiplicity explicitly bounded, not by adding the same physical energy repeatedly. In particular high critical events have shrinking total weighted residence time. It does NOT force absence of infinitely many critical events: durations proportional to 1/(nu K_j²) satisfy the bound on geometric scales. No exchange of limits or claimed upper bound on the signed critical recharge J. The missing input is a dynamical bound at the critical scaling, not ordinary energy summability.

## Log-derived audit, no new physical trajectory
SHELL43 run 49769451844 job 153324195965 artifact 16983732922, N96, four existing TG states, cuts 1,2,4,8,16,32. Compute C_0,5 and its rate from final log, rho=1 and periodic means. tau | C | weighted recharge | weighted dissipation:
0 | 88.2637173076 | 10.6103024116 | 11.3037312672
6.8333333 | 207.9644830806 | 1800.6723966497 | 224.9024315136
9.9166667 | 327.4777403884 | 3016.3191785161 | 1005.4571853007
12 | 412.8471212390 | 4064.4333506094 | 2066.3760751098
Maximum absolute discrepancy between nested weighted energy and disjoint-bin weighted energy 5.68435e-14. Weighted moment increases 4.68 times despite decreasing ordinary kinetic energy, and at final state weighted input exceeds weighted dissipation by 1998.0572755. It is not a time integral; sparse samples cannot certify J or residence time. This directly warns against assuming a monotonically falling critical spectral moment. K32 is resolution sensitive. No new run or repeated binary download. 128 job 153241302944 still active at check. Next P0: constrain actual signed relative transfer and critical weighted exposure, not repeat energy-only estimates. Global R3 OPEN.
