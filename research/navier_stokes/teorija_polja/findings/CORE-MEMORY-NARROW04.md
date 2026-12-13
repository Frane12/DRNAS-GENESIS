# MEMORY-NARROW04 — signed finite-band renewal and outer-tail dissipation
13.12.2026. R³ OPEN. Continuation of MEMORY-CLOCK03, complementary to RAW-SCHUR35/RAW-DYNAMIC36 (different enstrophy observable). No theorem admission. Smooth unforced solenoidal NS on smooth prefixes; fixed radial Fourier cuts K<L. v=P_<K u, w=P_>=K u, eta=curl v, zeta=curl w, S_v=sym grad v, S_eta=sym grad eta. All norms consistently physical R³ or normalized T³.

## Exact reduction
Split w=B+F with B=P_[K,L)w and F=P_>=L w, with z_B=curl B,z_F=curl F. Let I=P_[max(K,L-K),L)B, O=P_[L,L+K)F; z_I,z_O their curls. Define signed
J_B=<z_B,S_v z_B>-2<z_B,S_eta B>,
J_F=<z_F,S_v z_F>-2<z_F,S_eta F>,
J_cross=2<z_I,S_v z_O>-2<z_I,S_eta O>-2<z_O,S_eta I>.
Because both tensors have support |q|<K, this is the exact cross coupling: all other B/F interactions vanish. J4=<zeta,P_>=K curl N(v)> has support K<=|k|<2K. Thus J_H=J_res+J_F, J_res=J_B+J_cross+J4, and J_res depends only on u below L+K, including when L<2K.
Let Z_F=||z_F||²/2, Q_B=||grad z_B||², Q_F=||grad z_F||². Let s>=sup lambda_max(S_v), b>=||S_eta||∞,op. Since ||F||<=||z_F||/L,
J_F <= A_F Z_F, A_F=2s+4b/L.
Consequently
Z_H' <= P_HHH+J_res -nu Q_B - Lambda_F Z_F,
Lambda_F=2nu L²-A_F.
No determinant premise is needed because P_HHH is retained exactly (not discarded). More generally reserve theta in [0,1): Z_H' <= P_HHH-theta nu Q_H +J_res -(1-theta)nu Q_B -[2(1-theta)nu L²-A_F]Z_F. If gC<=theta nu Q_H then P_HHH-theta nu Q_H<=P_HHH-gC. Do not spend the same viscosity twice. Lambda_F>0 means absorption of the outer diagonal mixed work only, not global regularity, total-tail decay or a closed scalar system. Choose min of valid old CLOCK03 and new upper bounds; new alone need not always be smaller. No absolute-value replacement of signed resolved work.

## Independent local full 3D periodic Fourier-Galerkin RK4 pilot
Strict componentwise 2/3 cut, rotational Leray projected nonlinearity, random real initial fields smoothed by exp(-|k|²/18), E0=1, no forcing, T=.08. K=2,4, L/K=1.5,2,3 retained only when L+K<n/3. No native solver or interval arithmetic. Seed same across different N does NOT guarantee matching initial Fourier fields. At every fifth step evaluate independent raw full RHS J_H and tensor split, Fourier L1/sample+Taylor strain norm upper bounds from CLOCK03. theta=0. Results:
|N|seed|nu|dt|observations|new tighter|Lambda_F positive|old Lambda positive|max split defect|max old/new positive ratio|
|---|---|---|---|---|---|---|---|---|---|
|24|8431|.05|.004|10|5|0|0|3.82e-16|1.65|
|24|8125|.002|.004|10|7|0|0|1.27e-15|1.55|
|32|19373|.2|.004|20|20|15|0|7.22e-16|13.87|
|32|8125|.002|.004|20|20|0|0|7.33e-16|7.42|
|32|19373|.2|.002|36|36|27|0|7.22e-16|13.87|
96 dependent cut-time observations, 88 tighter, zero sampled violations of new upper or dynamic inequality. All 42 positive outer margins belong to high-viscosity control; low-viscosity margins remain negative. Old Lambda here is 2nu K²-A_plus03 with theta=0. Time refinement on same N/seed reduces sampled energy quadrature defect from .0009536134 to .0002388624 (~4x), not a certified integrator error. For N32 nu=.2 K2 all tested L=3,4,6 positive; K4,L6 not positive. Short pilot, no claim of spatial convergence, no universal sign, no R³ certificate. Full local reproduction script and JSON separate from this note. Selection of L and pilot seeds independent.

## Next
Use signed J_res in existing long matched CORE DNS, measure contribution of each interface and compare with old CLOCK03 on same trajectory. Test mode-weighted Schur operator of outer diagonal mixed work to reduce A_F without increasing L unnecessarily; retain a high-tail analytic remainder and negative controls. Need uniform-in-time control of P_HHH and resolved work, PDE residual and R³ transition. Do not infer proof from finite-grid tests.