# MEMORY-CLOCK05 — signed modal renewal and energy-clock synthesis
13.12.2026. R³ OPEN. Unforced smooth incompressible NS, fixed radial Fourier split on smooth prefixes. Combines CLOCK02/03/04, MINIMAL06/07/08, COMPOSITE02 and RAW-ANGULAR34 (the latter concerns a distinct smooth weighted energy contrast; do not identify it with sharp high-band enstrophy or double-spend viscous reserve).

## Minimal exact identities
E=||u||₂²/2, Z=||curl u||₂²/2, v=P_<K u, w=P_>=K u, eta=curl v, zeta=curl w, H=Z_H=||zeta||₂²/2, Q_H=||∇zeta||₂².
E'=-2νZ; H'=P+J-νQ_H. Betchov P=-4∫det S_w=gamma C, C=∫|-4det S_w|, gamma=0 at C=0. Exact mixed cancellation gives J=<zeta,F+f>, F=P_H Leray(S_v zeta-2S_eta w), f=P_H curl[-(v·∇)v], J4=<zeta,f>, f supported K≤|k|<2K. Pressure remains in full NS. No statistical closure assumed.

## Modal correlation upper bound
In unitary Fourier convention (or normalized T³ Fourier sums), define M_m=∫|zetahat||Fhat|, M_j=∫|zetahat||Fhat+fhat|. Each is nonnegative, finite on smooth prefixes. Per-mode Cauchy followed by shellwise weighted/unweighted Cauchy shows M_m≤CLOCK04 shellbound. Let U4_mix=min(shellbound,A_+ H), B4_abs=min(shellbound,A_abs H)+L_H sqrt(2 Z_buffer) with CLOCK03 definitions.
U5=min(U4_mix+J4, M_m+J4, M_j) is a signed upper bound J≤U5≤U4_mix+J4. Absolute bound B5=min(B4_abs,M_j,M_m+L_H sqrt(2 Z_buffer))≥|J|. Keep signed J4 only in one-sided bound, not in an absolute budget. U5 can be negative, not replaced by zero. No actual total J or H' is used as the new bound; it still depends on the evolving full fields and is not independent a priori closure.

## Signed memory with full dissipation
Let c=2νK² and D_res=ν(Q_H-2K²H)≥0. Define S5=P+U5-D_res. Exact H'+c H=P+J-D_res≤S5, without a gamma premise. For t≥a:
H(t)≤exp[-c(t-a)]H(a)+∫_a^t exp[-c(t-s)] S5(s) ds.
If gC≤theta νQ_H one may instead use c_theta=2(1-theta)νK² and S_theta=(P-gC)+U5-(1-theta)ν(Q_H-2K²H). Never apply conditional estimate when its premise fails. Do not mix the two reserves. The fixed positive c allows negative forcing to cancel earlier positive forcing; positive instantaneous CLOCK04 lambda is not required.
With W=sup over all continuous subwindows [b,t] length≤1/c of positive part of signed convolution of S5, backward partition gives H(t)≤H(a)+W/(1-e^-1). If W is uniformly bounded on all smooth prefixes then Z≤K²E(a)+H is bounded and H1 continuation follows. Establishing such W independent of unknown trajectory remains open.
Energy-time measure dμ=Z dt=-dE/(2ν): same memory is ∫exp[-c(t-s)](S5/Z) dμ on Z>0; zero state handled in original time form. If S5_+/Z≤L uniformly then memory ≤L E(a)/(2ν). This is sufficient, not proved. MINIMAL08 weighted Riccati clock is a separate alternative; keep its actual constants, fractions and reserve.
## Audit and numerical contract
CLOCK04 first three completed jobs (run 49153915324): 4812 cut-time samples, no reported bound violations. At K8 32³ reverse ν=.002 old/04 budget=606296.78/336.812, measured |J| integral=74.775; 48³ holdout ν=.01 old/04=209206.48/107.875, measured=48.142; 32³ ν=.05 old/04=49638.73/8.9334, measured=5.184. Positive conservative lambda at K2 for ν=.05 100%, ν=.01 88.03%, low ν 0%; different seeds prohibit isolating viscosity. Last reverse48 pending at this audit.
New CI records U5,B5, modal estimates, exact RHS and true dissipative reserve, S4/S5 signed source, signed-vs-positive memory, window bounds and energy-clock quadrature. Replay exact piecewise-linear interpolation of sampled source; compare upper replay to actual-source replay, report actual-state replay defect separately. Sampled results not continuous/interval bounds, no global proof. Do not call time-window integral a universal estimate. Main PDF binary unchanged.
Sources: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49153915324 ; CLOCK02 https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49152471997 ; CLOCK03 https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49153360474 .
