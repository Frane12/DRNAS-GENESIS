# P0 — terminal-shell adjoint budget (69)
18 December 2026. Start/prewrite main 081949dd6be125285278a02eb17361e3816ca9c1. Canonical P0 blob 1248f2428c3ffe663bddb564dea57701696b4743; prior e5f81974 and 5272b35d Gaussian flux/renewal notes, OBSTRUCTION68, #300/7791056260 and RHYTHM62, #416/7836023519, /7836047374, /7836154408, /7836185801 and draft PR435 read. This is a different diagnostic for the NEW annular stock report, not another DNS, a new campaign, a duplicate material traction audit, or a claim of bibliographic novelty.

## Exact on a smooth unforced NS prefix
Let z=|omega|^2/2, Z=int z, S=sym grad u, X=int |grad omega|^2, P=int omega^T S omega. On T3 or R3 with sufficient smoothness, integrability and vanishing boundary terms, z_t+u.grad z=nu Delta z+omega^T S omega-nu |grad omega|^2. Choose nonnegative smooth terminal shell partition chi_i with sum chi_i=1 at b. For the actual velocity history on [a,b], solve the *backward adjoint*:
    (partial_t+u.grad+nu Delta) w_i=0, w_i(b)=chi_i.
This is well posed on a smooth prefix by time reversal (forward parabolic); 0<=w_i<=1 and sum w_i=1 by uniqueness/maximum principle. It is not a forward diffusion with a negative diffusivity, a material label or a causal prediction from a single snapshot. R3 can use compact supported inner weights and a bounded complementary outer weight; integrate by parts via cutoffs and assume finite relevant norms.

For W_i=int w_i z, P_i=int w_i omega^T S omega, D_i=nu int w_i |grad omega|^2,
    W_i'=P_i-D_i.
Proof: transfer derivatives of z onto w_i, then cancel with adjoint. No new dissipation. Fixed Eulerian shell stocks Z_i(t)=int chi_i z(t) therefore obey the endpoint identity
    Z_i(b)-Z_i(a)=F_i+int_a^b(P_i-D_i)dt,
    F_i=int (w_i(a)-chi_i) z(a).
F_i is the net redistribution of initial stock under the actual history's passive advection-diffusion, not an instantaneous physical surface flux. D_i>=0, P_i signed; sum F_i=0, sum P_i=P, sum D_i=nu X. In particular if a shell gains more than its passive baseline, the cumulative signed source exceeds dissipation; a gain smaller than that baseline need not signify local amplification. The weights assign source contributions to terminal receivers and may spread across many geometric shells. Do not equate this with same-material-particle tracing, or infer where a particular peak was born without that tracing.

## Weighted relative kinetic stock and signed pressure
For each finite nonzero weight mass m_i=int w_i (constant in time), define M_i=int w_i u, U_i=M_i/m_i, K_i=1/2 int w_i |u-U_i|^2. On R3 use finite-mass weights for relative means, not the infinite-volume complement. From momentum and kinetic balances,
    M_i'=int p grad w_i,
    K_i'=J_i^p-nu int w_i |grad u|^2,
    J_i^p=int p (u-U_i).grad w_i.
Indeed E_i'=int p u.grad w_i-nu int w_i |grad u|^2 and K_i=E_i-|M_i|^2/(2m_i). Pressure gauge constant cancels by divergence-free and integral grad w_i=0; translation of inertial frame with translated weights and subtraction of mean preserves relative K. Diffusive flux is absorbed in the adjoint, and weighted |grad u|^2 is NOT physical 2|S|^2 in a general subregion. This is not the canonical fixed-material-volume J_rel and must not be added to it. Relative K_i do not sum to E: missing resolved mean-energy stocks must be retained. Absolute E_i sum to E, pressure works sum to zero. Dimensional check: W_i has L^3/T^2, P_i,D_i L^3/T^3, K_i L^5/T^2, J_i^p L^5/T^3 (unit density); w_i dimensionless. At zero K or W use endpoint stock, no division.

## Record and CLOCK link, not a closed a priori gate
On any interval with global Z>0, exact signed record budget log[Z(b)/Z(a)]=sum_i int (P_i-D_i)/Z dt. A final doubling requires log 2, irrespective of individual shell gains; positive parts of separate shell rates may overcount cancellations. This is the global normalized enstrophy ledger used as an alternative view of OBSTRUCTION68, NOT an equality with RAW08/B_hi and NOT a separate energy payment. Global E'=-2nu Z, ell^2=E/Z, Theta=nu int Z/E dt, E(b)/E(a)=exp(-2Theta); no independent prediction of normalization. A uniform fixed-data bound on cumulative positive normalized net production on disjoint late records remains missing. Pressure work has no universal sign. No monotonicity of shell volumes or vortex coherence used.

## Exact adverse T3 control (no numerical PDE run)
Reference units T3=(2pi)^3, nu=1, u=(exp(-t)sin y+0.5 exp(-4t)sin(2y),0,0), p constant, P identically zero, smooth full unforced NS solution. t=a=0, b=log 2. Choose chi=Fejer_N(y-pi/3)/N in [0,1], chi_complement=1-chi. Fejer_N=(1/N)|sum_{j=0}^{N-1} exp(ij(y-pi/3))|^2; its mean is 1, so chi mean 1/N. u.grad w=0 and w(t)=exp((b-t)Delta)chi. Report each stock per fixed weight mass, not per full-domain volume. Let c_k=cos(k pi/3), q_k=(1-k/N)c_k for k<=4 and N>4. z cosine terms (k, exponent alpha, coeff) are (0,2,1/4),(0,8,1/4),(2,2,1/4),(4,8,1/4),(1,5,1/2),(3,5,1/2). |grad omega|^2 terms are (0,2,1/2),(0,8,2),(2,2,-1/2),(4,8,-2),(1,5,2),(3,5,-2). Initial fixed stock is sum q_k coeff; terminal is sum q_k coeff 2^(-alpha); passive baseline is sum q_k coeff 2^(-k^2); integrated dissipation is sum q_k coeff [2^(-k^2)-2^(-alpha)]/(alpha-k^2) using the gradient list. All rational; independent exact Python Fraction calculation executed for N=16,32,64,128,256, residual terminal-baseline+dissipation exactly 0 in all five.
For N=128, initial fixed stock=1/64=.015625; final=1621/65536=.0247344970703125; gain=597/65536=.0091094970703125 (+58.30078125%); passive baseline=10324321/16777216=.6153774857521057; F/m=.5997524857521057; D integrated/m=9909345/16777216=.5906429886817932; P=0. Thus a genuine smooth fixed receiver can gain enstrophy entirely through redistribution, despite no nonlinear stretching anywhere. Window narrowing changes observable, not a mesh refinement: at N=64 fixed stock actually decreases. No arbitrary-3D or finite-energy R3 transfer from this periodic shear. No dt or grid error for this analytic control; actual N256 convergence still unverified.

Reproduction (Python standard library):
```python
from fractions import Fraction as Q
c=[Q(1),Q(1,2),Q(-1,2),Q(-1),Q(-1,2)]
z=[(0,2,Q(1,4)),(0,8,Q(1,4)),(2,2,Q(1,4)),(4,8,Q(1,4)),(1,5,Q(1,2)),(3,5,Q(1,2))]
d=[(0,2,Q(1,2)),(0,8,Q(2)),(2,2,Q(-1,2)),(4,8,Q(-2)),(1,5,Q(2)),(3,5,Q(-2))]
p2=lambda n:Q(1,2)**n
for N in (16,32,64,128,256):
    w=[(1-Q(k,N))*c[k] for k in range(5)]
    start=sum(w[k]*v for k,h,v in z)
    end=sum(w[k]*v*p2(h) for k,h,v in z)
    base=sum(w[k]*v*p2(k*k) for k,h,v in z)
    loss=sum(w[k]*v*(p2(k*k)-p2(h))/(h-k*k) for k,h,v in d)
    assert end==base-loss
    print(N,start,end,base,loss,end-start)
```

## Current archive/coordination status
Five historical priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 return respectively 14/10/17/12/1 success jobs and 54 artifact entries. Latest orchestrator 50252663515 same jobs 154991602874,154992279403,154992279410 success,154997516179 skipped; same artifact IDs 17207425612/17207156134/17206569947/17206384056 and digests as OBSTRUCTION68. Continuation 50254480310 same skipped job 154997541561, no artifact. Recent 30 runs all completed; separate in_progress/queued/requested/waiting/pending queries each 0. No new IDs on scoped lists; previously read logs/ZIPs not reprocessed. CLOCK inventory incomplete, prior matched-Re control11 and RHYTHM62 preserved, no verified uncovered compatible input. No new native CORE/NEMESIS/NHC/DNS, NOT_RUN.

New compared with 68: #416/7836154408 reports outer r>=4 Eulerian stock +271.89053848 on N256 t1.668->2.004 while global Z rises +115.17954098; local P-D samples are NOT derivatives without flux. #416/7836023519 reports central omega -2.04891% vs sampled peak, relative K -16.60062% vs omega peak, coherence .999992775754. These are parallel worker reports, not independently replayed here; raw ZIP not uploaded and no new whole-window N/dt certificate. PR435 has material traction audit; keep it separate. The new adjoint receiver method requires actual velocity history, not three checkpoints alone. Do not compute a fictitious F_i from those snapshots; no claim that outer gain is transfer, local creation or decoherence.

Next single priority: on accessible existing matched full velocity history, evaluate terminal shell weights and the signed receiver budget, with separate grid and time refinement and projection residuals; if absent request archive access rather than rerunning. Fixed-data late-record bound and global regularity R3 OPEN. No proof-memory promotion.
