# BRIDGE-MOVING-CLOCK14 — energy-paid L4 primitive and bounded-endpoint normal form

14.12.2026. Targeted continuation of BRIDGE-MOVING-BUFFER13 and chapter 14 of the uploaded DRNAS theory 6.0. Use the actual smooth unforced solenoidal R³ NS equations, physical L² norms, unitary Fourier, and sufficient regularity/absolute integrability on smooth prefixes. Periodic Galerkin replay uses discrete Fourier constants separately. General R³ regularity OPEN; no new continuum certificate or bibliographic novelty claim.

## 1. Sharpen the L3 time estimate to L4 without an adaptive-cut assumption

Keep E=||u||²/2, Z=||Λu||²/2, C=||Λ^(1/2)u||²/2, D=2Z. The actual energy law E'=-2νZ and spectral Cauchy C²≤EZ give exactly the sufficient integral estimate
∫_s^t C² dr ≤ (E(s)²−E(t)²)/(4ν).
No uniform instantaneous bound on C is asserted.

Let H,L,B_H,P_A,P_B,P_T,A,S4 and the C1 common symmetric mask of BUFFER13 retain their original definitions, with k>0, 0<Q≤k/8 and κ=10/3. In particular P_B is the smoothed middle work, not the sharp P_mid of the earlier PDF. Let f=A/L and
M=κ/(2ν)∫_{Q<r≤k/2}(S(r)−S(Q))/r² dH_r,
S(r)=(2π)^(-3/2)∫_{|ξ|≤r}|ξ||û|dξ.
Inherit |A|≤M and the two partial cut bounds |A_k|≤11M, |A_Q|≤9M, with A_k,A_Q denoting log-cut derivatives holding u fixed. On Q<r, let C_(Q,r]=∫_{Q<|ξ|≤r}|ξ||û|² dξ/2. Fourier Cauchy gives
S(r)−S(Q) ≤ sqrt(C_(Q,r]) sqrt(r⁴−Q⁴)/(2π).
Indeed the second weight integral is ∫_{Q<|ξ|≤r}|ξ| dξ=π(r⁴−Q⁴). Consequently
M/L ≤ κ/(4πν L) ∫_{Q<r≤k/2} sqrt(C_(Q,r]) sqrt(1−(Q/r)^4) dH_r
≤ κ/(4πν) ρ_B sqrt(C_(Q,k/2]),
ρ_B=H_(Q,k/2]/L≤5/8.
Here ρ_B≤5/8 follows from the actual mobility weight 2(1−w)≥8/5 on r≤k/2. In particular M/L≤c*/ν sqrt(C), c*=5κ/(32π)=25/(48π)≈.165786399054. This is a separate physical R³ estimate; do not copy this Fourier-ball constant to normalized T³.

Thus
∫_s^t |f|⁴ dr ≤ ∫_s^t (M/L)⁴ dr ≤ c*⁴ [E(s)²−E(t)²]/(4ν⁵).
The same bound for the L4 norm applies to the partial normalized coefficients with factors specified below. This improves BUFFER13's L3 time exponent, and does not require the adaptive formula for Q beyond the support conditions. The adaptive Q of that note is still used for energy-paying the low work. On the fixed-E,h family of BUFFER13 §4, |f|~a, D~a⁴. Hence an instantaneous cap of |f|^p by a fixed constant times 1+D (depending only on those fixed parameters) is impossible for p>4. This is an obstruction to that class of pointwise estimates, NOT a proof of failure of stronger time integrability for actual NS trajectories. Chebyshev gives |{t: |f|>R}|≤c*⁴(E(s)²−E(t)²)/(4ν⁵ R⁴). All integrals are on smooth prefixes, uniformly on finite horizons by the displayed energy budget; C and ν have dimensions L_phys⁴/T² and L_phys²/T, so f is dimensionless.

## 2. Combine cut motion with the mobility partial derivative before norms

Write x=log k, y=log Q (logs relative to fixed dimensional references), b=P_B/L, L_k=∂_x L holding u fixed, P_L=<m_Lu,N(u,u)>, B_L=∫r²dL_r, m_L=2(1−w)m. From BUFFER13, L'=P_L−2νB_L+x'L_k, |L_k|≤2L, 0≤B_L≤2B_H, A'=S4−P_B+x'A_k+y'A_Q. Therefore the exact combined quotient equation is
f'=S4/L−b−f(P_L−2νB_L)/L+γ_k x'+γ_Q y',
γ_k=(A_k−f L_k)/L, γ_Q=A_Q/L.
In particular |γ_k|≤13M/L, |γ_Q|≤9M/L. Both have the above uniform finite-horizon L4 time estimates after multiplication of the norm by 13,9. This controls rate products by Hölder IF x',y' have L^(4/3) time bounds; no such bound is inferred here. On the adaptive branch y'=D'/[3(D+D0)], on Q=k/8 it equals x' a.e. All rates retain their actual signs. This combines the k-dependent part of the mobility correction with the cut motion, not the full nonlinear time evolution of L.

## 3. Bounded endpoint and controlled viscous mobility correction

For any fixed dimensionless δ>0 choose the C1 function ψδ(f)=f/(1+|f|/δ). Put dδ=ψδ'(f)=(1+|f|/δ)^(-2) (including f=0). Then |ψδ|≤δ, 0<dδ≤1, |f|dδ≤δ/4; the last follows from (1+a)²≥4a with a=|f|/δ. Use the exact quantile equation x'=(P_A+P_T−2νB_H)/L+b and the preceding quotient identity:
x'+(ψδ(f))'=(P_A+P_T−2νB_H)/L+(1−dδ)b
+dδ[S4/L−f P_L/L+γ_k x'+γ_Q y']+2ν dδ f B_L/L.
This is equality for smooth prefixes and AC cuts, not an extra constitutive equation. The last signed term is bounded above by δν B_H/L, because B_L≤2B_H. Also |dδ f P_L/L|≤(δ/4)|P_L|/L.

Under BUFFER13's sufficient top-work premise κ sqrt(129h)/(2π)≤θν, H=h, 0<θ<2, choose 0<δ<2−θ. Then
x'+(ψδ(f))'+(2−θ−δ)ν B_H/L
≤ P_A/L+(1−dδ)b+dδ[S4/L−f P_L/L+γ_k x'+γ_Q y'].
The endpoint difference of ψδ is at most 2δ in absolute value regardless of f. Retained viscosity is strictly positive; the original νB_H budget is used only once. If the integrated signed RHS after P_A/L has a uniform upper bound, the existing energy-paid low-clock estimate and the small-critical-norm branch yield the earlier sufficient continuation argument (also require its separate small-data premise). This does not prove that premise: the term (1−dδ)b explicitly returns part of the original middle work, S4 is still the actual χ_B quartic source, and the cut rates and P_L remain. In particular one may not divide by 1−dδγ_k without establishing its sign. No use of MIXED12's different unmasked tensor estimate for this source. The transformation bounds endpoints and pays the viscous mobility correction, not the full middle integral. General regularity remains open.

## 4. Executed tests and negative controls

Local Python Fraction checker, seed41614, 5000 rational fixtures: saturation inequalities, exact combined scalar identity, viscous correction inequality and spectral C²≤EZ for eight-atom measures. All pass. Verified all 33 original DYNAMICS09 manifest entries and exact prior BUFFER13 result.json SHA256 b70e7b21ca43380f10b6150431f88b3223bff61d08f140dbb22f5f89be07c3a8. Reconstructed full retained Galerkin projected advection RHS N, E,C,Z,D, H,L,B_H,B_L,P_L, smooth filtered P_A/P_B/P_T and instantaneous cut/mobility rates on seven archived final fields (16³,24³,32³, time refinement, sign reversal, separate seed and ν=.02). Reused A,S4,A_k,A_Q from the frozen BUFFER13 tangent rows; did NOT independently re-enumerate the costly cubic sums here. At k=8,12,16, Q=k/10, 21 field/cut combinations. For δ=1/16,1/4,1/2, 63 saturated identities and viscous bounds. Maximum identity defect 4.440892098500626e−16; minimum slack of retained-viscosity inequality with actual P_T (not assumed absorbed) .00046655948274854087. Discrete local Fourier Cauchy bounds for S(r)−S(Q), partial normalized coefficients and M/L pass, maximum M/discrete local cap .8931263208242265. No physical R³ ball constants or small-h premises transferred to normalized periodic grids.

The 46 existing time samples on seven trajectories also satisfy C²≤EZ; trapezoid ∫C² divided by the energy endpoint budget ranges .878732616588–.883793780006. This is sampled quadrature, not a validated continuum time integral. No new time integration. At δ=1/4, across the 21 frozen states, dδγ_k lies in [.04903484986,.27276857997] (all below 1 here), but the restored middle-work multiplier 1−dδ ranges [.45712789000,.98680638655]. On 32³ final field k=12, f=1.56798799415, ψ=.21562133512, dδ=.01891028158, b=.09282773300, residual middle work=.09107233443. Thus the bounded primitive is obtained at a real cost in the remaining work, not a universal closure. These are related finite snapshot diagnostics; retain all parent tail-resolution caveats. No independent new R³ tests or interval certificates.

## 5. Reproduction and checkpoint

Local audit.py SHA256 fd0004b9463d7bd59dab016829b9eef5356dc196ea301d5a2260d7f4bf5a8324; result.json cdd267c02a885f09cf662ff5949878a0cfef6aa3ab378e11d32365eacf616aa6; run.log ee724d37c4620ca58e92402feedbf8b4dadb2ad9cfe14886c4172b036dfae6f0. Local DRNAS_MOVING_CLOCK14_reprodukcija.zip 1332377 bytes, SHA256 58054c696726cabc524652811e55295f31510399253fee0372d189746574fea9; verified CRC and every package SHA256 entry. Includes original DYNAMICS09.zip, frozen BUFFER13 result JSON, audit.py, output, log, README, manifest. Extract inputs and run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python audit.py DYNAMICS09 BUFFER13 with the included instructions. Binary package and full verifier remain local.

Initial and immediately prewrite HEAD 732f53684dd4ebcec90f929ad347b0e27b91b714, parent BUFFER13 blob d591865f87b61e4622ece6759de4c090bed4ee83; recent 10 commits and 8 runs inspected. Preserve parallel MID-DYNAMICS12, ANGULAR-MID12 and MIXED12. No new DNS, native dispatch, schedule change, PDF edit, or proof-ledger promotion. Autonomous choice of rational saturation, δ panel and seed. Targeted review, not exhaustive historical-source audit or independent peer review. Next: seek a signed bound on the joint remaining RHS; in particular seek control of S4 and rates that does not make the restored middle work unmanageable. R³ OPEN.
