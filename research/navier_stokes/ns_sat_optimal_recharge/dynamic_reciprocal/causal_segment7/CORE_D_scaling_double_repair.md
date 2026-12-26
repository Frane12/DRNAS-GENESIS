# CORE repaired scaling derivative D=0 and D'=0 with next derivative audit

Scope: actual smooth unforced NS local solutions, not singularity construction. Not the previous D=C_N−νV. Here D=A'/A−3Z'/Z=(log(A/Z³))'. Preserve physical J_E/A and ¾D3.

Use exact periodic 2D3C family from f5d1706c: u=(0,a sin x,Re(i e^{iy}Σ C_j e^{ijx})), a=e^(−νt), C0=−1,C±1=±ε/2,C±2=−h/2. Full recurrence N_j=−a diff C_j/2, C'_j=N_j−νλ_j C_j, λ_j=1+j², diff C_j=C_{j−1}−C_{j+1}. All temporal jets retain generated modes. At t0:
 U=1+ε²/4+h²/4; Z=1+ε²/2+5h²/4; A=1+ε²+25h²/4; B=1+2ε²+125h²/4;
 P=ε(2+3h)/8; GA=ε(6+21h)/8.
 Choose exact ν=(GA/A−3P/Z)/(B/A−3A/Z). Then D=0 identically at t0. D_ν=2(3m−B/A)>0 in the cases below. Derivatives:
 D' = A''/A−(A'/A)²−3[Z''/Z−(Z'/Z)²],
 D''= [A'''/A−3A'A''/A²+2(A'/A)^3]−3[corresponding Z].
 N'=ν diff C/2−diff C'/2; C''=N'−ν λ C'; N''=−(ν²diff C−2νdiff C'+diff C'')/2.
 Moment derivatives for k=0..3 at t0: M_k'=−ν+Σ λ^k C C', M_k''=2ν²+Σ λ^k[(C')²+C C'']. Production J_k'=Σ λ^k(C'N+C N')/2, J_k''=Σ λ^k(C''N+2C'N'+C N'')/2. Then Z''=2(P'−νA'), A''=2(GA'−νB'), Z'''=2(P''−νA''), A'''=2(GA''−νB''). These are exact finite witness calculations, not raw C4 bound for continuation.

## Simple repairs, opposite next sign
ε=−2,h=−2,ν=9/814,U=3,Z=8,A=30,B=134,P=1,GA=9; Z'=544/407,A'=6120/407,D=0,D'=2895663/6625960>0,Dν=407/30. (AV)'=742/407>0,(ZΔ²)'=5226/407>0,S_o=36/13>0,n=2839/12210>0,K=45/32>1.
ε=1,h=1/4,ν=504/19105,Z'=171599/305680,A'=779841/305680,D=0,D'=−16037595204/125341351985<0,Dν=76420/15453. (AV)'=11091007/3087368>0,(ZΔ²)'=57794749582/113941245645>0,S_o=−27/137,n=1100891482/2130914385>0,K=12393/10201.
So both next signs are physically permitted under both increasing grad channels. First case also positive orthogonal feed.

## Deliberate double repair

Fix h=1/4, ε in [19/16,5/4], ν(ε) as above. Exact 256 rational interval boxes verify strictly ν>.034, Z'>.624, A'>2.944, P>.408, GA>1.669, Dν>5.298, (AV)'>3.994, (ZΔ²)'>.544, n>.4909, K>1.2008, S_o<−.125 throughout. Endpoints D' exact −894189639794307/32847151555599040 and +102001283/7873975816, so IVT gives D'=0 along D=0 family. In fact exact sign bracket ε∈[82555817/67108864,41277909/33554432] (~1.23017754). On this *entire* rational tiny interval, exact interval recurrence above gives .07496<D''<.07498. Thus there is actual periodic initial datum passing D=D'=0 with next D''>0, not D''=0. S_o negative, but true common n and both gradient channel growth positive. No claim this is the only next sign or no further repair.

## Finite-energy R³ genuine counterparts
Apply previous compact smooth divergence-free slow-envelope localization (dd457dde) uniformly over each fixed compact parameter interval; the exact ν_L=(GA/A−3P/Z)/(B/A−3m) using localized moment ratios converges uniformly to positive periodic ν(ε) and enforces D=0 exactly. Denominator bounded away zero by Dν margin. Local time-jet convergence to periodic values follows from the same cutoff estimates differentiated recursively in actual full Leray nonlinearity: all finite spatial derivatives bounded, commutator/cutoff layers negligible per volume; compare each projected nonlinear jet to its localized periodic divergence-free jet, whose correction is O(L^-1) in flat-core normalized H^s and thin transition contribution O(sqrt η); finite induction using product estimates and Leray H^s contraction. Viscosity ν_L convergence uniform. Thus all strict normalized signs of D' (simple cases) and D'' (double tiny bracket) persist. In double case exact continuous ε↦D'_L and opposite strict endpoint signs give IVT root D'_L=0 with D''_L>0 and all uniform positive margins. True smooth unforced R³ local existence then gives D(t)>0 for small t>0 (double root), and opposite transversal crossing directions simple cases, Z′>0 and true M=Z. No trajectory reset, no periodic identification with R³; exact existence via localization and IVT, not explicit decimal localized root.

## Scope of scaling test
On active record log Hinv'=D, but D=0 not necessary for generic blowup or equivalent to classical Type I/II. Conditional differentiable pure powers Z~s^(-α), A~s^(-β), s=T−t, finite ∫Z gives α<1 and H¹ lifespan α≥1/2. Active Sobolev P≥νA yields β≤3α; Z′≤2Cp Z^(3/4) A^(3/4) yields β≥(α+4)/3; Cauchy with finite U gives β≥2α; finite a-clock β−2α<1. Only minimal pure enstrophy exponent α=1/2 forces β=3α. For α>1/2 scalar allowed interval with β<3α exists, D≈(β−3α)/s<0. These are necessary scalar conditions under assumed differentiable powers, not sufficient NS realization, not conventional velocity/vorticity Type I/II equivalence. There is no proof that an infinite sequence of all D derivatives zero is necessary for singularity, and the repaired witness remains local smooth. All budgets untouched.
