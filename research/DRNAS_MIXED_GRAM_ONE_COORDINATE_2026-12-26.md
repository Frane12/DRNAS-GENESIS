# DRNAS — one-resolvent-coordinate exact mixed Gram correlation
26 Dec 2026. **Exact algebraic reduction and conditional upper bound, not universal dominance or proof of regularity.** Coordinate reduction discovered by NEMESIS, independently recomputed below. Same full NS and no raw C4. See f3eeb464... and CORE6ec19489... . Use U=2E, m=A/Z, θ=1/m, γ=c/m=Z²/(UA), δ=1−γ, v_s=V/m, x=λ/m. For normalized spectral probability μ(dλ)=|û|²/U, Eμ[x]=Eμ[x²]=γ,Eμ[x³]=γ(1+v_s). Set t=M0/U=Eμ[1/(1+x)], n_j=M_j/(U m^j). This auxiliary t is an algebraic coordinate, not physical time.
 
## 1. Exact recurrence and nondegenerate reduction
n0=t,n1=1−t,n2=t−δ,n3=1−t,n4=t−δ+γ v_s.
d=Dθ/(U²m²)=(1+γ)t−1, f=Fθ/(U²m³)=δ(1−t), λmix=ellθ/m=f/d. For actual nonzero R³ field, 0<γ<1, d>0 (strict spectral variance with positive resolvent weight). No quantitative uniform gap claimed. Exact normalized residual norm:
 Rθ/A²=[v_s+δ(2t−2+γ)/d]/(Uγ).
Can verify by expansion Rθ/(U m⁴)=n4−n2²/n0−f²/(n0d). This is one shared resolvent coordinate; cannot choose independent extrema of all Mj.
 
Useful rigorous bounds when no full weighted moment available:
 t≤1−γ/2 by Cauchy E[x/(1+x)]≥E[x]²/E[x(1+x)]=γ/2.
 t≥1/(1+γ) by Jensen (no strict gap inferred from Jensen alone).
 Improved lower using variational projection onto span(1,x): E[(1+x)^−1]≥bᵀQ^−1 b, Q_ij=E[(1+x)φ_i φ_j], φ=(1,x), b=(1,γ). Here
 Q=[[1+γ,2γ],[2γ,γ(2+v_s)]], det Q=γ[(1+γ)v_s+2δ]>0.
 Therefore
 t≥[v_s+δ(1+δ)]/[(1+γ)v_s+2δ],
 and d≥γ δ²/[(1+γ)v_s+2δ]>0 when δ>0. 
 The variational inequality follows by expanding E[(1+x)((1+x)^−1−a−b x)^2]≥0 and maximizing over a,b. No higher moment required. On exact monochromatic periodic case δ=0, apply energy cancellation P=GA=0 directly; never divide by zero. Existing actual weighted center or shell masses can tighten this common t interval with certified error; no invented M0.

## 2. Analytic covariance curve: preserve the opposing dependence before taking maxima
Let s=1/d, a=γδ/(1+γ), b=δ/(1+γ), p=P/Z, Nθ²=||N||²+θ||∇N||². Then
 λmix=a s−b,
 Rθ/A²=C−D s, C=(v_s+2δ/(1+γ))/(Uγ), D=δ²/[U(1+γ)],
 Nθ²−P²M0/Dθ=E−F s, E=Nθ²−F, F=P²/[U m²(1+γ)].
Therefore the actual mixed upper (before positive clamp) is
 **b_m(s)=(a s−b)p+√[(C−D s)(E−F s)]**.
All coefficients here fixed at a given actual field except shared s; both factors nonnegative in actual feasible domain. Increasing s increases common multiplier but decreases both residual factors. This captures the real projection tradeoff without independent extrema.
For fixed actual p,γ,v_s,U,m,Nθ bounds, b_m(s) concave on allowed s interval: geometric mean of two nonnegative affine functions is concave (at positive products derivative or direct Cauchy proves this). With P≤0, derivative nonpositive where defined, so maximum at lowest s (boundary continuity). With P>0, possible single interior stationary maximum (flat special case allowed). Exact derivative
 b_m′=a p−(DE+FC−2DFs)/(2√[(C−Ds)(E−Fs)]).
Compare valid endpoints and zeros of equation a p = (DE+FC−2DFs)/(2√...), including sign and nonnegative factors (squaring alone may introduce spurious solutions). This is a quadratic algebraic condition, manageable with exact interval roots. 
**Interval use warning:** concavity holds when other coefficients fixed; a slab with uncertain P, γ, etc needs genuine interval optimization/upper replacement or subdivision of those variables. It is not justified to optimize s at central parameter values and call result true upper. For signed source bounds apply the upper to P and −P with appropriate sign, then intersect old gradient bound and any actual signed source enclosures. No raw C4, no minimum nonzero k on R³, only L² Leray. 

## 3. Crossover and dynamic Gram coefficients
f3eeb464 exact λmix≥1; b_g=p+r_g, b_m=λmix p+r_m, actual improvement iff r_g−r_m>(λmix−1)p before clamp. At true growing record p≥νm>0. Exact actual failure intersection with source-only paid threshold T≥0 is b_g>T AND b_m>T, plus exclusion of all old owners, not universal pointwise Γ sign. Unit C=L=1 reference threshold diagnostic is fixed for the tested finite field; passing proves a valid source-only subset by existing finite clocks, failing does not imply failure at larger admissible constants or divergence. 
Full θ(time)=Z/A dynamics from CORE6ec19489: θ′/θ=−2(C_N−νV); J_j=<N,W^-1 L^j u>, C_j=<u,W^-2 L^j u>, M_j′=2J_j−2νM_{j+1}−θ′C_{j+1}, j≤3. Exact J0+θJ1=0,J1+θJ2=P,J2+θJ3=GA. Therefore
 Dθ′=2[M0 P/θ+(U+θZ)J0/θ²]−2νFθ−θ′(M2 C1+M0 C3−2M1 C2),
 Fθ′=2[M0 GA/θ−U P/θ²+(A/θ−U/θ³)J0]−2ν(M0 M4−M2²)−θ′(M3 C1+M0 C4−M2 C2−M1 C3).
Here C4 is **resolvent-weighted** moment ≤M4≤B/θ, NOT raw fourth derivative moment. Nonnegative viscosity covariance terms retained, moving θ and nonlinearity J0 signed indefinite. This is exact time evolution of ℓθ excluding raw C4, not uniform bound. Full Rθ derivative involves higher M4′; do not assume higher budget. 
No closure of all-record common source or original physical R_rem follows. Full J_E/A and ¾D3 never charged twice.
