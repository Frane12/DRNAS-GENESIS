# Full axial pressure covariance exact adversarial CORE

All 59 actual prior fields independently reconstructed (40 prior strict selected, 19 additional eligible). Positive ν=.001. Full unforced periodic NS initial velocities, projection, actual pressure tangent p_t from all raw crossed nonlinearity modes, material advection along actual reflection-preserved axis. s=G11, k=K11⁰, h=G22−G33, m=〈s〉, b=−m, B=h²/6+ν∆s. Exact physical Ds=−.5s²−k+B verified from full tangent, and Dk from full pressure_t+u·∇k; no axial local Poisson approximation.

On moving axial chord every mean derivative is 〈D_t f〉+Cov(s,f). Therefore C=Cov(s,k), C′=bC−Var(k)+.5μ21+Cov(k,B)+Cov(s,D_t k), μ21=〈(s−m)²(k−a)〉. All five signed terms exact Fourier integrals polynomial in 1/π, rational Machin enclosures. Independently checked via Cov(k,Ds)+Cov(s,Dk)+μ21 and via full actual moving derivative of sk,s,k. Exact square −Var(k)+μ21/2=−Var(k−(s−m)²/4)+Var((s−m)²)/16 checked by raw fourth moment expansions for every field. Pressure-variance square is not viscosity or a separate dissipation budget.

Native CORE 8/8 (7 SAT original clauses and exact witness recomputation, 1 finite DRUP UNSAT), no CDCL fallback. Prior40 C>0 all, C′>0 17, C′<0 23; all59 C>0 56, C′>0 24; simultaneous C,C′>0 23, also Xi′>0 and b′>0 5. Here Xi=a−Qneg. All 23 C,C′ positive have Cov(s,D_t k)>0, negative Var(k) in all 59. No positive C′ with C>0 and negative Cov(s,D_t k) in finite panel (NOT universal UNSAT). Of seven positive a,a′, 4 have C,C′,Xi′ positive. Positive and negative cases retained.

Strongest prior reflected pair abc=(2,−2,2,2),h3 and swapped (2,2,2,−2),ν=.001:
C≈1.552648034, C′≈49.150372409
 = bC .988446438 − Var(k) 10.342471425 − 5.763475752 (halfμ21) + Cov(k,B) .768290032 + Cov(s,D_t k) 63.499583116.
Last term genuine full pressure/material history local tangent split Eulerian inviscid −181.316234133, Eulerian visc +.008021937, material advection +244.807795312. Negative square exists but material covariance overwhelms it initially. Xi′17.16343,b′14.92085,a′13.79071.
Broader witness abc=(1,−3,3,1),h4: C5.44446836,C′101.23774928, Xi′.22578577,b′14.1837691, a′ negative. Last material covariance +116.1413015 dominates despite negative pressure variance−19.300564 and negative halfμ21−3.5636133. No assumed universal pressure weakening.
All are actual periodic initial data, strict local continuity only. No sustained all-time or arbitrary number of reactivations. Distinct states not one trajectory, no new D3 expenditure.

Native artifact all 59 exact rows, CNFs and certificates: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51832580323/artifacts/17866529554 SHA256 adeb1bba5452c58eefcb426f100b1b4b7bf050a520e29ab3c85b35576a4f050e.
