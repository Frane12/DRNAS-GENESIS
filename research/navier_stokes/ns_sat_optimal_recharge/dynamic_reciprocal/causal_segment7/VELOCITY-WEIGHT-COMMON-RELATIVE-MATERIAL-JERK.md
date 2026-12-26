# Velocity-weight causal feedback: exact common/relative split and four-way critical ratio derivative
26 Dec 2026. Actual axial CAP=1 velocity weight W=B/q² from daa1ea... . Distinguish from other manuscripts' geometric velocity-weight symbol W_geo. No division by transverse speed. No D3 debit, no assumption of permanent W concavity.

## 1. Convex secant in actual signed axial endpoint velocities
Define scalar m=(U+V)/2, q=U−V, η=θ−1/2∈[−1/2,1/2], s_θ=m+ηq. Actual h(s)=s³/(|s|+1), c=κ+3=13/4. 
W(m,q)=c∫₀¹ h′(m+ηq)dθ, B=W q², S=W b²/ρ. The derivatives h′=2|s|−1+(|s|+1)^−2, h″=sgn(s)[2−2/(|s|+1)^3], h‴=6/(1+|s|)^4 with continuous values at 0. Thus
 W_m=c∫h″, W_q=c∫η h″;
 W_mm=c∫h‴, W_mq=c∫η h‴, W_qq=c∫η² h‴.
The Hessian in (m,q) is PSD (integral h‴(1,η)⊗(1,η)); W even separately in m and q by symmetry and h′ even. Consequently m W_m≥0 and q W_q≥0 globally, including sign changes, with no division by q. For actual axial pressure acceleration endpoints define
 m′_p=(a_{p,U}+a_{p,V})/2, q′_p=a_{p,U}−a_{p,V}; analogous ν; m″,q″ from real material jerks (full Poisson as already derived). 
 W′_g=W_m m′_g+W_q q′_g,
 W″=W_m(m″_p+m″_ν)+W_q(q″_p+q″_ν)+W_mm(m′)^2+2W_mq m′q′+W_qq(q′)^2.
Quadratic group is nonnegative collectively, not necessarily every cross term. Its pressure-only and viscosity-only pieces are quadratic in the respective (m′_g,q′_g), with actual cross acceleration retained once; jerk terms no imposed sign. 
The raw critical pressure/viscosity source is
 B′_g=q²W_m m′_g + q q′_g(2W+qW_q).
The coefficient 2W+qW_q≥0. Therefore on a compressing axis q<0 with opposing longitudinal pressure q′_p>0, the entire RELATIVE raw pressure contribution is nonpositive. Any positive total critical raw pressure on that pair must come from the actual COMMON endpoint acceleration raising speed weight (sign of W_m m′_p), not hidden relative pressure or missing angle. Same conditional statement for viscosity. It does NOT force total W′, W″ or later pressure sign. This is a true general sign lemma for this axial speed map, not a 3D global regularity result.

## 2. Two equivalent four-way signed derivatives of critical ratio
Use prior r_L=R_b/b² and r_C=−(P_c+V_c)/(3bS). On actual axis r_C=(2/3)r_L−W′/(3bW). For b>0,W>0,S>0 the derivative splits exactly into
 r_C′=(2/3)r_L′ − W″/(3bW) + W′ b′/(3b²W) + (W′)^2/(3bW²).
Separately direct critical force ratio differentiation gives
 r_C′=−P_c′/(3bS)−V_c′/(3bS)−r_C b′/b−r_C S′/S.
These four-term representations agree; they are two descriptions, not added contributions. Use nonsingular cross-multiplied raw identities when denominators vanish. No normalizing denominator counted as dissipative physics.
Cumulative exact W evolution W(t)−W(s)=∫[W_m m′+W_q q′]; W′(t)−W′(s)=∫ all actual jerk/acceleration pieces. Weighted critical W″ telescope from daa1ea... retains endpoint and changing b²/ρ. PSD acceleration group does not give a negative W″; common pressure jerk may or may not dominate. No permanent concavity/preemptive turnover inferred.

## 3. Actual full spectral .5615 and .600 endpoint jet decomposition (not new dense continuation)
Reconstructed directly from 049789... native full order3 endpoints, checked against c94ed64... exact ratio jets. Use scalar axis orientation x1, opposite transverse components numerically roundoff; compare original path, no resets.
At .5615: W′ common pressure +10.313946755, relative pressure −.008148523; common ν +.009252669, relative ν −.000059780. At .600: +9.669524500, −.009285569; +.009182317, −.000054784.
Raw PRESSURE B′ decomposition common +14.268666333 vs relative −11.187369103 at .5615 (net feeds +3.08129723); at .600 common +12.964771354 vs relative −14.282364412 (net opposes −1.31759306). Actual relative pressure already opposed both times. This isolates physical reason for critical sign change without assuming a longitudinal sign change.
W″ .5615: positive acceleration group .561804748+.034866722+.003345157=.600016627; common pressure jerk −15.880790805, relative pressure jerk −.056622294, common viscosity jerk −.001957245, relative viscosity jerk −.000011606; total −15.339365324. At .600: acceleration .452432956+.036341663+.004802770=.493577389; common pressure jerk −18.513470404, relative pressure jerk −.046529626, common viscosity jerk −.002723182, relative viscosity jerk −.000014843; total −18.069160666. Thus same common pressure acceleration feeds W strongly, but its own material change (common pressure jerk) dominates W curvature negatively on these TWO actual fields. No claim sign persists through unsampled interval.
Four W-form r_C′ terms at .5615: +1.197999911,+.355561152,+.216649111,+.216721679 =1.986931853. At .600: +1.064165900,+.391651007,+.178600729,+.172251907 =1.806669544. Direct pressure/visc/b/S form at .5615: +1.734625839,+.005603305,+.045728613,+.200974096; at .600: +1.906265661,+.005656218,−.019142483,−.086109852. Both representations agree to ~9e−16 from same stored numerical full jets. This is not a continuum interval certificate.

## 4. General near-axis extension
Keep matrix secant D=∫Dh(V+θd)dθ, d=q n+z, sym(DᵀK)=L, B=q² nᵀLn+2q zᵀLn+zᵀLz as in previous note. Full m=(U+V)/2 and d differential of D with vθ=m+ηd, aθ=m′+ηd′. D′=∫D²h[vθ][aθ], D″=∫[D³h[vθ][aθ,aθ]+D²h[vθ][jθ]]. Derivatives of n,K retained via exact 3D pair law. Capped map has appropriate derivatives away from zero and regularized/continuous weak formulas across zero; no angular quotient. The scalar PSD secant W and sign result above rely on AXIAL scalar velocities; do not extend sign of W_q to arbitrary orientation or substitute cap h for original homogeneous master. Small transverse relative velocity does not force local shear/vorticity small (CORE exact earlier). 
The remaining critical amplitude-weighted covariance and unmatched actual projected residual R_rem are not bounded by these identities alone. New signed excess-amplitude clock separately being audited; do not confuse it with q²-weighted source. Existing single ¾D3 whole.
