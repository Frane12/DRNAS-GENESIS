# Exact actual axial first/second signed force derivatives: initial curvature audit
Original seed abc=(-1,-1,-1,-1),h=-1,ν=.001 and stronger abc=(2,-1,2,0),h=4,ν=.001 from native reflection-symmetric witnesses; material pair x=(π/2,0,0), y=0. All zero angular terms are exact from full reflection invariance; no imposed reduced solver.

## Fully generated Fourier jets and independent checks
Raw convolution N(a,b)=−a·∇b. u_t=P N(u,u)+νΔu; u_tt=P[N(u_t,u)+N(u,u_t)]+νΔu_t; u_ttt=P[N(u_tt,u)+2N(u_t,u_t)+N(u,u_tt)]+νΔu_tt. Pressure bilinear Poisson p(a,b), p_t=p(u_t,u)+p(u,u_t), p_tt=p(u_tt,u)+2p(u_t,u_t)+p(u,u_tt). All generated modes retained, exact complex rational arithmetic; vanish only exactly zero coefficients. Nonzero support u=20,u_t=92,u_tt=308; u_ttt=684 original /682 stronger. Pressure p,p_t,p_tt=80,250,628 original /76,250,620 stronger. Exact independent check i k·N^(m)=−|k|² p^(m), m=0,1,2, and projected divergence zero. No finite differences or external pressure.

On invariant axis D_t g=g_t+U g_x and D_t²g=g_tt+2U g_tx+U²g_xx+a g_x. Evaluate at exact quarter-period Fourier phases, g=a_p=−∂1p or a_ν=νΔu1 including transverse Laplace derivatives. This yields exact endpoint a_g,j_g,k_g. Independent actual material velocity recurrence checks a=u_t+Uu_x, j=u_tt+2Uu_tx+U²u_xx+a u_x, k=u_ttt+3Uu_ttx+3U²u_txx+U³u_xxx+3a u_tx+3Ua u_xx+j u_x, all equal force-summed a,j,k rationally. No missing D_t commutator.

Root angular axial note 1ef40877 product formula audited: X_g=δ(h_s' a_g), X_g'=δ(h_s''a a_g+h_s'j_g), X_g''=δ(h_s''' a² a_g+h_s''j a_g+2h_s''a j_g+h_s'k_g). B_g=K(X_g q+H F_g), B_g' and B_g'' ordinary Leibniz all terms. Verified sum Bp+Bν=B' and Bp'+Bν'=B''. Full h_s=s² at positive endpoints; fixed-W=1 soft h_s=s²−s+1−1/(s+1), h_s'=2s−1+1/(s+1)², h_s''=2−2/(s+1)^3, h_s'''=6/(s+1)^4. Root note S_g,R derivative coefficients independently verified: S_g=ρ^-3 B_g; R=−3qB/ρ⁴; S'=S_p+S_ν+R. Exact polynomials in x=1/π archived; signs from alternating-series rational Machin π interval, decimal previews for communication only (truncated to 9 places).

## Stronger soft W=1 witness, initial derivatives
Physical pressure source (S_p,S_p',S_p'') approx (+496.921588827,+9183.036833743,−98125.194454533).
Physical viscous source (S_ν,S_ν',S_ν'') approx (+0.025238692,+0.104070094,−20.384113831).
Radial source (R,R',R'') approx (+22.443148205,+1485.081584270,+62986.696161402).
Total S',S'',S''' approx (+519.389975725,+10668.222488108,−35158.882406963). Full h gives same signs, S'≈556.244229026,S''≈11451.674866673,S'''≈−36065.793749761. Thus pressure and viscosity production are rising initially but their second derivatives are negative; radial source and its first/second derivatives are positive. Net third derivative negative, not current decrease or guaranteed later preokret. Angular mechanism exactly absent. All strict signs persist on some nonzero smooth local interval, not all-time.

## Original soft W=1 witness
Pressure derivatives all positive, viscous force and first/second derivatives all negative, radial all positive. S'≈5.371314507, S''≈30.197842908, S'''≈201.678822204. Full h same sign pattern (S'≈7.58703458,S''≈38.509920965,S'''≈248.119476674). No universal derivative sign inferred. The signed 3D pressure/visco dynamics can differ greatly despite same symmetry. No global proof.

## Native finite panel completion
Run 51824840273/job160219913546 terminal success; 1429 exact Fraction rows. 298 meet strict H,b,Db,pressure and full growth, 40 full Bν>0, same 40 also strict soft W=1 pressure/growth and Bν>0. Native CORE 0.1.2 methods fusion_constructive_repair/fusion_case_decomposition/root_conflict, certificates MODEL/DRUP per logs, no CDCL fallback. Fourth UNSAT finite selector uses analytically established zero angular component; not separate proof of invariant symmetry or continuum. Strongest row reproduced exactly. Complete native log records and artifact metadata follow, not an independent ZIP verification claim.
