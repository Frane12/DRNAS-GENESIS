# Independent viscosity-variation, shared raw oscillator and fixed Euler audit

Audits GENESIS b80825fe77bb1315c1fd366ce8f7a07f7818a8e2, 0fd986535dde8bc4636614c00ba18617451b7629 and CORE d267d826bd463a02dd7cd604dc06f319196863a9. All exact identities and conditional/scoped constructions pass. No general finite T* cumulative estimate or global regularity result.

## 1. Genuine first/second viscosity differentiation and O(ν³) remainder

Assume one actual smooth Euler v on [0,T], same u0 all viscosities, v∈C H^(s+8), integer s≥4. Prior verified finite-horizon comparison supplies actual NS through T and uniform H^(s+6) for sufficiently small ν≥0, conditional only on this Euler reference. Set projected bilinear B(f,g)=P[(f·∇)g]. The zero-data solenoidal tangent equations are
  a_t+B(v,a)+B(a,v)=Δv,
  b_t+B(v,b)+B(b,v)=2Δa−2B(a,a).
Projected transport energy with prior Cs constants, pressure orthogonality and Leibniz split gives a in H^(s+4), b in H^(s+2) with exactly the displayed Gronwall bounds: Δv cost ≤3 M_(s+6), b forcing ≤6||a||_(s+4)+2C_(s+2)||a||_(s+3)^2. No ν inverse. Actual finite-prefix linear transport existence follows from Galerkin/energy in known smooth v. Pressure variations are quadratic tensor expansion p_a=R_iR_j(a_i v_j+v_i a_j), p_b=R_iR_j(b_i v_j+v_i b_j+2a_i a_j), same gauge.

For wν=v+νa+ν²b/2, completely expanded residual exactly
  Rν=(ν³/2)[B(a,b)+B(b,a)−Δb]+(ν⁴/4)B(b,b),
because coefficients 0,1,2 vanish by actual tangent equations. All terms finite in H^s from tangent regularities. Difference e=uν−wν obeys e_t+B(uν,e)+B(e,wν)−νΔe=−Rν, zero data. Principal transport cancellation and prior bounded-coefficient H^s estimate give norm derivative ≤L_s ||e||_s+ν³(C3+ν0 C4) with archived L_s bounded by actual prior Euler-dependent solution bound plus wν H^(s+1). Hence explicit Gronwall ||uν−v−νa−ν²b/2||_s≤ν³ E_s(t), exact remainder order with constants on known Euler T only. Pressure quadratic expansion and H^s product under R_iR_j tensor contraction gives p=pE+νpa+ν²pb/2+O_Hs(ν³), Hessian in H^(s−2)/L∞.

True parameter differentiability not assumed: at each base ν with μ=ν+h≥0 solve Aν_t+B(uν,Aν)+B(Aν,uν)−νΔAν=Δuν in H^(s+4) by uniform solution bound. Quotient q_h=(uμ−uν)/h satisfies q_h_t+B(uμ,q_h)+B(q_h,uν)−νΔq_h=Δuμ, giving uniform H^(s+4) bound. Subtract Aν equation with leading μ transport; forcing Δ(uμ−uν)−B(uμ−uν,Aν)=O(h) in H^(s+2), hence q_h→Aν there. Difference Aμ−Aν O(h) H^(s+2) from same energy using hΔAμ and coefficient differences. d_h=(Aμ−Aν)/h then satisfies
  d_h,t+B(uμ,d_h)+B(d_h,uμ)−νΔd_h
    =Δq_h+ΔAμ−B(q_h,Aν)−B(Aν,q_h).
RHS→2ΔAν−2B(Aν,Aν) with O(h) H^s; coefficient differences to base ν controlled (second tangent regularity H^(s+2) adequate). Thus d_h converges H^s, proving actual second parameter derivative there. At ν=0 choose right increments only. Exact independent residual bound stronger than merely existence of second derivative, does not assume third actual derivative.

Raw signed viscosity jets (j=0,1,2) of f=||Du||² for linear D:
f0=||Dv||²,f1=2<Dv,Da>,f2=2||Da||²+2<Dv,Db>. Energy time derivatives U1_t=−2Z0,U2_t=−4Z1 exact from Uν_t=−2νZν. P=T(u,u,u) with true three-slot curl/strain contraction: first derivative sum of one a, second sum one b plus twice three two-a terms. Y1=P1−A0,Y2=P2−2A1; GA similarly full projected trilinear. Pressure density G_p=−ω·Hpω first and second formulas in archive pass (cross factor4 with ω_a Hp_a ω_v). Quotient g/h with positive h0 has f1=(g1−h1f0)/h0,f2=(g2−2h1f1−h2f0)/h0. Raw entropy ρ,ℓ=log(1+ρ/ε) derivatives ℓ1=ρ1/r0,ℓ2=ρ2/r0−ρ1²/r0², B,Cp and Fisher first derivative preserving denominator all correct. K=Cp+νL_d gives K0=Cp0,K1=Cp1+L_d0,K2=Cp2+2L_d1. Smooth fixed ε compositions/integrals with Z_E,B_E positive compact-prefix minima give uniform Taylor remainder Oν³ from field expansion; no derivative of record masks at degenerate maximizing times presumed, no sign at Y=0, no plugging ν=0 into raw χ,X,z. Compare νχ,νX,ν²z.

For an actual simple physical event with stated uniform Taylor remainder and derivative convergence, f0(t0)=0,f0'≠0 and derivative margin m on a neighbourhood, true f_t same sign ≥m/2 for small ν and endpoint signs opposite gives unique local root. Substitute t_app=t0+ν t1+ν²t2/2; exact cancellation t1=−f1/f0',t2=−(f2+2f1't1+f0''t1²)/f0'. With stated f0 C³,f1 C²,f2 C¹ near t0, residual ≤C_event ν³ and mean value actual root error ≤2C_event ν³/m. This is a conditional simple-event theorem, not numeric validation or universal preokret. Degenerate event not covered.

Norm ||uν−v||H²=ν||a+νb/2||+Oν³, if a≠0 expand norm with second coefficient <a,b>/(2||a||), if a=0 quadratic leading ν²||b||/2; squared norm expansion as archived. a_t(0)=Δu0,b_t(0)=0,b_tt(0)=2Δ²u0. Uniform small-time high-norm Gronwall gives w=Oνt; actual difference derivative minus νΔu0 is Oνt in H² from higher comparison and smooth v_t, hence w=νtΔu0+Oνt². No universal crossover at t~1/ν or inference past known Euler horizon.

## 2. Shared raw physical-time oscillator (exact ν≥0)

Use raw c=Z/U,m=A/Z,p=P/Z,k=p−νm, q=Sω, v_S=q−pω,d_j=ω·v_S/Z, V_S=||v_S||², h=j−kρ=d_j+νmρ, B=∫ρb,W=b−B, D=D_b+I_F/2, K=C_p+ν(mB+D). Material q law ℒq=−Hpω−2νΣ(∂_lS)∂_lω=−div(F_p+2νF_J) (Ωω=0 and (∂_lΩ)∂_lω=0 because ∂_lΩ corresponds cross product by ∂_lω). No omitted deformation terms. Density B_e=B−C0 has physical B_e'=2K−4νD from previous exact s equation, valid ν=0 independently by original density primitive, not division by ν.

Audit full K′ split: ∫W|q|²/Z=2p C_p+∫W|v_S|²/Z, since ∫Wρ=0. ∫bh=K−νD. Thus 2p C_p−4k∫bh=−2kK+ν[2mK−2pmB+(4k−2p)D]. Also 2h²/r=2d_j²/r+4νmρd_j/r+2ν²m²ρ²/r. With pressure divF split and original mixed/viscous terms this gives exactly K′=P_W−2kK+R_K, R_g=∫W|v_S|²/Z+2∫d_j²/r, R_1,R_2 as archived, no new square or discarded mixed curvature. W may be negative. At Euler R_K=R_g,K=C_p,k=p.

Raw x=K/B_e,d_e=νD/B_e,e_e=ν(2D_b+I_F/2)/B_e,z_e=P0+P_W/B_e,a=2k+2x−4d_e=(log(ZB_e))'. Divide K′ to get x′=z_e−P0+R_K/B_e−a x. Exact P0′=J0−2kP0, P_W′=J_W−2kP_W−2P0 C with C=K−ν(2D_b+I_F/2). Combining yields
  z_e′=J_e−a z_e,
  J_e=J0+JW/B_e+2P0(e_e−2d_e)=J0+JW/B_e−ν P0 I_F/B_e.
Pressure material/Poisson commutator and all J0,JW original signed terms verified in previous 8ab80d... audit. Common integrating factor ZB_e positive locally, (ZK)′=Z(P_W+R_K), (ZB_e z_e)′=ZB_e J_e exact, no uniform endpoint.

H_g=(z_e)_++x² gives full raw law
  H_g′+(2k−4d_e)z_+ +2(2k+2x−4d_e)x²
   =1_{z_e>0} J_e+2x(R_K/B_e−P0)−2x z_-,
since −2x z_+ +2x z_e cancels. Positive-part contact chain a.e. holds for locally AC. At Euler p≥0,x≥0 or actual k≥2d_e,x≥0 favorable left signs; conditional only.

Raw p′=P0+V_S/Z−p²+V_{p,ν} by exact P′=∫ q²−ω·divF−2ν∇ω:∇q and Z′/Z=2k, where V_{p,ν}=2νmp−2ν/Z∫ω·divF_J−2ν/Z∫∇ω:∇q. Add x′: mean P0 cancels, B_e+W=b−C0 gives weighted variance combination, −p²−a x=−(p+x)²−x²+(2νm+4d_e)x. Thus full (p+x)′ exact archive (3), with signed b−C0 and nonnegative d_j²/r≤|v_S|²/Z; no unweighted control inferred. At Euler (p+x)=(log(ZB_e))′/2, response squares geometric normalization, not viscous dissipation.

Integrating raw x equation over z_e≤0,x>0 gives
  ∫(R_K/B_e−P0)dt=Δx+∫[z_-+2(k−2d_e)x+2x²]dt.
On actual k≥2d_e, positive Δx requires positive signed input; no force of such condition, negative k return retained. Countable disjoint intervals additive on compact prefixes, incomplete endpoints retained. Not global uniform source bound or independent extra J_E/A/D3 spending; original I requires actual ν>0 ledger.

## 3. Fixed explicit Euler stress, true raw versus normalized distinction

Normalized periodic u=(sin y,0,sin(x−t sin y)), exact full Euler pressure constant, q=(−cos y cos phase,0,0), ω=(−t cos y cos phase,−cos phase,−cos y), material q constant, vorticity D_tω=q. Exact U=1,Z=1+t²/4,P=t/4,Q=||q||²=1/4. Passive w Hessian wxx=−sin phase,wxy=t cos y sin phase,wyy=t sin y cos phase−t² cos²y sin phase, plus horizontal vorticity derivative, yields A=1+3t²/4+3t⁴/16 (cross phase sine/cos integral zero). V_S=Q−P²/Z=1/(4+t²), corr=P/√(QZ)=t/√(4+t²)→1, ∫_0∞V_S=π/4, raw ∫P=T²/8 and ∫Q=T/4 diverge only at infinite time. Increasing alignment and persistent P,Q are genuine, no finite-time singularity.

For any fixed ε>0, ρ=(1−τ)(X+Y)+4τXY, τ=t²/(4+t²), independent cos² phases; D=4XY−X−Y mean zero. B_e,τ=∫b D, B_e,ττ=∫D²/(ρ+ε)>0. At τ=0 strict size-bias: dμ*=2X dμ dominates X strictly, E(4XY f(X+Y))=E f(X*+Y*), E((X+Y)f)=E f(X*+Y), f=log(1+(X+Y)/ε) strictly increasing, hence B_e,τ(0)>0. Convexity yields derivative positive throughout compact τ∈[0,1], bounded above and below by positive constants for fixed ε. Actual Euler B_e,t=2Cp, so K=Cp=τ_t B_e,τ/2>0 all finite t>0, late ∼t^-3 and exact ∫_0∞ K=(B_e(1)−B_e(0))/2 finite. This is normalized covariance saturation with raw P growth, not raw nonlinear production stopping.

Inviscid H=P/(2Z²)=t/[8(1+t²/4)²] peaks at 2/√3 then decreases; J_+'=P²/Z³=t²/[16(1+t²/4)³] peaks at √2; α_eff=(dlogP)/(dlogZ)=1/2+2/t²<3/2 after √2. Integral ∫J_+'=π/32 by t=2x and beta integral. These exact normalized falls coexist with increasing true P,A and alignment. No viscosity normalization at Euler. This refutes universal local geometric forced brake, not finite-time regularity of arbitrary Euler/NS.

Same fixed periodic initial data actual small positive ν horizontal e^-νt shear, vertical linear advection-diffusion, smooth convergence on chosen finite horizon (as independently audited), strict P,K positive on [a,T], a>0, persists sufficiently small ν; no all-time sign for fixed ν (physical pump decays, periodic cutoff as before). Genuine finite-energy R³ Euler or sufficiently small positive NS transfer through arbitrary chosen finite T via prior independently audited slow-modulated compact curl cutoff and actual Hölder/energy continuation, which works also ν=0 with actual Euler pressure gradient stability. Actual full pressure need not be zero after localization, parameter L/data can differ for different T. No single global smooth R³ Euler history asserted. These exact tests do not force or exclude generic finite-time singularity. J_E/A,¾D3 untouched. GLOBAL REGULARITY — OPEN.
