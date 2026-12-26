# Independent signed H″ continuum certificate: actual t∈[0,.009]

Same strongest actual periodic smooth seed, same unforced trajectory from t0. Degree6 exact center v(t), full polynomial residual r=v_t−F(v). True state u with analytic radius residual tube as in 09b12155481621f13065142507c366bd65bb7de4. The signed diagnostic G(v)=H′ at state v is the exact full NS vector field derivative, not time derivative of H(v(t)). Let ℓ=degree6 center coefficients in degree6_center_signed_Hprime_low_verified.json. These eight coefficients n0..7 are computed using all quadratic generated frequencies, integer Fourier Sω and ω⊗ω products, exact pressure via −div N, mixed viscosity exactly zero. Exact low coefficient identity G_n=(n+2)(n+1)Z_{n+2}/2 through n<5. No pressure projection dropped.

True H″=DG(u)[F(u)]. Center diagnostic derivative G(v(t))′=DG(v)[F(v)]+DG(v)[r]. Signed decomposition and correction:

G_s=||Sω||², G_p=−∫ω·Kω (iso+aniso), G_v=2ν∫∆ω·Sω (mixed ∫ω·∆Sω=0), D′_n=2ν⟨Au,A N(u,u)⟩, D′_ν=−2ν²||A^{3/2}u||²; G=G_s+G_p+G_v−D′_n−D′_ν. 
For a common state moment bound U_m and direction z=r with D_m z, stretch and total pressure derivative each ≤4 U1³ D1z. Pressure Fourier Hessian has operator multiplier norm1, its iso part1/3 and aniso2/3; q=tr G² product norm ≤D1u². Visc derivative ≤2ν[D3z U1²+2U3U1 D1z]. D′ nonlinear derivative ≤2ν[D2z B2(u,u)+D2u(B2(z,u)+B2(u,z))], B_m(x,y)=Σ binomial(m,j) D_jx D_(m−j+1)y. D′ diffusion derivative ≤4ν² U3D3z. No doubled dissipation. Use full residual actual moments and preserve signs until approximate state/r correction magnitude.

True-vs-center derivative difference using F shared moments F_m, ε_m=D_m(u−v), δ_m=D_m(F(u)−F(v)):
- stretch & total pressure combined ≤8[3U1²ε1 F1+U1³δ1], multilinear telescope.
- visc ≤2ν[δ3 U1²+2F3 U1 ε1+2(ε3 F1 U1+U3 δ1 U1+U3 F1 ε1)].
- diffusion ≤4ν²(ε3 F3+U3 δ3).
- D′ nonlin uses B2 pair difference δB2=Σ binomial[ε_j^x U_(3−j)^y+U_j^x ε_(3−j)^y]; error ≤2ν[δ2 B2(u,u)+F2 δB2(u,u)+ε2(B2(F,u)+B2(u,F))+U2(δB2(F,u)+δB2(u,F))]. F3 via N3+ν higher D5. D5 center moment ≤radius*D4, true error from analytic radius. Norms on real normalized T³. All contraction estimates hold in Fourier via vector Euclidean norm and componentwise Re+Im upper bounds.
- High-time-degree tail n≥8 of full finite G(v) polynomial bounded coefficientwise (not spatial truncation): majorant 2(D1v)^4+2νD3v(D1v)^2+2νD2v B2(v,v)+2ν²(D3v)^2 using *positive coefficient sequences* in v(t); derivative tail sum Σ n c_n h^(n−1).

BigInt verifier uses exact positive moment cap, exp bound and bootstrap; no floating sign inference. σ0=.23, σend=.041, μ21,L39,tube4.105e−9. Center derivative low interval around [-2.85121208,-2.66089126], high-time polynomial tail≤.168353572, center residual correction≤.138030217, state-direction error≤2.269759972. Exact rational resulting actual H″ interval approximately [-5.42735584,-.08474750]. Strict negative throughout [0,.009]. Smaller h=.0085 gives materially larger margin (upper -1.43854661). H,H′ previously certified positive on same actual interval. This is actual early concavity of H, not certification of future sign crossing or regularity. Neither finite center nor current actual periodic certification is R³ general result.

Replay: node verify_signed_Hsecond_center.js degree6_center_and_residual_verified.json degree6_center_signed_Hprime_low_verified.json 9/1000 23/100.
