# GENESIS — exact first and second viscosity variations on a known smooth Euler interval

**DOKAZANO, conditional on actual finite smooth Euler history:** full Navier–Stokes viscosity derivatives at ν=0+ with quantitative O(ν³) Sobolev remainder, actual pressure and signed raw observable jets, and simple-event sensitivity. **OTVORENO** Euler regularity past the stated interval, any ν-uniform estimate approaching a hypothetical singularity, and NS global regularity. Neither J_E/A nor ¾D3 is spent.

Same unforced divergence-free initial u0 for all viscosities, on R³ or flat torus without boundary. Let v=u_(ν=0) be an actual Euler solution on [0,T], not a formal continuation. Use L=−Δ, N(u)=−P[(u·∇)u] and Leray projection P. For integer s≥4 assume v∈C([0,T],H^(s+8)); more regularity may be required for specific higher-jet or pointwise event diagnostics. In all ratios exclude zero field, and constant velocity on the torus. By EXACT_SMOOTH_EULER_INVISCID_LIMIT_PHYSICAL_DIAGNOSTICS.md (bca9002), there is an explicit ν0>0 for which every 0≤ν≤ν0 has an actual smooth NS solution through T, uniformly bounded in H^(s+6). This uses the prior finite-time H^j bootstrap at j=s+6, not global regularity.

## 1. True tangent and second tangent equations

Define the bilinear projected transport B(f,g)=P[(f·∇)g]. Then u_t+B(u,u)=νΔu. The first and second viscosity variations a=∂νu|_(0+) and b=∂ν²u|_(0+) solve the zero-data solenoidal linear Euler transport equations

    a_t+B(v,a)+B(a,v)=Δv,                       a(0)=0,
    b_t+B(v,b)+B(b,v)=2Δa−2B(a,a),              b(0)=0.

The corresponding full pressure (R_i R_j multipliers with the same gauge throughout) is

    p_a=Σ R_iR_j(a_i v_j+v_i a_j),
    p_b=Σ R_iR_j(b_i v_j+v_i b_j+2a_i a_j).

Here a,b are vector fields, not independent source/storage scalars. All pressure and nonlinear terms retained.

The standard differentiated transport estimates from bca9002 can be used with the same conservative constants C_j (or any proven larger constants). Write M_j=||v||_(H^j derivative norm). The inhomogeneous linear a-equation at j=s+4 gives

    ||a(t)||_(s+4) ≤ 3∫₀ᵗ M_(s+6)(r) exp[C_(s+4)∫ᵣᵗ M_(s+5)(q)dq] dr.

Likewise b at j=s+2 gives

    ||b(t)||_(s+2)
    ≤∫₀ᵗ [6||a(r)||_(s+4)+2C_(s+2)||a(r)||_(s+3)²]
                    exp[C_(s+2)∫ᵣᵗ M_(s+3)(q)dq]dr.

The forcing contains no hidden ν inverse. Existence of the linear tangent equations follows by standard Galerkin/transport energy on the known v prefix; the displayed bounds give their regularity on the full finite interval. The constants above use Δ bound ≤3 times two-extra-derivative Sobolev norm, as in bca9002.

## 2. Exact order-three residual and quantitative remainder

Set w_ν=v+νa+(ν²/2)b, so w_ν(0)=u0 and div w_ν=0. Completely expand the quadratic transport and linear viscosity:

    R_ν = (w_ν)_t+B(w_ν,w_ν)−νΔw_ν
        =(ν³/2)[B(a,b)+B(b,a)−Δb]+(ν⁴/4)B(b,b).

This identity is exact, with no Taylor truncation of the NS nonlinearity. All terms up to degree two vanish by the two actual tangent equations. In H^s define nonnegative numbers depending only on the already computed tangent histories,

    C3(t)=[||B(a,b)+B(b,a)||_s+||Δb||_s]/2,
    C4(t)=||B(b,b)||_s/4.

They are finite on [0,T], by the estimates in Section 1. For the actual difference e=u_ν−w_ν, zero initial data,

    e_t+B(u_ν,e)+B(e,w_ν)−νΔe=−R_ν.

The same solenoidal transport cancellation and commutator estimates yield the norm comparison

    (||e||_s)' ≤ L_s(t)||e||_s +ν³[C3(t)+ν0 C4(t)],
    L_s(t)=C_s[ sup_(0≤μ≤ν0)||u_μ(t)||_s
                    +||v(t)||_(s+1)+ν0||a(t)||_(s+1)+(ν0²/2)||b(t)||_(s+1)].

The first supremum is bounded by the previous Euler bootstrap, so it may be replaced by that explicit bound. Thus

    ||u_ν(t)−v(t)−νa(t)−ν²b(t)/2||_s ≤ν³ E_s(t),              (1)
    E_s(t)=∫₀ᵗ exp[∫ᵣᵗ L_s(q)dq] [C3(r)+ν0 C4(r)] dr.

All constants finite on the stated smooth Euler horizon, but can grow with T and derivatives of the actual v. No claim beyond the given interval. The pressure representative p_ν=ΣR_iR_j(u_i u_j) also satisfies

    p_ν=p_E+νp_a+ν²p_b/2+O_(H^s)(ν³)

uniformly, by (1), the H^s product bound and exact polynomial expansion. In particular pressure Hessian converges with the corresponding expansion in H^(s−2) and uniformly in space for s≥4.

### Genuine twice right differentiability, not just formal coefficients

One can repeat the tangent argument at each 0≤ν≤ν0. Let A_ν solve

    (A_ν)_t+B(u_ν,A_ν)+B(A_ν,u_ν)−νΔA_ν=Δu_ν,
    A_ν(0)=0.

The uniform H^(s+6) solution bound gives uniform H^(s+4) tangent bounds by the same transport proof; νΔA_ν contributes nonnegative dissipative energy and is not divided by ν. For μ=ν+h≥0, q_h=(u_μ−u_ν)/h, the exact difference equation is

    (q_h)_t+B(u_μ,q_h)+B(q_h,u_ν)−νΔq_h=Δu_μ.

The uniform H^(s+6) solutions give ||q_h||_(s+4)=O(1) from this equation. Subtract the A_ν equation with the leading u_μ transport and obtain forcing Δ(u_μ−u_ν)−B(u_μ−u_ν,A_ν), which is O(h) in H^(s+2). Thus q_h−A_ν=O(h) in H^(s+2): A_ν is the actual first viscosity derivative in this lower norm. The difference A_μ−A_ν itself has H^(s+2) norm O(h): its forcing consists of Δ(u_μ−u_ν), the two coefficient differences, and hΔA_μ, all controlled by the preceding bounds.

For d_h=(A_μ−A_ν)/h the exact equation is

    (d_h)_t+B(u_μ,d_h)+B(d_h,u_μ)−νΔd_h
      =Δq_h+ΔA_μ−B(q_h,A_ν)−B(A_ν,q_h).

All RHS terms converge with O(h) in H^s to 2ΔA_ν−2B(A_ν,A_ν) by the preceding H^(s+2) bounds. The coefficient error u_μ−u_ν=O(h) likewise has adequate higher norm. Consequently d_h converges in H^s to the solution of the second tangent equation at ν, with the same νΔ dissipation. At ν=0 take right increments. This proves genuine first and second viscosity derivatives at 0+, agreeing with a,b above. Statement (1) is the independent stronger remainder estimate; no third derivative of the actual solution need be assumed.

## 3. Exact signed physical observable derivatives

For any raw observable f_ν, write f_j=∂ν^j f|_(0+), j=0,1,2. A subscript is a viscosity derivative, never a time derivative. For any of the linear spatial operators D=I, curl, −Δ, ∇Δ, applied respectively to U=||u||²,Z=||ω||²,A=||−Δu||²,B3=||∇Δu||²,

    f0=||Dv||²,
    f1=2⟨Dv,Da⟩,
    f2=2||Da||²+2⟨Dv,Db⟩.

These are signed, not separate positive energy budgets. In particular the exact physical energy identity gives

    ∂t U0=0, ∂t U1=−2Z0, ∂t U2=−4Z1,
    U1(t)=−2∫₀ᵗ Z0, U2(t)=−4∫₀ᵗ Z1.

Define T(f,g,h)=∫ curl(f)·S(g)curl(h), S(g)=(∇g+∇gᵀ)/2. The physical enstrophy source P=T(u,u,u) has

    P1=T(a,v,v)+T(v,a,v)+T(v,v,a),
    P2=T(b,v,v)+T(v,b,v)+T(v,v,b)
       +2[T(a,a,v)+T(a,v,a)+T(v,a,a)].

Thus Y=P−νA has Y0=P0^(ens), Y1=P1−A0, Y2=P2−2A1, and ∂t Z_j=2Y_j. Analogous exact derivatives of GA=⟨N(u),L²u⟩ are obtained by using its full projected trilinear form, without freezing the pressure projection or Fourier modes. For the pressure sources directly expand the actual pressure Hessian and vorticity:
    G_p=−ω·H(p)ω,
    (G_p)_1=−[2ω_a·H(p_E)ω_v+ω_v·H(p_a)ω_v],
    (G_p)_2=−[2ω_b·H(p_E)ω_v+2ω_a·H(p_E)ω_a
               +4ω_a·H(p_a)ω_v+ω_v·H(p_b)ω_v].

Division by Z is differentiated exactly below; G_p is not necessarily of fixed sign.

For any quotient f=g/h on h0>0 use f0=g0/h0, f1=(g1−h1 f0)/h0, f2=(g2−2h1 f1−h2 f0)/h0. For products use ordinary Leibniz, including the factor 2 between the first derivatives for order two. Thus physical ratios c,m,Q=A/Z^(5/3), H_norm=Y/(2Z²) have exact signed viscosity jets. K_inst=UA/Z² as above. Running-record K_rec=UA/M² has first-order continuity of M in uniform norm but may fail to be twice differentiable at changing maximizing times; do not silently use instantaneous Z jets in a record mask. J_+'=Y_+²/Z³ is differentiable at Y=0 but need not have smooth second derivative across a moving sign contact; use a definite-sign sector or exact one-sided calculation. α likewise requires Y≠0 and sufficient time regularity.

### Regulated raw density covariance K (not spectral K_inst)

Fix the same ε>0 across viscosities. Define ρ=|ω|²/Z, ℓ=log(1+ρ/ε), entropy B=∫ρℓ, j=ω·Sω/Z, p_e=P/Z, h=j−p_e ρ, C_p=∫ℓh, D_b=∫ℓ d with d=|∇ω|²/Z, I_F=∫|∇ρ|²/(ρ+ε). Then physical K=C_p+ν L_d, L_d=mB+D_b+I_F/2.

Use the squared-norm identities pointwise for |ω|² and |∇ω|², and the quotient formula for ρ,d,j,p_e; the cubic numerator j uses the three-slot derivatives as in P before integration. Actual jets satisfy

    ℓ1=ρ1/(ρ0+ε),
    ℓ2=ρ2/(ρ0+ε)−ρ1²/(ρ0+ε)²,
    B1=∫(ρ1ℓ0+ρ0ℓ1),
    B2=∫(ρ2ℓ0+2ρ1ℓ1+ρ0ℓ2),
    h1=j1−p_(e,1)ρ0−p_(e,0)ρ1,
    h2=j2−p_(e,2)ρ0−2p_(e,1)ρ1−p_(e,0)ρ2,
    (C_p)1=∫(ℓ1 h0+ℓ0 h1),
    (C_p)2=∫(ℓ2 h0+2ℓ1 h1+ℓ0 h2),
    (D_b)1=∫(ℓ1 d0+ℓ0 d1),
    (I_F)1=∫[2∇ρ0·∇ρ1/(ρ0+ε)−|∇ρ0|²ρ1/(ρ0+ε)²],
    (L_d)1=m1 B0+m0 B1+(D_b)1+(I_F)1/2,
    K0=(C_p)0, K1=(C_p)1+(L_d)0, K2=(C_p)2+2(L_d)1.

The weighted actual pressure F=∫ℓ G_p/Z has order-two derivatives from the displayed G_p jets, quotient and product, with whole Hessian in each term. Since ε fixed>0, ρ∈L¹∩L∞ and ∇ρ∈L², the uniform H^s bound with s≥4, Z_E positive compact-prefix minimum, and product/Lipschitz estimates justify these compositions and integrals. Differentiable raw observables listed here have uniform O(ν³) Taylor remainder by (1) and the elementary rational/composition Taylor estimates on their bounded domain (with the stated regulator and denominator floors); do not infer this for degenerate sign/record masks. The positive compact-prefix entropy floor B_E follows as in bca9002 and is not a terminal assumption.

The finite viscosity response variables X=K/(νcB), χ=Y/(ν c Z), z=F/(2ν²c²B) must still be compared through νX,νχ,ν²z, not through an undefined ν=0 normalization. Those rescaled physical functions inherit the quotient jets under the stated denominator floors. No assumption of cancellation of large terms in the original I_b ledger.

## 4. Quantified prediction of a simple physical sign reversal

Let an actual physical event f(t,ν) have known finite-horizon expansion f0(t)+νf1(t)+ν²f2(t)/2+O(ν³), uniformly on a neighbourhood of t0, including uniform convergence of ∂t f. Examples are signed Y, pressure source F, or a full smooth physical derivative with enough higher Sobolev regularity; use material particle dynamics too if the event follows a material location. Assume f0(t0)=0, f0′(t0)≠0, and a compact subinterval about t0 where its time derivative has absolute value ≥m>0 and fixed sign. For ν small, actual ∂t f has same sign and magnitude ≥m/2, and endpoints keep opposite signs: a unique actual simple root exists there. If f0 has C³, f1 C² and f2 C¹ near t0, direct Taylor expansion yields

    t1=− f1(t0)/f0′(t0),
    t2=−[f2(t0)+2 f1′(t0)t1+f0″(t0)t1²]/f0′(t0),
    t_app=t0+ν t1+ν² t2/2.

A bound |f(t_app,ν)|≤C_event ν³ follows from the uniform expansion remainder and bounded displayed time derivatives, with C_event computed from these data and the explicit t1,t2. Mean value then gives

    |t_root(ν)−t_app|≤(2 C_event/m)ν³.

This is conditional on a true simple crossing of the actual physical observable, not an assumed universal preokret. If f0′=0, an event may disappear or bifurcate and the displayed formulas cannot be used. The estimate does not by itself certify an event unless the needed field/error and derivatives are validated on that neighbourhood.

## 5. H² comparison and the correct short-time scale

The physical H² norm difference obeys
    ||u_ν−v||_H² = ν||a+(ν/2)b||_H²+O(ν³),
by reverse triangle and (1). When a(t)≠0 at a fixed time, this gives
    ν||a||_H² +ν²⟨a,b⟩_H²/(2||a||_H²)+O(ν³);
when a=0, the norm leading term is ν²||b||_H²/2. Squared norm equals ν²||a||²+ν³⟨a,b⟩+O(ν⁴) uniformly on the fixed prefix. No sign assumed for the correction. With the smoothness above, a_t(0)=Δu0 and b_t(0)=0, b_tt(0)=2Δ²u0. Hence a(t)=tΔu0+O(t²), b(t)=t²Δ²u0+O(t³) in H² with sufficient additional smooth derivatives.

A direct small-time bound also follows without relying on fixed-T Taylor remainder: at higher H^4 norm use the finite Euler comparison to bound w=u_ν−v by O(νt) on a small common smooth time interval. Subtract νΔu0 from the error derivative equation; ||w_t−νΔu0||_H²=O(νt) by that higher norm comparison, Lipschitz-in-time Δv and ν≤ν0. Thus

    u_ν(t)−v(t)=νt Δu0+O_(H²)(νt²)

uniformly for sufficiently small t and ν bounded by ν0. If Δu0≠0 this identifies the actual leading difference. The heuristic small parameter νt is thus multiplied by physical derivative scales; over longer times the actual a,b and exponential transport factor E_s govern validity. No universal breakdown at t≈1/ν: the relevant bound is νB_T (and ν²,ν³ jet corrections) relative to the actual solution and observable, and T must lie inside a known smooth Euler interval.

**GLOBAL REGULARITY — OPEN.** Exact same-data inviscid viscosity variations are useful for controlled finite-time predictions, not a way to infer smooth Euler or NS beyond the proven interval. No new dissipation budget is introduced.