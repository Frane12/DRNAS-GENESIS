# Physical pressure-potential difference: one pressure, four real currents, finite memory in A

Continuation of 3aff9234 and Frane's physical proposal: pressure difference as a potential difference, flow as the associated current. Full unforced incompressible R³ NS at constant density (unit density conventions), one actual trajectory. This is a physical reformulation and a quantitative potential/flux constraint, NOT a new independently stored potential energy. Global regularity OPEN; ¾D₃ untouched.

## 1. Exact gauge-invariant potential drop from the actual Poisson source

Write L=−Δ, q=tr((∇u)²)=|S|²−|ω|²/2, p=L^(-1)q with canonical decay, and G(x)=1/(4π|x|). For any two points x,y, d=|x−y|,

    p(x)−p(y)=∫ [G(x−z)−G(y−z)] q(z) dz.

The difference kernel, unlike either individual G at infinity, is in L². Exactly with unitary Fourier transform,

    ||G(x−·)−G(y−·)||₂²=d/(4π).                  (V1)

Indeed the Fourier norm is d/π² times ∫₀∞(1−sin(s)/s)/s² ds. Writing sin(s)/s=∫₀¹ cos(ts)dt and integrating the standard elementary integral ∫₀∞(1−cos(ts))/s² ds=πt/2 (e.g. exponential damping followed by monotone limit) gives π/4. Thus

    |p(x)−p(y)| ≤ √(d/(4π)) ||q||₂
                 = √(3d/(8π)) ||H^o||₂,          (V2)

where H^o=(∇²p)^o, ||H^o||₂²=(2/3)||q||₂² by the exact compatible projection from 23056923. The first constant is sharp for unconstrained L² sources; the actual q is further constrained by the real velocity. A finite separation and pressure drop therefore require actual Hessian-compatible source amplitude:

    ||H^o||₂²/X ≥ 8π |p(x)−p(y)|²/(3 X d)
    (d>0, X=||ω||₂²).                              (V3)

This is the SAME pressure credit in the previous signed pressure/geometric balance, not an extra energy price. It does not fix a universal sign of pressure work.

If d≤B/2, the contribution of sources with |z−x|≥B is bounded by the true kernel difference, mean value and ||q||₁≤X:

    |Δp_far|≤d X/(4π(B−d)²)≤d X/(πB²).            (V4)

This bounds direct distant pressure potential difference, not distant fluid's past effect on the actual local geometry. In A, d≤Cℓ_i, B=Λℓ_i with ℓ_i=ν²/R_i and X≤4R_i gives O(Λ^(-2)R_i²/ν²) for fixed C, Λ≥2C. The actual near potential contrast is therefore the relevant local quantity at the natural length scale.

## 2. Flow times potential drop: exact pressure power in the real zones

At a fixed time, choose real disjoint regions or smooth partition of unity χ_i (four active/material zones as in D9), with suitable finite interface integrals/compactly supported gradients. With characteristic regions interpret boundary terms by the usual smooth approximation or Gauss formula. Define the signed current density

    f_i=u·∇χ_i,    ∫f_i=0,    Σ_i f_i=0.

The integrals vanish by incompressibility and the indicated boundary assumptions. The actual pressure power on that region is

    W_i=−∫χ_i u·∇p=∫p f_i.

For a sharp region χ=1_Ω, f=−u·n times the surface measure. For a fixed spatial control volume the sign describes inward/outward flow. For a material region moving with u, this is the pressure TRACTION power on its moving boundary, not a claim of mass crossing that material boundary. Put Q_i=∫(f_i)_+=∫(f_i)_−, and let p_in,i and p_out,i be the corresponding averages weighted by the two current measures (only define them when Q_i>0). Then exactly

    W_i=Q_i (p_in,i−p_out,i),    Σ_i W_i=0.         (V5)

The current Q_i and potential difference are independently time-dependent OBSERVATIONS of the same fluid, not adjustable circuit elements. No nonzero pressure difference with zero current generates work through this channel.

If π_i is any coupling of the actual positive and negative current measures of total mass Q_i, then W_i=∫[p(x)−p(y)]dπ_i(x,y). V2 yields

    |W_i| ≤ ||q||₂/√(4π) ∫√|x−y| dπ_i(x,y).      (V6)

One may minimize over couplings; this is a geometric bound, not an identification of an arbitrary optimal coupling with physical particle trajectories. The exact signed W_i remains the observable.

More precisely, if f_i have finite first moments, their zero mass makes Φ_i=G*f_i an L² potential test. From V1 or the identity for squared distances in a Hilbert space, the exact multi-zone Gram is

    W_i=⟨q,Φ_i⟩,
    G_ij=⟨Φ_i,Φ_j⟩
         =−1/(8π)∫∫ |x−y| f_i(x) f_j(y) dxdy,
    |Σ_i c_i W_i|²≤||q||₂² (Σ_ij c_i G_ij c_j).    (V7)

The Gram is positive semidefinite, with the all-ones vector in its kernel since Σ_i Φ_i=0. The sign-changing cross terms cannot be dropped. This provides a single constrained pressure-potential network across all four zones; there are not four independent pressure reservoirs. No pseudoinverse bound is needed. When f is a finite signed measure on a smooth interface, the same result holds under the stated integrability by applying the difference kernel or smoothing.

The same current/voltage algebra applies to the actual p3 work J₃=−⟨|u|u,∇p⟩=∫p div(|u|u), with f=div(|u|u). There is no need to identify this different current with boundary mass flux. For V7 require its actual finite first moment or use compact cutoff tests with the missing tails retained.

## 3. Material potential renewal from the actual full 3DNS

Now take two actual material labels x(t),y(t), moving under the same u. Their gauge-invariant voltage is Δp(t)=p(y(t),t)−p(x(t),t). The full pressure source evolves by

    D_t q=−2tr(A³)−2S:H+2ν tr(A ΔA),
    A=∇u, H=∇²p. 

Differentiating the same Newtonian pair kernel and integrating the q transport by parts using div u=0 gives

    (Δp)' = ∫ [G(y−z)−G(x−z)] D_t q(z) dz
       + ∫ [(u(y)−u(z))·∇G(y−z)
                    −(u(x)−u(z))·∇G(x−z)] q(z) dz. (V8)

All fields at the same actual time, true pressure, true particle paths. The velocity differences explicitly remove a common rigid translation. No forcing or independently configured voltage. The near kernel integrals are legitimate on smooth prefixes (G has 1/r singularity and ∇G 1/r², with the increment additionally vanishing near its receiver); the far integrals follow by decay or suitable cutoffs. The pressure trace in S:H is retained as in the actual equation (S is tracefree, but q's other terms remain unchanged).

Equivalent tangent form by q_t=2div(A u_t) from P7:

    p_t=2G*div(A u_t),
    (Δp)'=p_t(y)−p_t(x)+u(y)·∇p(y)−u(x)·∇p(x).  (V9)

This is precisely where renewal may occur through the already existing material history; it is not an arbitrary time derivative of an independently set voltage.

A further natural physical potential for *fixed* control-volume kinetic energy flux is the Bernoulli pressure B=p+|u|²/2. The exact local kinetic balance is

    ∂t e+div[(e+p)u−ν∇e]=−ν|∇u|², e=|u|²/2.

Here the advective-plus-pressure boundary flux is Q times the corresponding flux-weighted Bernoulli contrast, with the true viscous flux and loss still present. On material trajectories D_t e=−u·∇p+νu·Δu, so

    D_t B=p_t+ν u·Δu,
    (B(y(t))−B(x(t)))'
       =p_t(y)−p_t(x)+ν[u·Δu(y)−u·Δu(x)].          (V10)

The convective pressure work cancels in the first identity; the viscous term is locally SIGNED (u·Δu=Δe−|∇u|²), not a new uniformly negative particle energy. Thus the relevant potential difference is not a conserved extra store. It is an actual response requiring regeneration of the same pressure and kinetic geometry.

For material volumes transported by u, normalized densities ρ_i with mass one satisfy D_tρ_i=0. Their averaged pressure drop ∫p(ρ_i−ρ_j) has derivative ∫(ρ_i−ρ_j)D_t p. For dynamic active-region membership or current weights instead of fixed transported labels, D_tρ_i terms must be included; V8 does not authorize resetting labels or treating current measures as materially frozen.

## 4. Uniform finite old memory of the potential itself in A

With q∈L¹∩L² and canonical p, split G at a radius b:

    ||p||∞≤√(b/(4π))||q||₂+X/(4π b).

Choose b=(X/||q||₂)^(2/3), with the trivial zero-source case separate. The R³ Sobolev estimate ||q||₂≤C_S^(3/2)X K^(3/4) used earlier gives

    ||p||∞≤C_p C_S X √K,
    C_p=1/√(4π)+1/(4π).                            (V11)

On A records the genuine past estimate gives X≤4R_i and K≤κ_M R_i²/ν⁴, so ||p||∞≤P_M R_i²/ν², P_M=4C_p C_S√κ_M. Bernoulli B has the same upper scale since the actual Agmon bound gives ||u||∞≤U_M R_i/ν. Fix any receiver time r in I_k and any two material labels observed at r; follow those SAME labels to the earlier source time s∈I_(k−m). Normalize potential drop by the current scale ν²/R_k². Then by the exact fundamental theorem applied to V8 or V10,

    (ν²/R_k²)Δp(r)
      = (ν²/R_k²)Δp(s)
            +(ν²/R_k²)∫_s^r (Δp)'(z)dz,
    |(ν²/R_k²)Δp(s)|≤2P_M 4^(-m).                  (V12)

No bound on material pair separation at s is needed. At successive record endpoints the earlier normalized voltage term is exactly multiplied by 1/4; the remainder is the actual signed renewal integral. The same holds for B with its corresponding constant. This gives finite temporal memory of the normalized potential difference alongside the already proved 64^(-m) old quadratic geometry response and Λ^(-3) far Hessian bounds. It also retains actual material migration and returning growth.

V12 does NOT assert the instantaneous pressure drop is monotone, nor does it bound the normalized renewal integral below any necessary singularity threshold. If the receiver labels are chosen anew in later records, each pair is still followed along its actual past; no endpoint difference may be identified across different labels without accounting for reassignment.

## 5. Physical limitation: potential difference alone is not a new finite reserve

The exact NS invariance u_λ(x,t)=λu(λx,λ²t), p_λ=λ²p(λx,λ²t) at the same ν sends a material/geometric control region to one scaled by λ^(-1). Kinetic energy scales λ^(-1), pressure drop λ², boundary current Q λ^(-1), instantaneous power λ, and time-integrated mechanical work over the corresponding scaled evolution λ^(-1). Thus a family of legal full evolutions can have arbitrarily large pressure-potential drop as total kinetic energy decreases. This is a scaling check of the physical equation, NOT evidence that a single trajectory performs repeated singular rescalings. It rules out a universal amplitude upper based solely on a supposed separate pressure potential energy.

The remaining physical proof obligation is more specific: exclude indefinite regeneration of the joint normalized flux-weighted potential differences (with actual changing signed current measures) and deformation response on one trajectory. V7 constrains all four pressure works simultaneously, V8–V12 retain their true source and material histories, and V3 links to the same previous Hessian credit and negative geometry square. They do not yet bound the entire available signed compensation below U9/D11. No pressure voltage or current may be counted as a new independent reserve.

DOKAZANO: V1–V12 in scope, including exact pressure-drop norm, signed pressure-current identity, constrained four-zone Gram, full particle renewal and finite old potential memory in A. OPEN: the independent time-cumulative upper of the coupled signed compensation. Global regularity OPEN, ¾D₃ untouched.
