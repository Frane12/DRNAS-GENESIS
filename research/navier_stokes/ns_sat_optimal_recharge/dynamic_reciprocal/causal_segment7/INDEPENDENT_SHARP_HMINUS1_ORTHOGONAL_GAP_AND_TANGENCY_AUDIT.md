# Independent sharp H^-1 orthogonal gap, response projection, and temporal equality audit

27 Dec 2026. **DOKAZANO**: sharp algebraic response threshold under actual covariance, exact joint Gram/covariance minimization and strict endpoints, exact orthogonal gap with shell meaning, and a full temporal residual equation. Exact nonzero adverse covariance equality is excluded for compactly supported smooth vorticity by the standard elliptic-system unique continuation theorem. **OTVORENO**: uniform near-equality exclusion, all decaying data, full dynamic source and global regularity. No fresh J_E/A or reserved ¾D3 is spent.

Notation from INDEPENDENT_HMINUS1_FOURIER_SHELL_COVARIANCE_AUDIT.md. Actual log-energy clock s, raw U,Z,A, p=P/Z, c=Z/U, K=UA/Z²≥1, χ=UY/(ν Z²), ζ=d0 V, d0=U²/(2ν² Z³), r=UZ/ν⁴, L=−Δ. Physical state centered stretching w=q−p_mω, q=Sω, p_m=C/U, C=⟨L^-1ω,q⟩, C_v=C−pU, δ=C_v/(νZ), Ctilde=C/(νZ)=K+χ+δ. H=∇L^-1w, G=∇L^-1ω, G1=(L−c)G, η=cd0||H||². Exact H⊥G, ⟨H,G1⟩=−β Z, β=C_v/U=νcδ, ||G1||²=(K−1)Z²/U. In particular δ²≤2(K−1)η. Use nonzero classical preterminal prefixes only.

## 1. Sharp improved scalar threshold

The actual response in the r³ weighted H^-1 equation is proportional to

    R_H=(4+K+δ) η + ζ + δ²/2.

Write k=K−1≥0, k0=K+4=k+5. Without the covariance constraint δ²≤2kη the minimum over δ is at δ=−η, giving nonnegative response whenever η≤2k0. With covariance, for fixed η the minimum is attained at

    δ_min=−min(η,sqrt(2kη)).

If k>0 and η≤2k, then R_H,min=k0η+ζ−η²/2≥5η+ζ≥0. If η≥2k, the exact minimum is

    R_H,min=η[(2K+3)−sqrt(2(K−1)η)]+ζ.

Thus for every ζ≥0,

    η ≤ (2K+3)²/[2(K−1)]    ⇒ R_H≥0,

a sharp algebraic threshold when ζ=0 (subject to relaxed covariance only). Compared to the unconstrained 2(K+4), its exact improvement is 25/[2(K−1)]. Formal K=1 forces δ=0 and response nonnegative for all η; on actual nonzero L² R³ field K>1 since equality in spectral moment Cauchy would support û on a frequency sphere of zero Lebesgue measure. No singular ratio at K=1 needed. For positive ζ the exact response formula may give a strictly higher boundary; the displayed threshold is uniform in ζ≥0.

## 2. Joint Gram and covariance feasibility as an exact projection

The genuine Gram upper bound supplied by q=div(u⊗ω) is

    η+Ctilde²/2 ≤ L_g,    L_g=C_H sqrt(Kr), C_H=C_u/2,

or any sharper valid actual upper bound in place of L_g. Write π_m=K+χ, a real scalar (do NOT assume χ or π_m positive), so Ctilde=π_m+δ. For fixed 0≤η≤L_g, feasible δ lies in exact intersection

    [−sqrt(2kη),sqrt(2kη)]
       intersect [−π_m−sqrt(2(L_g−η)),−π_m+sqrt(2(L_g−η))].

If empty the scalar state is infeasible. Otherwise the response is a convex quadratic in δ, minimized by clamping −η to this closed interval. This is the exact scalar relaxation, not a reconstruction of actual phases that attain it.

Equivalently if R_H<0, necessarily d=−δ>k0, and

    η>f1(d)=(d²/2+ζ)/(d−k0),
    η≥f2(d)=d²/(2k),
    L_g≥η+(π_m−d)²/2.

For k>0 define F(d)=max{f1(d),f2(d)}+(π_m−d)²/2. Then L_g≥inf_(d>k0)F(d) is necessary. A strict L_g>min F suffices for feasibility of negative response in this relaxed scalar model (choose η satisfying both bounds and Gram). At the equality endpoint L_g=min F, negative response is feasible only when a minimizer has f2>f1 strictly, so η=f2 is allowed. If f1≥f2 at minimizer, η>f1 prevents negative response at that endpoint. This strictness distinction is essential and does not show physical NS attainability.

The unique switch d_cross≥k0+k=2K+3 satisfies

    d_cross²(d_cross−(2K+3))=2kζ.

Indeed f1=f2 exactly yields this equation, strictly increasing on d≥2K+3; for ζ=0 the root is 2K+3. Before switch f1 dominates and after it f2 dominates. Put y=d−k0>0 on the first branch. The first-branch objective is

    y/2+k0+(k0²/2+ζ)/y + (y+k0−π_m)²/2,

strictly convex, tends infinity at y↓0, with unique positive stationary root

    2y³+2(k0−π_m+1/2)y²−(k0²+2ζ)=0.

Clamp this root to y≤d_cross−k0. On the second branch the unique unconstrained minimum is d=π_m k/K, clamp to d≥d_cross. Taking the minimum of these two branch minima gives the global threshold exactly. The max of the two convex branches plus the strictly convex square yields a unique minimizer; no sign assumption on π_m. This is an exact optimization of necessary scalar constraints only, not a proof of source compatibility of an NS solution.

## 3. Exact orthogonal projection gap and shell meaning

Let

    d_e=⟨H,G1⟩/||G1||²=−β U/[(K−1)Z]=−νδ/(K−1),
    H_res=H−d_e G1.

Then H_res⊥G and H_res⊥G1. Orthogonal projection gives the exact normalized gap

    η_res=cd0||H_res||²=η−δ²/[2(K−1)]≥0.

The joint Gram constraint can equivalently be written

    L_g≥η_res+δ²/(2k)+(π_m+δ)²/2
       =η_res+(K/(2k))(δ+k π_m/K)²+π_m²/(2K).

This shows both constraints are on one common state, not independent samples. Equality δ²=2kη means H_res=0. In Fourier,

    H_res=∇L^-1 r_q,    r_q=w−d_e(L−c)ω
      =q−b_e ω−d_e Lω,   b_e=p_m−d_e c.

Indeed G1=∇L^-1(L−c)ω. Thus closeness to covariance equality has precise homogeneous H^-1 content:

    cd0 ||L^-1/2 r_q||²=η_res.

For any shell with |k|²≤M c (M>0),

    d0 ||P_shell r_q||² ≤ M η_res.

One also obtains the shellwise weighted root estimate for stretching relative to the affine multiplier b_e+d_e|k|² by the Hilbert triangle inequality in the same shell; the error is the stated residual, not an independent fitted spectral mean. Near equality does NOT control the whole L² or higher derivatives of r_q without additional high-frequency moment information. If only η_res/η→0, the smallness is relative, not even absolute. In particular one cannot infer estimates on Lr_q or a global uniform high-frequency residual from this gap. All coefficients are determined by the actual fluid.

## 4. Exact equality obstruction on compact support and temporal tangent condition

In the adverse case δ<0, d_e>0. If η_res=0 on an actual nonzero field then r_q=0, so

    Sω=q=b_e ω+d_e Lω,
    −d_e Δω+(b_e I−S)ω=0.

If the actual smooth vorticity at that time is compactly supported (e.g. compactly supported smooth solenoidal initial velocity), this elliptic system with common principal Laplacian and smooth bounded matrix potential forces ω=0. Use the standard unique continuation theorem for elliptic differential inequalities, including vector systems: N. Aronszajn, *A unique continuation theorem for solutions of elliptic partial differential equations or inequalities of second order*, J. Math. Pures Appl. 36 (1957), 235–249, specifically the systems extension on p.248 (primary scanned paper: https://sites.math.washington.edu/~blwilson/Nodal/Aronszajn.pdf#page=8). Indeed |Δ ω_i|²≤C Σ_j|ω_j|², and compact support gives an open zero set. Thus exact adverse equality is impossible for this compact class. This excludes neither approximate equality nor arbitrary rapidly decaying but noncompact fields. In particular it may remove a relaxed scalar feasibility endpoint where f2 is active, but yields no uniform numerical gap across compact initial configurations.

For the full temporal compatibility use the actual F tensor from previous audits, so

    (D_t−νΔ)q=−div F,   (D_t−νΔ)ω=q,   D_t=∂t+u·∇,
    (D_t−νΔ)Lω=Lq+[u·∇,L]ω.

The coefficients d_e,b_e are time-dependent actual scalars; on compact smooth nonzero prefixes K>1 and the expressions are locally regular. Keeping the time derivatives,

    (D_t−νΔ)r_q
      =−div F−b_e q−d_e Lq−b_e′ω−d_e′Lω−d_e[u·∇,L]ω.

If exact equality persists on an interval, the necessary full-field condition is

    −div F−(b_e²+b_e′)ω−(2b_e d_e+d_e′)Lω
       −d_e² L²ω−d_e[u·∇,L]ω =0.

This is not imposed by matching global scalar moments; it involves actual pressure, phases, transport and all frequencies. Its persistence or failure for general noncompact flows has not been settled.

## 5. Stronger exact physical H^-1 gap law without coefficient derivative losses

The same residual equation can instead be written fully as

    (D_t−νΔ)r_q+b_e r_q+d_e Lr_q
      =−div F−(b_e²+b_e′)ω−(2b_e d_e+d_e′)Lω
         −d_e²L²ω−d_e[u·∇,L]ω.

At every state the exact orthogonal projection gives both ⟨L^-1 r_q,ω⟩=0 and ⟨r_q,ω⟩=0 (the second follows H_res⊥G1 and H_res⊥G). Thus when paired with L^-1 r_q the two coefficient-derivative terms cancel exactly, not by neglecting their size. As in the previous H^-1 material calculation, transport contributes ⟨H_res S,H_res⟩. Further,

    [u·∇,L]ω=div(2 ∇ω S),

using divu=0, as follows also by reversing the previously checked identity [L,u·∇]z=−div(2∇z S). Integration by parts then gives the actual gap equation

    E_res′/2+b_e E_res+(ν+d_e)||r_q||²
      =⟨H_res S,H_res⟩
         +⟨H_res, F+2d_e ∇ω S−d_e²∇Lω⟩,
    E_res=||H_res||².

The common tensor may be projected row-gradient-wise orthogonally to both G and G1 before this pairing. On adverse δ<0 the residual diffusion ν+d_e is positive. Nevertheless b_e has no fixed sign, and the shared driving tensor includes actual high ∇Lω and pressure; neither a uniform estimate of it nor a dynamic gap lower bound follows. Smooth prefix regularity suffices for the identities; no terminal C4 bound, no free use of an extra viscosity budget. Merely small H^-1 gap cannot justify replacing the higher terms by zero. The potential new response should be studied with its full coupled source, not claimed as a universal barrier.

The high term in this paired law is exactly −d_e²⟨r_q,Lω⟩, so its estimation at this differential level needs only B3=||Lω||² (third spatial derivatives of velocity), not an L² bound on ∇Lω. For adverse d_e>0, ordinary Young against one half of the same positive residual diffusion gives the exact valid upper bound

    |d_e²⟨r_q,Lω⟩| ≤ (ν+d_e)||r_q||²/2
                     + d_e⁴ B3/[2(ν+d_e)].

The cost d_e⁴ B3/[2(ν+d_e)] remains explicit and is not paid by the protected ¾D3; no uniform bound of this weighted cost proved. The common tensor formulation retains possible cancellation before such a Young estimate.

At an exact equality state E_res=0, r_q and H_res vanish and E_res′=0. Differentiating twice on a genuinely smooth prefix yields E_res″=2||∇L^-1 r_q,t||² at that state. Moreover differentiating H_res⊥G,G1 shows H_res,t is orthogonal to both when H_res=0. The coefficient-derivative forcing terms along ω,Lω lie in this projected-away gradient span, while material transport of identically zero instantaneous r_q also vanishes. Thus if the full tangent forcing projected in H^-1 off G,G1 is nonzero at equality, then E_res″>0 and the equality is not locally persistent. This is conditional on the actual projected forcing; a uniform lower bound or guaranteed nonzero forcing has not been proved. A near-equality estimate cannot assume that conclusion or control the higher derivative terms by its H^-1 gap alone.

**GLOBAL REGULARITY — OPEN.** Exact relaxed threshold and compact-support equality exclusion do not resolve near-equality dynamic compatibility or the remaining cumulative signed source. J_E/A and ¾D3 preserved.
