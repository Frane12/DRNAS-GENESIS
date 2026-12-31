# DRNAS — CORE audit prijenosa kinetičke međuzonske razmjene na visoki potpisani rad
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up ONLY to [MID-ZONES-HARDY](MIDDLE_CORE_ALL_MATERIAL_ZONES_HARDY_HEAT_LEDGER.md). The naive direct transfer from a finite (even identically zero) ordinary kinetic interface flux to a suppression of high-band growth is false on legal full R³ Navier–Stokes histories. We construct an actual local smooth solution with this property, not merely a scalar or periodic model, then retain the missing high adjoint and interface terms and identify a precise sufficient global transfer condition. Protected ¾D₃ untouched. No numerical claim.

## 1. Construct legal R³ data with strictly positive initial enstrophy growth
First use only as a periodic seed the explicit divergence-free trigonometric field
    U=(A sin y,0, cos x−b cos(x+y)), A=2, b=1/2.
Mean zero, independent of z, all three components/coordinates allowed; it is a subfamily of the full 3D equations. The seed is NOT itself proposed as finite-energy R³ input. Let w=U_3. Its periodic nonlinear enstrophy production (spatial mean convention) is
    P(U)=−〈w_y (A cos y) w_x〉=Ab/4=1/4>0.
Indeed w_x=−sin x+b sin(x+y), w_y=b sin(x+y); the only nonzero average is 〈cos y sin x sin(x+y)〉=1/4. The transport of |∇w|² integrates to zero; the in-plane shear's convective derivative is zero. This also follows from P=〈ω,Sω〉. The periodic ||ΔU||₂² mean is A²/2+1/2+2b²=3. For ν=.004 the seed has Z′=.238, but the next construction works for any fixed ν>0.

Since U is a mean-zero finite Fourier series with div U=0, take its bounded smooth periodic vector potential A_vec with Fourier coefficients i k×Uhat(k)/|k|² on nonzero modes. Then curl A_vec=U. Fix any nonzero nonnegative η∈C_c^∞(R³), and set V_R=curl[η(x/R) A_vec(x)]. These are **exactly** divergence-free and compactly supported, and
    V_R=η(x/R) U + R^(-1) (∇η)(x/R)×A_vec.
For large R, first derivatives of V_R are η times the seed derivatives plus O(R^(-1)) uniformly on support of volume O(R³). Second derivatives have the same form. Therefore
    P(V_R)=∫ ω(V_R)·S(V_R) ω(V_R) dx
          = R³ P_mean(U)∫η³ + o(R³) >0,
    ||ΔV_R||₂² = R³ (||ΔU||²_mean)∫η²+o(R³).
For the leading integrals use periodic averaging: the seed products are finite Fourier series, zero mode gives the displayed average and each nonzero mode becomes an oscillatory integral against η^3 or η² at frequency Rk, tending to zero. Error terms from the cutoff are bounded by O(R²). Thus for a fixed sufficiently large R, V=V_R has P(V)>0. Choose amplitude c>ν||ΔV||₂²/P(V); then cV is an admissible R³ initial field with Z′(0)>0 from the exact unforced enstrophy equation (pressure pairing vanishes globally by solenoidality, not by dropping pressure).

## 2. Two genuine material zones with EXACTLY ZERO kinetic exchange
Let S=diag(−1,1,1) denote spatial reflection in x_1=0 (here S is a reflection matrix, not the fluid strain). Translate V into x_1>0 with its compact support a positive distance from the plane; denote the translated field V_+. Let
    u₀(x)=c[V_+(x)+S V_+(Sx)].
The two supports are disjoint at t=0. This is smooth compactly supported real solenoidal R³ data, with exact reflection u₀(Sx)=S u₀(x). Vorticity under reflection is a pseudovector; the scalar P=ω·strain·ω is unchanged by this orthogonal transformation. Locality at the disjoint supports gives
    P(u₀)=2c³P(V),   ||Δu₀||₂²=2c²||ΔV||₂²,
    Z′(0)=2c²[cP(V)−ν||ΔV||₂²]>0.                    (1)
No residual or imposed path. Standard local smooth NS well-posedness on R³ for such H^s_σ initial data (any s>5/2) gives a genuine unique unforced full solution on a nonzero interval [0,T₀]. See [Koch–Tataru, *Well-posedness for the Navier–Stokes equations*, introduction](https://math.berkeley.edu/~tataru/papers/nas.pdf#page=1) for the classical local result. The data also satisfy the decay/admissibility conditions of the [Clay/Fefferman R³ problem](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf#page=2).

By reflection invariance of the actual NS equation and uniqueness on this smooth interval,
    u(t,Sx)=S u(t,x),   p(t,Sx)=p(t,x)
for a fixed pressure normalization. The plane has u_1=0, hence is invariant under the smooth material flow. Its two halfspaces Ω_± are genuine material regions, not a numerically imagined partition. The kinetic density e=|u|²/2 is even, so its normal derivative at the plane is zero. The physical pressure and heat energy fluxes across that plane therefore both vanish exactly. Equivalently, E_±(t)=E(t)/2 and D_±(t)=ν∫_(Ω_±)|∇u|²=D(t)/2 by reflection, so the exact full local kinetic law from MID-ZONES-HARDY yields
    J_±=E_±′+D_±=0 identically on [0,T₀].            (2)
This uses no fictitious wall, no removal of pressure, and no truncation of the NS fields after t=0. The whole-space solution remains one fluid; the symmetry plane is a property of that actual evolution.

At the same time (1) and continuity imply that total enstrophy increases strictly on a nonzero initial interval; since |ω|² is even, each material halfspace's enstrophy is half the total and increases. The result also holds for some actual nonzero radial Fourier high-pass cutoff K: as K↓0 the derivative of Z_{≥K}(0) converges to Z′(0)>0, by smooth finite-energy data and the full projected equation. Choose such a K>0; it is fixed over the interval. This radial filter preserves reflection, so both halfspace integrals of e_H=|P_{≥K}ω|²/2 increase too. Since the pure heat solution has nonpositive Z_H′, the actual high-band nonlinear renewal work is strictly positive on a short interval. No auxiliary force is used.

For any desired arbitrarily high *absolute* cutoff, the exact NS spatial-time scaling u_λ(x,t)=λu(λx,λ²t), same ν, scales K to λK and preserves reflection and (2). Kinetic total scales λ^(-1) while the positive high-band enstrophy increment on the corresponding rescaled time interval scales λ. This rules out a universal scale-independent projection of high-band increment by ordinary energy or kinetic interface exchange alone. It does NOT disprove any proposed data-dependent global logarithmic bound for one fixed history; scaling selects different admissible data, and this is only a local witness. No blow-up claimed. 

**CORE conclusion:** the naive transfer 'zero/bounded material kinetic exchange ⇒ no high-band growth or self-regeneration' is FALSE even in full legal R³, not only periodic data. The correct proof must account for internal redistribution within each material region AND their mutual full-field interactions. This is exactly why the previous TG witness of surrounding zones is evidence for one mechanism, not universal exclusion of the others.

## 3. Exact high adjoint interface identity: what the first bound does not measure
Use the actual historical heat-adjoint test ψ(t,v) of MID-ZONES, frozen endpoint t and actual band, div ψ=0, ∂_vψ+νΔψ=0 on the source interval [s(t),t]. For a smooth true material marker χ with D_vχ=0, multiply the full u equation by χψ. Product differentiation and spatial integration by parts yield
    ∫_s^t 〈χF,ψ〉dv
      = [∫ χ u·ψ]_s^t
        +∫_s^t∫ ∇χ·[(u·ψ)u + ν(Σ_l ψ_l∇u_l−Σ_l u_l∇ψ_l)] dx dv.   (3)
Derive from
    d/dv∫χ u·ψ=∫χ F·ψ+∫χ_v u·ψ
                   +ν∫∇χ·(Σ_l u_l∇ψ_l−Σ_l ψ_l∇u_l).
No missing moving-marker term: χ_v=−u·∇χ. This is the direct-force split's exact boundary response. For stress allocation F_χ^s use the proven interface correction F_χ^s−Π(χF)=−Π[(u⊗u+pI)∇χ]. Substituting in (3) cancels the advective part and gives
    ∫_s^t 〈F_χ^s,ψ〉dv
      = [∫χ u·ψ]_s^t
        +∫_s^t∫ ∇χ·[−pψ +ν(Σ_l ψ_l∇u_l−Σ_l u_l∇ψ_l)] dx dv.        (4)
This is the actual full-pressure high-test interface, not the scalar kinetic flux J_χ=∫p u·∇χ+ν∫e Δχ. In particular it involves ψ and ∇ψ rather than only u and ∇u. Complementary markers cancel the interface terms in the shared sum exactly; the remaining endpoints are the true full Duhamel contraction. Neither (3) nor (4) says ψ is collinear with the velocity. The positive high-band response in §2 proves that the internal/high-test contribution cannot be suppressed by using only J_χ. Equations (3)–(4) are another exact representation of the pre-existing work, not an additional energy payment.

## 4. A single exact all-history adjoint condition on the true signed response
Keep the same R_fresh(t)=B_t(f,f)+ell_t(f)−D_0(t) and ψ(t,v)=Π e^(ν(t−v)Δ)P_mid(t)(A_t f(t)+b_t), with actual pressure, receiver masks and negative D_0 retained. On finite prefix endpoint τ, define the single historical test
    Φ_τ(v)=∫_{r∈J_R∩[v,τ], s(r)≤v}
              ψ(r,v)/[μ(r)(1+ρ(r))] dr.
This is solenoidal, fully determined by the actual history and the actual time windows. It combines all earlier source uses once, including overlap and returns, instead of separately summing adjoint norms over records. Fubini on finite smooth prefixes gives the exact signed identity
    ∫_{J_R∩[a,τ]} R_fresh/[μ(1+ρ)] dr
      = ∫_a^τ〈F(v),Φ_τ(v)〉dv −∫_{J_R∩[a,τ]} D_0/[μ(1+ρ)]dr.    (5)
No derivative of moving endpoint masks is taken. D_0 was not spent a second time.

There is an exact cancellation invisible to the scalar magnitude estimate: because F=−Π div(u⊗u), 〈F,u〉=0 at each physical time. Thus replace Φ_τ(v) by Φ_τ(v)−β_τ(v)u(v) for ANY real scalar β_τ(v), no change to (5). Since this test is solenoidal, pair the raw u·∇u against it and use the actual div–curl Hardy–BMO duality checked in MID-ZONES-HARDY ([Bradshaw–Grujić §2](https://arxiv.org/pdf/1303.0257#page=3)). It gives
    |〈F,Φ_τ−βu〉| ≤ C||u||₂||∇u||₂ ||Φ_τ−βu||_BMO.
Cauchy in time using the same ordinary energy and D_0≥0 yields
    ∫_{J_R∩[a,τ]} R_fresh/[μ(1+ρ)]
       ≤ C E(a)/sqrt(ν) (∫_a^τ ||Φ_τ(v)−β_τ(v) u(v)||_BMO² dv)^(1/2). (6)
All global parallel kinetic work has canceled exactly; the only contributing direction is the nonparallel adjoint response (take an infimum over measurable β, or any particular β). On a hypothetical finite-time singular history the already proved signed lower bound grows at least (3/2)log(1+ρ)−C. Therefore a sufficient true missing transfer condition is
    (∫_a^τ ||Φ_τ−β_τ u||_BMO² dv)^(1/2) = o(log(2+ρ(τ)))       (7)
for some measurable β_τ, along a sequence τ→T* with ρ→∞. Uniform finiteness is more than sufficient. Conversely that norm must grow at least of logarithmic order on a putative singular path, for every such choice of β. This is a whole-history, geometry-sensitive target, not a guarantee of (7). No application of Hardy cancellation to artificially cut χF, no claim of BMO control from absolute force amplitudes or from the kinetic interface bound alone.

## 5. Status / direct next focus
DOKAZANO: (1)–(4), actual full NS local existence and reflection-based zero kinetic exchange; exact same-history adjoint (5) and valid upper estimate (6). OPOVRGNUTO: direct scalar transfer from zero/finite kinetic interchange to suppression of high-band growth. UVJETNO: (7) would close the weighted signed route through (6). OPEN: prove an actual bound on that adjoint by coupled global spatial geometry, pressure and nonlinear dynamics, not just ordinary energy; or the original desired signed logarithmic upper bound. No numerical PASS, no new reserve, no global regularity claim. ¾D₃ netaknuto.
