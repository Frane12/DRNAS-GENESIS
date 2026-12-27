# Addendum: common Fourier compatibility with a scalar vanishing-energy trace

27 Dec 2026. **DOKAZANO** as a synthetic PSD countermodel, not an actual NS continuation. Builds on EXACT_CUBIC_FINITE_SHELL_PSD_AND_FOURTH_WEIGHTED_MOMENT.md. The compact real cubic solenoidal v and compact smooth PSD tensor F satisfy P_Leray divF=v. For mass-preserving concentrated vλ(x)=λ^(3/2)v(λx), Uλ=U_v>0, Zλ=λ²Z_v, and Fλ(x)=λ^(1/2)F(λx), let bλ=∫trFλ=λ^(-5/2)b_v.

Fix any d>0, ν>0 and set τ=0 by translation of time. For λ sufficiently large define

    aλ=2νλ² Z_v/U_v−2/d ≥2/d,
    Ubar(s)=U_v(1−s/d)^2 e^(−aλ s), 0≤s≤d,
    Zbar(s)=−Ubar'(s)/(2ν).

These are scalar smooth functions, positive Ubar for s<d and nonnegative Zbar. They satisfy Ubar(0)=U_v, Zbar(0)=Zλ, Ubar(d)=0 and exactly Ubar(s)+2ν∫₀^s Zbar=U_v. Write Jλ=∫₀^d Ubar(s)ds. Since 1/aλ≤d/2, on [0,1/aλ] the polynomial factor ≥1/4 and the exponential ≥1/e. Thus

    Jλ≥U_v/(4 e aλ),    aλ bλ = O(λ^(-1/2)) →0.

Take λ still larger so bλ≤Jλ. Choose an arbitrary nonnegative radial smooth compact bump g with ∫g=1 and set

    ω(s)=Ubar(s)/Jλ,
    R_s=ω(s) e^(ν s Δ_x)Fλ + [Ubar(s)−ω(s)bλ] g I/3.

Then R_s is one smooth real symmetric PSD cubic-equivariant tensor, trace integral exactly Ubar(s) at every s, tending to zero trace as s↑d. Isotropic addition disappears under Leray projection. The heat factor cancels BACKWARD Duhamel weighting exactly, hence for every k≠0 the same tensor achieves

    i Π_k∫₀^d exp(ν|k|²s) Rhat_s(k)k ds
      = i Π_k Fhatλ(k)k
      = vhatλ(k).

Thus all finite-frequency and shell terminal constraints deduced from PSD and energy trace and a scalar decreasing energy identity can be jointly achieved at a given initial time, with true initial smooth compact cubic vλ, fixed U_v and viscosity, arbitrary large initial Zλ. The manufactured trace and enstrophy also exactly match the actual initial values.

**Critical limitation:** R_s is not shown to be u(s)⊗u(s). In general rank-one pointwise form fails; R_0 is not vλ⊗vλ, Zbar(s) is only a scalar profile not the gradient norm of the dynamically determined velocity, and terminal compatibility at all earlier times of the same actual fluid has NOT been shown. This is deliberately a countermodel to a RELAXED analytic elimination using only common-frequency PSD/trace and scalar energy budget. It is not a solution of NS, not a counterexample to regularity, and not a proof of extinction. Remaining obstruction requires actual rank-one nonlinear compatibility and full signed time history. No extra dissipation allocated.
