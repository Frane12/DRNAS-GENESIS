# Fixed-distance far pressure common jerk: unweighted signed adaptive-pair action
A true uniform SIGNED material jerk clock on fixed-distance far pressure, with no extra shell weight. This is a fixed-distance SUBSET of the old shrinking far pressure source (already credited as pressure force), and an auxiliary common-jerk result, not a new unweighted critical R_rem allocation. No D3 debit.

Use all notation and exact material stress/receiver derivative identities from ANCHORED-FAR-COMMON-PRESSURE-JERK-WEIGHTED-CLOCK.md. Here choose one fixed smooth radial far cutoff at R_*>0 for every receiving pair shell, K_F=(1−η(z/R_*))∂³G, η nonincreasing radial equal one inside its near plateau. If old far radius is Rfar_j=R_*s_j^β≤R_*, this is an exact fixed-distance portion of that old source, the complementary annular smooth kernel difference retained. No moving source radius derivative here. Full actual g_F=K_F*(u⊗u) has uniform ||g_F||∞≤C_{R_*} E. Its material jerk remains the exact full stress identity, not assumed small in norm.

The true common pressure coefficient L=C_h^T A_n d (axial q²W_m analogue) obeys |L|≤C|d|² and |DL|≤C[|d|(|a_U|+|a_V|)+|d|³/ρ], with actual full endpoint accelerations. Take original pair annular K_j^{pair}=χ_jρ^-3, monotone exterior selector ζ_j, smooth bounded adaptive small pair selector θ_a(r_j/d_eff) supported r_j≤C d_eff, exact transition at r_j∼d_eff; d_eff=max(d_ad,Q^-3/2), d_ad²=1/A2+1/(Z M²). Let g_m=(g_F(U)+g_F(V))/2, j_m=(D_tg_F(U)+D_tg_F(V))/2. Exact material telescope as earlier:
∫₀ᵗ∫ ζ_j θ_a K_j^{pair} L·j_m
=[∫ ζ_j θ_a K_j^{pair} L·g_m]₀ᵗ
−∫ ζ_j θ_a K_j^{pair} DL·g_m
−∫ D(ζ_j θ_a K_j^{pair}) L·g_m.
No extra s_j^η weight in this note.

## Endpoint and moving cutoff
On active small pair shell r_j≤C d_eff we claim r_j² Z≤C r_j (fixed R0 constants). If d_eff=Q^-3/2 then r_j≤C Q^-3/2 gives Z≤C r_j^-2/3, hence r_j²Z≤C r_j^(4/3)≤C r_j for bounded r_j. If d_eff=d_ad, use
d_ad²≤2E0/Z²+1/Z³
since A2≥Z²/(2E), M≥Z. For Z≥1 this implies d_ad Z≤C and r_j≤C d_ad gives Z≤C/r_j; for Z<1 trivial on bounded shell radii. Thus the claimed bound in both cases. Since ∫_X |L|≤C r_j² Z and far g sup bounded, each endpoint pairing ≤C r_j on active selector; sum geometric over all shells, independent Q. ζ_j derivative TV≤1 same bound.

For moving θ_a derivative transition only finitely many dyadic j at each time with r_j∼d_eff. Its weighted sum of endpoint magnitude is ≤C d_eff, times log derivative |d_eff'/d_eff|. On d_eff=d_ad branch and d_eff≤C R0 this is controlled by |σ| d_ad^(2/3) and previously proved clipped total variation; on record floor d_eff=Q^-3/2, by ∫ Q^-3/2 dlogQ. All moving terms included, no assumed monotonicity of d_ad.

## Receiver derivative and radial transport terms
At each fixed displacement r∼r_j,
∫_X |DL| ≤C [r_j sqrt Z ||a||₂ + r_j^-1 ∫|d|³].
Sum over adaptive small shells before time. First terms use Σ_{r_j≤C d_eff} r_j≤C d_eff (or fixed R0 bound), ||a||₂≤C[Z^(3/4) A2^(1/4)+ν√A2]. As previously proved,
d_eff Z^(5/4)A2^(1/4) ≤ C[E^(1/4)(Z+a_clock)^(3/4)+Z^(1/4)a_clock^(1/4)],
d_eff sqrt(ZA2)≤C sqrt(Z+a_clock).
This follows by splitting d_ad and record floor; no sum of clocks. For cubic term, ||δu||₃≤Cr Z^(1/4)A2^(1/4), hence
r_j^-1∫|d|³≤C r_j² Z^(3/4)A2^(3/4)≤ C r_j^(1/2)(Z+a_clock)^(3/4)
on small-pair selector because r_j² ZA2≤C(Z+a_clock). Sum r_j^(1/2) geometric. The same cubic bound handles radial derivative D K_j^{pair}, since |D K_pair|≤C ρ^-3|b| on annular support and |L|≤C|d|². All factors time-integrable by original clocks ∫Z and ∫a_clock, finite T. No viscosity/pressure sign assumption. The fixed far source sup has no shell singular factor.

Thus
sup_{t<T}|∫₀ᵗ Σ_j ∫ ζ_j θ_a K_j^{pair} L·j_m| ≤ C_{R_*,T}
uniform in all reactivations, moving adaptive radius and shell counts. This is an actual signed **unweighted** common far jerk clock on fixed-distance far pressure and adaptive small receiving pairs. It does not bound absolute jerk, arbitrary moving time subsets without derivative costs, or the shrinking-radius far/near source jerk. The old weighted auxiliary varying far result remains distinct; fixed far kernel is already in original bounded pressure force and no additional pressure credit is claimed. Actual critical B/ρ³-weighted common pressure/jerk on remaining outer pairs still has unbounded endpoint/receiver covariance. No new D3 use or global closure.