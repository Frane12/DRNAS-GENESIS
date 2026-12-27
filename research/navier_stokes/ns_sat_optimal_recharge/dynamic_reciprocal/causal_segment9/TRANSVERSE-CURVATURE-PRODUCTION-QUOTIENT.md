# Actual transverse curvature production: exact quotient extension (analytic)

Let L=D_t−nu Delta, w=omega, Q=S w, h_ij=partial_ij w. Because D_t gradients do not commute,
L h_ij = partial_ij Q − (partial_ij u·grad)w
− (partial_i u·grad)partial_j w − (partial_j u·grad)partial_i w =: f_ij.
Here partial_ij Q=(partial_ij S)w+(partial_i S)partial_jw+(partial_j S)partial_iw+S h_ij. This includes actual strain-derivative forcing, full 3D transport and viscosity. Pressure is encoded through simultaneous dynamics of strain, not independent forcing for instantaneous vorticity derivatives.

For a fixed a_*=1 (native vorticity-squared units), a=|w|²+a_*, b=w·h_ij, define F=|h_ij|²−b²/a. Complement b²/a exactly recovers full curvature norm. Applying parabolic chain rule to b²/a:
L F = 2(h_ij−b w/a)·f_ij
−2b/a (h_ij−b w/a)·Q
−2nu |grad h_ij−(b/a)grad w|²
+2nu/a |grad b−(b/a)grad a|².
Thus projection (orientation) derivative retained including positive mixed diffusion defect; F is regularized transverse with longitudinal leak, not exactly |P_perp h_ij|². Sum ordered ij with both off-diagonals counts ||Hess w||² once. Under appropriate integration and boundary conditions, full-domain diffusion/transport integrate to zero. This supplies a true curvature storage/source law, not another dissipative reserve. Positive source and negative viscous reaction are not independent; their signed sum plus projection term is the exact material rate of the same regularized storage.

Pure projection diagnostic already in full_centered_fisher.py evaluates actual Hessω split at rho≥1/16 and exact complementary low-density norm. It is not a time-derivative of pure projection or a particular material packet. To execute the quotient law itself requires up to third derivative ω and second derivative S with actual phase, additional resource estimate and independent spatial resolution. Do not equate signed centered 2nu² Hessω² term in the Fisher T ledger with the temporal production of F. Compare same physical time snapshots only, with actual positive/negative trapezoids and endpoint changes. No forced donor depletion, no claim of temporal independence, no extra dissipation. 
