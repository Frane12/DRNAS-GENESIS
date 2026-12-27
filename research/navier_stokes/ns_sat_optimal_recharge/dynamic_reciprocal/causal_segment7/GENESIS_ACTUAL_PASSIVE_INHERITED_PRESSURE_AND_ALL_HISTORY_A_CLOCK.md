# Actual passive inherited pressure versus regenerated pressure; all-history weighted A clock

Additive to fixed-fluid low-density pressure/covariance gate 63005eb... . Full same-history transport/diffusion with inherited vector component. **DOKAZANO** for smooth admissible H¹ datum, with inherited self-pressure high-density gate requiring initial ω0∈L⁶ (in particular CMI smooth rapid decay). No future H^s assumed. No J_E/A,¾D3 reallocation. Actual inherited–regenerated cross and regenerated self high-pressure remain open.

## 1. Full actual gradient clock independent of record envelope

Original \(U'=-2\nu Z,\ Z'=2(P-\nu A)\). Sobolev \(P\le C_P Z^{3/4}A^{3/4}\) gives by Young \(Z'+\nu A\le C_E\nu^{-3} Z³\), with finite explicit C_E from optimizing \(2C_P Z^{3/4}A^{3/4}-\nu A\). Fix arbitrary z0>0. Divide **actual** scalar by \((Z+z0)^2\) before integrating; retain derivative exactly:
\[
\nu A/(Z+z0)^2\le C_E\nu^{-3}Z^3/(Z+z0)^2+(1/(Z+z0))'
\le C_E\nu^{-3} Z+(1/(Z+z0))'.
\]
Thus on full history
\[
\nu\int_0^t A/(Z+z0)^2dt\le C_E U0/(2\nu^4)+1/z0.
\tag{A}
\]
No need record mask, no assumption positive actual Z lower. For every measurable actual mask Z≥z0, \(A/Z²\le4 A/(Z+z0)^2\), so finite uniform integral on **all high-Z history**, not merely near-record. This extends earlier record-weighted \(\int A/M²\) arguments whenever true denominator Z was used. Same scalar enstrophy estimate, not new independent dissipation; do not add as second ¾D3 budget.

## 2. Actual inherited vector transported by the same full fluid

Let \(\omega_o\) solve componentwise actual passive advection–diffusion
\[
(\partial_t+u·∇-\nu\Delta)\omega_o=0,\quad\omega_o(0)=\omega_0,\qquad
\omega_r=\omega-\omega_o,\quad(\partial_t+u·∇-\nu\Delta)\omega_r=S\omega .
\]
This is **one** full actual u, not new trial PDE or different initial flow. On smooth prefixes uniqueness of linear scalar/vector energy solution, vector convex \(L^q\) contraction (q≥2), and Kato amplitude for remainder yield
\[
\|\omega_o(t)\|_q\le\|\omega_0\|_q,\quad
\|\omega_r(t)\|_1\le\int_0^t\|S\omega\|_1dt\le U0/(2\sqrt2\nu).
\]
For q=2 also \(\nu\int\|\nabla\omega_o\|_2²dt≤Z0/2\), exact passive energy. Remainder L¹ uses zero initial amplitude and convex regularized cutoff as 9692055... ; no L¹ assumption for ω0. These vector pieces may not separately be solenoidal (advection of components does not preserve divergence); do **not** substitute them as independent NS vorticities.

Reconstruct divergence-free velocities algebraically:
\[
u_o=\operatorname{curl}L^{-1}\omega_o,\quad u_r=\operatorname{curl}L^{-1}\omega_r,\quad L=-\Delta,\quad u_o+u_r=u.
\]
This uses actual Biot-Savart of sum from true solenoidal u, with appropriate homogeneous Fourier realization; no positive minimum wave number. Gradients \(A_o,A_r\) are degree-zero Fourier multipliers of respective vector fields, bounded L^q for 1<q<∞. Divergence free holds automatically from curl even if pieces ωo,r not solenoidal; velocity itself may use homogeneous space, gradients well-defined. Do not assume Riesz transforms L∞ bounded.

Pressure exact quadratic source splits:
\[
Lp_{\rm phys}=\operatorname{tr}(A_o+A_r)^2
=\operatorname{tr}A_o²+2\operatorname{tr}(A_oA_r)+\operatorname{tr}A_r².
\]
Define full Hessian pieces \(H_{oo},H_{or},H_{rr}\) by \(\nabla² L^{-1}\) of these three respective terms, with 2 included in cross; sum equals actual full H_p. By div-curl Hardy proof 63005eb... on all gradient pairs of divergence-free reconstructed fields,
\[
\|H_{oo}\|_1\le C Z_0,\quad
\|H_{or}\|_1\le C\sqrt{Z_0}(\sqrt Z+\sqrt{Z_0}),\quad
\|H_{rr}\|_1\le C(\sqrt Z+\sqrt{Z_0})² .
\]
No extra loss of pressure signs in the *definition*; bounds used only in paid masks. Low-density whole pressure already covered in prior archive, do not add inherited low pieces twice.

## 3. Entire inherited-self pressure paid at all high density on all high-Z history

Assume fixed datum ω0∈L⁶. Passive contraction gives \(\|\omega_o\|_6\le\|\omega_0\|_6\), hence \( \|H_{oo}\|_3\le C\|A_o\|_6²\le C\|\omega_0\|_6²\) from ordinary CZ L³, independent of future actual higher norms. Actual matched pressure weight is \((b-C_0)\rho n⊗n/B_e\), with \(b=\log(1+\rho/\epsilon),n=\omega/|\omega|\) on nonzero ω; set tensor weighted product zero at zero. Fixed-fluid entropy Be has positive lower on Z≥z0. Use \(b+C_0\le C_\epsilon(1+\rho^{1/6})\) and \(\|\rho\|_q=\|\omega\|_{2q}²/Z\le C_q (A/Z)^{3(1-1/q)/2}\) for 1≤q≤3. Then
\[
\|\rho(b-C_0)/B_e\|_{3/2}
\le C[1+(A/Z)^{3/4}].
\]
Indeed \(\rho^{7/6}\) in L^{3/2} uses q=7/4 and exponent \((7/6)(3/2)(1-4/7)=3/4\); lower power rho uses exponent1/2 absorbed by 1+m^{3/4}. Thus in actual dimensionless matched pressure \(z_{oo}=\int (b-C0)(-\rho nH_{oo}n)/(2\nu² c² B_e),\ c=Z/U\),
\[
\begin{aligned}
\int_{\{Z\ge z0\}} |z_{oo}|ds
&\le C_{\omega_0,\nu,\epsilon,z0} \int_{\{Z\ge z0\}}\frac{U}{\nu Z}[1+(A/Z)^{3/4}]dt\\
&\le C \int_{\{Z\ge z0\}}[1+(A/Z²)^{3/4} Z^{-1/4}]dt <\infty .
\end{aligned}
\]
Here ds=2νc dt, U≤U0, high Z floor chosen, and A clock (A) plus Hölder on finite T*. No record assumption, no assumption future ω∞ or A. This pays **all inherited-self pressure**, including above low-density threshold ρ>aZ in previous archive. To avoid double count combine disjoint source ownership: first pay whole pressure on low-density spatial mask ρ≤aZ via Hardy L¹ gate; then only inherited self on its high-density complement by this bound; keep high-density cross and regenerated self signed. Pressure jerk in augmented storage still open; do not infer direct linear z source bound also pays z_+ clipping or derivative.

## 4. Actual remaining high-pressure temporal overlap

For inherited–regenerated cross, available \(\|A_o\|_q\) uniform finite q, \(\|A_r\|_2\lesssim\sqrt Z+\sqrt{Z0}\) do not imply L² cross bound at q=∞; CZ L∞ unsupported. For finite q>6, cross pressure \(L^p,\ 1/p=1/q+1/2\) paired with rho weight has exponent \(\theta=3/(2p)>3/4\) on m=A/Z even ignoring log. Physical normalized source upper then behaves like \((A/Z²)^\theta Z^{\theta-1/2}\), whose Hölder with known \(\int A/Z²\) and \(\int Z\) fails when θ>3/4. The endpoint would require stronger actual cross cancellation or A_o L∞ bound not supplied by passive contraction. Using passive gradient L²_t likewise does not by itself close the weighted joint cross; no assumed future H^s. High regenerated self pressure may concentrate with the actual high-density vorticity; full phase/temporal covariance necessary.

This is a genuine temporal separation of actual inherited vs regenerated pressure, with one full low/high and old/new source partition, not a reconstruction of different histories. It does not imply regenerated high-pressure source unbounded or bounded, and does not close whole I or record deficit. **GLOBAL REGULARITY — OPEN**, J_E/A and ¾D3 untouched.
