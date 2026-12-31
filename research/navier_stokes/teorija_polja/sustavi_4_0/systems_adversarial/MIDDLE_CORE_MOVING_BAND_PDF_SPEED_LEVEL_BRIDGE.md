# CORE/GENESIS — moving-band PDF ⇔ actual speed boundaries and local pressure

31.12.2026. Read all 9 pages of DRNAS_pomicni_pojas (2).pdf (user attachment). Companion [local pressure & speed crossings](MIDDLE_GENESIS_HOMOTOPY_SPEED_LEVEL_PRESSURE_INCREMENT.md). Full unforced R³ NS. ¾D₃ untouched. Regularity OPEN.

## PDF review

The moving switch identity (2) has correct sign: S_j=F(old at end)−F(new at end), hence W−D=endpoint difference+ΣS_j−Σ∫T_j+ΣE_j. Both self-out after nonlinear multiplication and cross input are required. The initial/final band must be stated when omitting last switch. All intervening returns retained. Numerical arithmetic p.8: −0.846257+0.837875−0.066263=−0.074645. The reported refinement is finite periodic Galerkin only; no independent numerical execution here, no continuum certification.

The hypothesis (A) is uniformly bounded normalized complete record duration, not a general NS bound. Its record smoothing uses a prior normalized subinterval, ordinary log-enstrophy lower time, local X bound, conservative Leibniz and time integration; it allows the trace estimate and RF1 weak L³ as stated. Derivative estimates mean no uniform normalized full L² is required. Review of (5): low tail L∞=O(κ), its gradient L∞=O(κ²), band L²=O(κ^-1/2); difference of convective terms O(κ+N^-3); avoid assuming sharp spherical cut bounded on Lp. Weak second time derivatives of q=|U|U use C^{1,1}; midpoint error O(m^-2) for common nodes, not summable for fixed m. Freeze (6) uses L² continuity of integrated difference before separating possibly divergent terminal moments. S_j lower-edge (8) follows by telescoping the bounded terminal correction. 

Checked [Barker–Prange Theorem 1 (10)](https://arxiv.org/pdf/2003.06717#page=4), not just an abstract. The theorem needs mild R³ with locally bounded L∞, uniformly bounded weak L³ and a singular point, and the bound is logarithmic on a shrinking ball for late times. It applies to each translated/rescaled branch-A late prefix with common weak L³ and common terminal time 1. At t_b in a-start units, 1−τ≤C4^{-(b−a)}, hence its localized cubic lower ≥c(b−a)−C inside unit ball for long blocks. Subtract clipped cubic there (≤4π/9), use same strong trace to identify endpoint difference as PDF (10). This is a genuine conditional lower bound, no circular use of assumed regularity at singular endpoint. Strict ratio (11) needs fixed sufficiently small total error chosen relative to c0. No upper ratio inferred.

History (13): after final test χ_j fixed, shell Duhamel gives old term exp(−c4^l), late term 2^(-3l/2) because ||χ_j||1≲K^-1, shell L2→L∞ Bernstein K^1.5, derivative K, stress L²≲λ_i^0.5 and duration ≲λ_i^-2. Sum of actual signed recent inputs positive linear on long A blocks if windows chosen in stated order. Overlapping time windows don't give disjoint dissipation budgets; tests and final shell change. Reported 95.63% second lower switch comes from first record in one signed final probe, not energy fraction and not evidence that every late source is negative.

## New bridge: exact positive physical speed switch linked to the Fourier switch (conditional A)

Use normalized viscosity1, same w and λ_j, let a_j=κλ_j, M=w speed cutoff denoted K here. Previous exact saturated moment
\[
\Phi_K(z)=\int\begin{cases}|z|^3/3&|z|\le K,\\ K|z|²/2-K³/6&|z|>K.\end{cases}
\]
For PDF clipped moment A_K=∫min(|z|,K)³/3,
\[
\Phi_K-A_K=\frac K2\int_{|z|>K}(|z|²-K²).
\]
Under uniform weak L³, μ(r)≤C r^-3, so ∫_{r>K}r²≤C/K, and this difference is O(1) uniformly over all K and on the same terminal L² trace w*. Therefore b_Φ(K)=R_K(w*)−Φ_K(w*) is bounded uniformly (PDF p.5 gives b=R−A bounded). Applying PDF (7) gives
\[
S_j=\Phi_{2a_j}(w_*)-\Phi_{a_j}(w_*)+b_\Phi(2a_j)-b_\Phi(a_j)+O(\kappa+N^{-3}).
\tag{M1}
\]
Actual speed switch is measured at exactly the same endpoint s_f=s_{j+1}:
\[
 A_j^{sw}=\Phi_{2a_j}(w(s_f))-\Phi_{a_j}(w(s_f))\ge0.
\]
It is nonnegative by ∂_KΦ_K=∫(|z|²−K²)_+/2. This does not claim S_j≥0 pointwise.

For any z obeying weak L³ bound, ||min(|z|,K)z||₂²≤C K: below K integrate r⁴ via layer cake, above K use K²∫_{r>K}r². Same for convex interpolants between w and w* using weak-L³ quasi triangle. Mean value formula and strong L² trace thus
\[
|\Phi_K(w(s_j))-\Phi_K(w_*)|\le C\sqrt K\,\lambda_j^{-1/2}.
\]
Thus on each complete switch
\[
 S_j=A_j^{sw}+b_\Phi(a_{j+1})-b_\Phi(a_j)+O(\sqrt\kappa+N^{-3}).
\tag{M2}
\]
On a long block b_Φ telescopes, endpoints O(1), so Fourier and real speed switches coincide in mean to arbitrary small tolerance. By (10) of PDF applied to fixed-scale shifted endpoints as needed (κ fixed), ΣA_j^{sw}≥c n−O(1) once errors small. Moreover \(A_j^{sw}\le(a_j/2)\int_{|w(s_f)|>a_j}|w(s_f)|²\); a positive mean switch requires a persistent critical-scale high-speed kinetic tail. This is a necessary statement, consistent for example with scalar μ(r)~r^-3 (no claimed NS trajectory).

## Low speed work is small on the *moving* A record scale

On I_j use exact saturated speed test at fixed a_j=κλ_j over this whole record; \(\int J_{\rm lo}=\Phi_{a_j}(w_{j+1})-\Phi_{a_j}(w_j)+\int D_{\rm lo}\).
The trace estimate gives endpoint difference ≤C√κ, while \(D_{\rm lo}≤2a_j X\) and X≤4λ_j, |I_j|≤Hλ_j^-2 give ∫Dlo≤8Hκ. Therefore
\[
 \left|\int_{I_j}J_{\rm lo}\right|\le C\sqrt\kappa,\qquad
 0\le \int_{I_j}D_{\rm lo}\le C\kappa .
\tag{M3}
\]
This is a signed pressure estimate on the actual same physical fields, not just numerical hard mask. It accounts for every return below the speed threshold. Across switches the storage jumps A_j^{sw} must appear: sum ∫J_lo=Φ_{a_b}(w_b)−Φ_{a_a}(w_a)−Σ A_j^{sw}+Σ∫Dlo. No double counting with spectral S_j.

## Common local pressure scale on the same record

In j normalized units U, choose smooth radial pressure average β_L of the preceding local increment result, π_L=p_U−β_L, using *fixed* L>1 throughout I_j in normalized units; physical radius is L/λ_j, i.e. genuinely shrinking. The Fourier multiplier of the smooth radial convolution average satisfies sup |ξ||a(Lξ)|≤C/L. Hence ||∇β_L||₂≤C L^-1||p_U||₂≤C L^-1||U||₄². Under A, ||U||₄ bounded from PDF low/high shell estimates, and ||(|U|−κ)_+U||₂≤||U||₄². With normalized duration bounded,
\[
 \left|\int_{I_j}J_{\rm hi}^{\beta_{L/\lambda_j}}\right|\le C/L
\tag{M4}
\]
in viscosity1 units. This bound is per record and does not rely on the inefficient global E ℓ^-4 estimate at such shrinking scales. It does not declare the far pressure zero; both contributions are counted once. 

Consequently, from PDF (9)–(11) and M3–M4:
\[
\sum_{j=a}^{b-1}\int_{I_j}
 (J_{\rm hi}^{\pi_{L/\lambda_j}}-D_{\rm hi})
 \ge (c_0-C\sqrt\kappa-C/L)n-C_1 .
\tag{M5}
\]
Choose fixed κ sufficiently small and L sufficiently large. On all sufficiently long late A blocks the real signed local pressure across high speed levels must then exceed **its corresponding viscous consumption** by a strictly positive average. The neutral part of pressure that is a function only of speed cancels by coarea as in L7. This is stronger physical localization of the same conditional A requirement; it does not add a new probe, and no reserve used. The Fourier shell source I_{j,l} and this pressure cost are linked by the same full p3 endpoint difference and identical record times, not identical scalar quantities (do not sum them as independent prices). It would suffice now to prove an upper nonpositive mean for M5, or to close the same signed finite-history requirement (13). Neither follows from trace regularity, orthogonality or the numerical example.

**Status:** PDF is useful for the A branch, particularly moving switch and bounded history. Analytical review in stated A assumptions, no independent re-run of finite DNS. M1–M5 derived independently. Global homotopy remains OPEN including branch B. No claim that all high-amplitude or all new particle exchanges create only losses. ¾D₃ untouched.
