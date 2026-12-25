# Signed cumulative correlation, relative-amplitude exterior compression and mixed viscosity
25 Dec 2026. **Direct unweighted geometric and mixed-viscosity sub-sector bound in the existing R_rem; an independent signed perturbation budget.** No new charge to D3 or Q_ext. Neither global regularity nor full remainder closure follows.

## 1. Two whole histories: exact correlation, not contractivity
Unforced smooth incompressible u and solenoidal center v with full projected residual r=v_t+P(v·∇v)−νΔv; e=u−v. Let E_u=||u||²/2,E_v=||v||²/2,E_e=||e||²/2, C=<u,v>, T_e=−∫ e^T S_v e.
E_u' = −ν||∇u||²; E_v'=−ν||∇v||²+<v,r>; E_e'=T_e−ν||∇e||²−<e,r>. Pressure and both transports exactly cancel in last identity, not in direction evolution. Since E_e=E_u+E_v−C,
C' +2ν<∇u,∇v> = −T_e+<u,r>.
So ∫_a^t T_e = C(a)−C(t)−2ν∫_a^t<∇u,∇v>+∫_a^t<u,r>.
This is the actual signed correlation law, not an absolute trijad estimate. For r=0, C(t)+2ν∫_0^t cross is the inner product in the Hilbert space of endpoint velocity plus sqrt(2ν) gradient history; the two norms are exactly ||u0||,||v0||. Consequently
C(0)−||u0||||v0|| ≤ ∫_0^t T_e ≤ C(0)+||u0||||v0||
on every prefix, regardless of reactivations. If r≠0 and R1=∫_0^t||r||₂, energy-history norm of v is ≤||v0||₂+R1 (differentiate squared norm, handle zeros by continuity), and absolute deviation from C(0) ≤||u0||₂ (||v0||₂+2R1). Keep actual signs in exact identity. This is a true uniform signed raw perturbation work bound, not a bound of positive variation or normalized direction/log gain. It does not create physical dissipation for the original u. CORE exact physical shear counterexample 2e4cd0b... disallows universal contractivity. The abstract shrinking-episode adversary 761562ea... has bounded signed C but divergent positive variation and unweighted critical peaks, finite energy and exposure. Not an NS solution.

For the special same-fluid translation v(x)=u(x+y), r=0, this exact signed correlation applies directly to the **quadratic** relative kinetic stock. In Fourier the history correlation is the cos(k·y) multiplier of terminal kinetic energy plus cumulative viscous energy; full pressure and transport cancel globally. On each annulus independent of X, terminal plus cumulative kinetic increment loss ≤4E0 (since difference of the two energy-history vectors). Moving monotone exterior selector ζ_j adds exactly −∫ ζ'_j times that nonnegative history stock; no lost boundary. With O(1+L) active annuli this gives an O(1+L) signed kinetic work bound. This is the correlation proof of the known bounded kinetic cost, not a new supply of dissipation.

## 2. Why it does not immediately transfer to critical pressure
For h=h_e(u)=e_W(|u|)u, e_W(r)=r²/(r+W), B=δh^T K_n d, K_n=(1/4)I+3nn^T, fixed y and constant K_n,
∫_X B=2∫ h(u)^T K_n u−∫(h(U)^T K_n V+h(V)^T K_n U).
Unlike u, h is generally not solenoidal or an unforced NS solution; D_t h=−Dh∇p+νΔh−ν∑D²h[∂_i u,∂_i u]+∂_W h W'. Its correlation history has additional genuine pressure, deformation and curvature terms. The quadratic energy-history norm cannot bound the resulting cubic amplitude correlation. The full actual pressure B_p=−δ(Dh∇p)^T K_n d−δh^T K_n δ∇p. Only in the earlier unweighted kinetic projection is full pressure zero. Do not replace critical pressure by that cancellation; earlier exact full pressure examples and full R³ finite recurrence rule out universal local negative sign or fixed positive energy cost of bare sign episodes. The positive variation issue is genuine.

## 3. New exterior relative-amplitude split (unweighted geometric source)
Retain original shells χ_j, R_j=R0 2^-j, support R_j/4≤ρ≤R_j, χ_j≤1, |χ'_j|≤Cχ/R_j, record-driven selector ζ_j∈[0,1], bounded Var≤1. Original B≥0 and original fixed scalar cap f_old, g'_old∈[0,1]. Take A_k=|U|²+|V|², c_j=c_*rel(R_j/R0)^α (any α>1/2, e.g. 3/4), C_j=c_j A_k and harmonic cap
f(B,C)=BC/(B+C), w=f_B=C²/(B+C)², f_C=B²/(B+C)².
At origin use continuous cap and a.e. derivatives (regularize if needed). f≤min(B,C), wB≤f≤C. This is a **relative** threshold: B can be arbitrarily large on B≤C with no uniform velocity bound. For example collinear axial U=16m²/c_j,V=U−m,W=1 (m large), F(z)=z³/(z+1), B=(13/4)(F(U)−F(V))m. F′≤2U and F′≥V for V≥1 give (13/4)V m²≤B≤(13/2)U m²≤C, unbounded as m→∞. This is algebraic admissibility, not a particular singular trajectory.

For smooth true flow E=||u||₂²/2, Z=||∇u||₂², E′=−νZ. Fixed y:
||A_k||_{3/2}≤2 C6 sqrt(2E) sqrt Z,
||d||₃≤||d||₂^{1/2}||d||₆^{1/2}≤sqrt(2C6) sqrtρ sqrt Z,
so ∫_X A_k |d|/ρ≤4 C6^{3/2} sqrt E Z ρ^-1/2.
Radial integration 4π∫_{R/4}^Rρ^-3/2 dρ=8π R^-1/2:
∫ χ_j ρ^-3 wB |d|/ρ ≤ 32π C6^{3/2} sqrt E c_j R_j^-1/2 Z.
Cumulative sum ≤32π C6^{3/2} E0^{3/2} c_*rel/(ν sqrt(R0)(1−2^{−(α−1/2)})).
This is uniform in time prefix, record count, and scale, no speed bound or D3. On B≤C, w≥1/4, so the full actual compression production on the new relative sector itself is also bounded up to factor4. The already-known angular and scalar modified compression factors multiply this by their explicit original constants; radial boundary |χ'_j q| is controlled by the whole annulus with the corresponding Cχ, never division by χ_j. Apply w only to existing *exclusive* unresolved geometric term, including g'_old≤1 (or stock g_old≤B). No derivative of masks has been omitted because this is an algebraic splitting of an instantaneous source, not a derivative of a newly masked stock. Moving ζ'_j term with wB≤C has integrated bound 16π log4 E0 c_j Var ζ_j. Old known angular transfer not counted again. Thus direct, unweighted geometric share is closed in existing R_rem.

## 4. Direct closure of part of the actual mixed-viscosity remainder
On the high-speed sector M=|U|+|V|≥8W, M>0, the chord mean a=∫_0^1 e_W(|V+λd|)dλ≥M/4−W≥M/8 (reverse triangle integral). Let c_* =2−7/sqrt13>0 as earlier. Kantorovich yields B≥c_* M |d|²/32. Therefore w|d|²/M≤32 c_j/c_*.
With old symbols m_i=(∂_iU+∂_iV)/2, B_i=∂_iU−∂_iV, P_h=average Dh, C_h=difference Dh, S_h=sym(K_n P_h), l_i=K_n C_h m_i. Endpoint P_h has eigenvalues in [a_e,3a_e] with a_e≥3M/8. Thus S_h≥(3c_* M/32)I. Direct radial differentiation gives ||D²h||≤5 and ||C_h||≤5|d|. Actual adverse correction L_i=(1/2) l_i^T S_h^−1 l_i obeys
**w L_i ≤ [135200/(3c_*²)] c_j |m_i|².**
This closes its weighted high-speed share in original adverse masks using finite ν∫Z; Q_i and Q_ext are unchanged.
Actual signed Γ_i=(D²h(U)[a_i,a_i]−D²h(V)[v_i,v_i])·K_n d.
If |d|≥M/4 then w|d|≤128 c_j/c_*, hence **w|Γ_i|≤2080 c_j/c_* (|a_i|²+|v_i|²)**.
If |d|≤M/4, the chord radius is ≥M/4, and elementary radial derivative bound ||D³h||≤32/r holds there. For example D³h bound ≤r|e'''|+6|e''|+6|e'|/r≤24/r, use 32/r safely. Expand Γ_i exactly as
pure=[(D²h_U−D²h_V)(m_i,m_i)+(1/4)(D²h_U−D²h_V)(B_i,B_i)]·K_n d,
cross=[(D²h_U+D²h_V)(m_i,B_i)]·K_n d.
Then **w|Γ_pure| ≤6656 c_j/c_* (|a_i|²+|v_i|²)**, while **retain Γ_cross with its actual sign**. No Young absorption into Q_i or D3 is used. Pair radial integrals satisfy ∫χρ^-3∑|m_i|² ≤4π log4 Z, endpoint grad² ≤8π log4 Z, so the newly bounded ν-action is uniform by ∑c_j<∞ and ν∫Z≤E0. All statements apply with pre-existing adverse sector masks, not reopening existing favorable/closed contributions.
This is a direct additional finite part of original adverse mixed viscosity; not the whole mixed source.

## 5. Full relative-cap signed evolution and exact pressure obstruction
D is material pair derivative. C_j=c_j A_k has actual pressure/visco source
D C_j=−2c_j div_X(p_U U+p_V V)+νΔ_X C_j−2ν c_j (|G_U|²+|G_V|²),
because endpoints are incompressible. Actual DB retains pressure, viscosity, angular and speed-cap exchange. Df=w DB+f_C DC; moving radial kernel/selector derivatives remain exact. Positive endpoint ∫χρ^-3 f≤16π log4 E0 c_j. All actual cap geometry and boundary terms finite by Section 3, so raw **joint** weighted force including f_C DC has bounded signed prefix (both directions) by telescoping. This is NOT a bound of w g'_old DB alone; old complement weighting is not derivative of this cap.
Pressure from f_C DC after X integration is exactly
2c_j∫χρ^-3 (p_U U+p_V V)·∇_X f_C, with ∇f_C=2B(C∇B−B∇C)/(B+C)^3.
The full Hessian of f in B,C is rank-one negative semidefinite,
D²f[(ξ,η)]²=−2(Cξ−Bη)²/(B+C)^3.
So raw joint clip viscosity equals
νΔ_X f −ν w ∑G_i −2ν c_j f_C (|G_U|²+|G_V|²)+2ν |C∇_X B−B∇_X C|²/(B+C)^3.
The final curvature is POSITIVE in clipped equation, opposite in B−f, not an additional physical loss. Direct kinetic viscosity term is already controlled; the cross pressure and actual critical projected terms remain correlated. No separate absolute estimate of that pressure or curvature, no reuse of prior D3 or Q_ext.

## 6. Insert only proved terms into old master
Write old R_rem = R_p + R_mix + R_comp + R_boundary with actual earlier masks and any non-h_e components. Keep
Ψ′+¾D3+Q_ext+I_transfer ≤ C0 S_net+C_known+C_geom+C_rel,new+R_rem,new.
C_rel,new is the signed upper cost from Sections 3–4, absolutely integrable using known E0,ν, shell sum, not a compensating loss. New remainder: all original high pressure projections R_p (including scalar and aniso), old strong compression outside w-share (and non-h_e parts), old mixed outside high-M w-share plus signed Γ_cross on its small-chord part, original unclosed boundary correlations. Never apply the raw combined cap telescope as a proof of these projected leftovers: it would add the still-uncontrolled f_C DC correlation and clip curvature, or double-count existing signed corrections. R_rem,new is a genuine smaller residual, still **OPEN** without further bounds. Uniform constants do not depend on number of reactivations or Fourier cutoffs. The original ¾D3 reserve and Q_ext untouched. No global proof.

Independent audit confirmed exact constants, chord/Hessian estimates and the caveat on the old complement weighting. 1152 exact rational cap and unbounded-amplitude algebra checks accompany this note; not continuum verification by finite checks alone.
