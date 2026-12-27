# Actual inherited–regenerated pressure cross: logarithmically weighted fixed-data gate

**DOKAZANO, smooth ν>0 R³ prefixes, fixed datum with ω0∈L²∩L∞** (in particular CMI smooth rapid decay). Extends actual passive vector pressure split bab3d792... and same density-mask pressure gate 63005eb... . We remove the fractional-power loss in cross pressure with an exact logarithmic weight, not unweighted closure. No J_E/A,¾D3 reallocation. Actual high regenerated-self pressure and pressure jerk remain open.

## 1. Actual inherited cross L^p including endpoint growth

Use original full u, \(\omega_o\) passive vector evolving \((\partial_t+u·∇-\nu\Delta)\omega_o=0\) from ω0, \(\omega_r=\omega-\omega_o\) forced Sω. Divergence-free \(u_o=\operatorname{curl}L^{-1}\omega_o,\ u_r=\operatorname{curl}L^{-1}\omega_r\) exactly sum u (individual vorticities need not solenoidal). \(A_o=\nabla u_o,A_r=\nabla u_r\). Full cross pressure \(H_{or}=\nabla² L^{-1}[2\operatorname{tr}(A_o A_r)]\), physical sign retained in definition. Passive contraction gives \(\|\omega_o\|_q\le\|\omega_0\|_q\le M_0=\max(\|\omega_0\|_2,\|\omega_0\|_\infty)\) for q≥2, by interpolation. Actual \(||A_r||_2\le C(\sqrt Z+\sqrt{Z_0})\), no future norms. Degree-zero Riesz multipliers in Ao are CZ operators with strong L^q norm at most C q for q≥2. One standard justification is weak (1,1) plus L² interpolation for dual exponent \(q'\downarrow1\) (constant O((q'−1)^-1)), then duality; fixed tensor dimension and finitely many Riesz double multipliers, constants uniform in q. No L∞ boundedness inferred. Thus for q≥8, choose p via \(1/p=1/q+1/2\), p∈[8/5,2). Pressure Hessian CZ L^p bound uniform on this compact exponent range:
\[
\|H_{or}\|_p\le C\|A_o\|_q\|A_r\|_2
\le C M_0 q(\sqrt Z+\sqrt{Z_0}).
\]
No derivative in q: q chosen only pointwise to estimate existing source. In particular on any high-Z mask Z≥z0>0, absorb sqrt Z0 into fixed constant times sqrt Z. This bound applies to same physical pressure cross, not independently chosen sources or reordered history.

## 2. Actual entropy pressure weight and exact exponent

Use m=A/Z, normalized density \(\rho=|\omega|²/Z,\int\rho=1\), fixed b=log(1+ρ/ε), C0∈[0,1], Be=B−C0>0. Full matched pressure contribution
\[
z_{or}=\frac{1}{2\nu² c² B_e}\int(b-C_0)(-\rho n·H_{or}n),\quad c=Z/U,\ n=\omega/|\omega| \text{ on nonzero } \omega.
\]
At zeros tensor product ρ n⊗n=ω⊗ω/Z zero. This exact linear pressure component can be restricted to high-density complement of already-paid low-pressure gate, with no change of upper bound. Sign clipping of total z must be done only after combining z_{oo},z_{or},z_{rr}; no independently clipped pieces.

Choose fixed dimensionful references m_ref,Z_ref>0 and actual real q(t)≥8 with
\[
q=\max(8,\ \log(1+m/m_{\rm ref}),\ \log(1+Z/Z_{\rm ref})).
\]
For q≥8 the elementary \(b+C_0\le C_\epsilon q(1+\rho^{1/q})\) follows from log(1+t)≤ q (1+t)^{1/q} and splitting t small/large; fixed units absorbed into uniform Cε. The L^{p'} norm of \(\rho^{1+1/q}\) uses density exponent \((1+1/q)p'\le3\): indeed \(p'=2q/(q-2)\), so product \(2(q+1)/(q-2)\le3\) iff q≥8. Sobolev interpolation yields for 1≤r≤3 \(||\rho||_r\le C m^{(3/2)(1-1/r)}\) with constant uniform on compact exponent interval (standard interpolation between L¹ and L³). Consequently
\[
\|\rho(b-C_0)/B_e\|_{p'}
\le \frac{C_\epsilon q}{B_e}\left[m^{3/(2p)}+m^{(3/2)(1/p+1/q)}\right]
\le \frac{C_{\epsilon,m_{\rm ref}} q}{B_e}(1+m^{3/4}).
\tag{W}
\]
Exponents before simplification: \(3/(2p)=3/4+3/(2q)\), second \(3/4+3/q\). Since q≥log(1+m/m_ref), \( (m/m_{\rm ref})^{3/q}\le e³\) for m≥m_ref; small m absorbed in 1. No assumed upper m, no hidden high norm. Pressure cross and actual weight thus carry coefficient q²/Be, not an unweighted bound. Be lower bound of 9692055... is genuinely fixed-datum, positive on any Z≥z0; upper used only on records below.

## 3. Weighted true all-high-Z cumulative cross

Use exact clock \(ds/dt=2\nu c\). Physical normalized integrand from Hölder W and pressure:
\[
|z_{or}|\,ds
\le C\frac{q²}{B_e}\frac{U}{\nu\sqrt Z}(1+m^{3/4})dt
\quad (Z\ge z0).
\]
Multiply by actual positive factor \(w_{\rm cross}=B_e/q²\) (pointwise source estimate; not differentiate a storage). Original full U'=−2νZ and actual \(A/(Z+z0)^2\) clock (bab3d...) finite; \(A/Z²\) integrable on Z≥z0. Then
\[
\begin{aligned}
\int_{\{Z\ge z0\}} w_{\rm cross}|z_{or}|ds
&\le C\int_{\{Z\ge z0\}} [1+(A/Z²)^{3/4} Z^{1/4}]dt\\
&\le C\left[T^*+\left(\int_{\{Z\ge z0\}} A/Z²dt\right)^{3/4}
                       \left(\int Zdt\right)^{1/4}\right]<\infty .
\end{aligned}
\tag{C}
\]
Fixed finite T* horizon, U≤U0; all constants depend only initial datum,ν,ε,z0 and reference units. True arbitrary masks, no record restriction, no U floor. This is a genuine weighted cross-pressure source bound (including high density), not an upper bound of all high mixed sources. No added viscosity debit; use original energy to control actual scalar integrals, not reserve. The q variable is an exponent chosen from actual field, not a dynamic cutoff; no q′ error because no stored quantity defined via it.

At true growing records of Z or UZ, \(A\le C_P^4\nu^{-4} Z³\) from P≥νA plus Sobolev, hence m≤C Z². Earlier fixed-data entropy Be comparable to log Z at high records. Therefore q comparable to \(1+\log(1+Z/Z_{\rm ref})\) and \(B_e/q²\gtrsim 1/[1+\log(1+Z/Z_{\rm ref})]\). In particular
\[
\boxed{\int_{\text{true growing records},Z\ge z0}
\frac{|z_{or}|}{1+\log(1+Z/Z_{\rm ref})}\,ds<\infty .}
\tag{R}
\]
This removes earlier fractional-power gap of all fixed q<∞ and obtains logarithmically weighted source. It does NOT remove the logarithmic loss for unweighted cross. Off true records m may be huge compared with Z, so w_cross can be much smaller than inverse log Z; do not extend R without actual pointwise m condition. For product records if U tends to zero, log Z can exceed L_B=log(M_B/M_B0) arbitrarily; R is not automatically 1/(1+L_B)-weighted unless logs comparable (e.g. actual positive U floor, or other proved relation). No future U lower assumed.

Illustration of precise remaining exponent without weight: critical integrand \((A/Z²)^{3/4}Z^{1/4}\) is exactly paid by Hölder with both original L¹ integrals. Multiplying it by log Z or q²/Be is not controlled by those alone. This is an analytical limitation, not an actual counterexample to unweighted cross on fixed data. The Riesz L∞ norm of inherited gradient cannot simply be replaced by passive ωo L∞: singular integrals map L∞ to BMO, not L∞. Pressure cross may have additional actual div-curl/phase cancellations beyond this estimate; not asserted absent, and no new open lemma called closed.

## 4. Weaker weighted original-I criterion, all endpoints retained

This weighting is relevant because original signed I with threshold1 satisfies \(I\ge L_B-C_0^{\rm init}\) (constant from G_1 at initial χ) and all actual augmented endpoint choices S in prior true ledger are nonnegative. Let \(F=I+S\ge L_B-C\), L_B nondecreasing AC. For any positive nonincreasing AC weight \(w(L_B)\), exact integration by parts across full history:
\[
\int_0^s w(L_B)F_s ds
=w(L_B(s))F(s)-w(L_B(0))F(0)-\int_0^s w_s F ds
\ge \int_0^s w(L_B)\,dL_B-C',
\]
because w_s≤0 and F≥L_B−C, with entry constants bounded by w(0). For w=1/(1+L_B), lower diverges log(1+L_B). Thus a **uniform upper bound on the same full weighted signed RHS-minus-reactions** would suffice for continuation without unweighted I. Multiplying an actual source estimate alone does not provide that; full ledger weight derivative has just been accounted. Off-record gaps and actual F throughout retained; cannot drop them by selecting R. Where U*>0 and cross weight comparable, R is a genuine paid piece of this strategy on true contacts, but weighted contribution on off-records and U→0 not automatically covered. Pressure source z enters other contractions \(\kappa \xi Y z_-\), jerk J_e etc; (C),(R) directly control only its *linear* coefficient bounded by a fixed constant or actual matched weight. Do not spend one cross estimate again with unbounded Y. High regenerated-self pressure remains actual full source.

**GLOBAL REGULARITY — OPEN**, new exact logarithmically weighted inherited cross sector only, no false unweighted or joint closure.
