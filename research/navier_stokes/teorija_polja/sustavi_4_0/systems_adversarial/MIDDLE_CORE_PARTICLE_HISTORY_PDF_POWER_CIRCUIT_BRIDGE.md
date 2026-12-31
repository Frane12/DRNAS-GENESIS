# CORE — particle history, angle/area response, and the same pressure-flow circuit

Read all 8 pages of DRNAS_Povijest_cestica_i_geometrija(1).pdf. Bridge to [pressure-flow-energy clock](MIDDLE_GENESIS_PRESSURE_FLOW_POWER_ENERGY_CLOCK.md), previous signed p3 and first critical homotopy parameter. Full unforced R³, ν>0. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## PDF analytical checks

**(1) PASS.** Material v_i obey v_i'=A v_i along same volume-preserving flow. With c=cos(θ/2),s=sin(θ/2), n1=c e_++s e_-, n2=c e_+−s e_-, antisymmetric part cancels in \((\cosθ)'=\sin²θ(s_{++}-s_{--})\). Thus h'=s_--−s_++; noncollinearity persists on smooth invertible deformation. Area vector evolves by −Aᵀ, g'=−s33. Trace-free diagonal gives 2Σdiagonal²=h'^2+3g'^2, offdiagonal factor4. This is the precise actual strain power density G=2|S|² in P1, not ν|A|² pointwise. (2) follows by Cauchy separately in disjoint material visits and label change Jacobian1, no double spending of ordinary E. Returning to the same angle cannot refund the viscous cost. But the return itself is possible. Formula (6) follows from Var(h)≥2δNδ and Cauchy on [s,T]. On a finite terminal tail it is o(T*−s) since ∆E→0 as s→T*. Almost every initial label has finite variation before finite T*; shrinking exceptional label volumes remain possible.

**(3) PASS, clarify radical.** Use PDF C=∫r|S|², O=∫r|Ω|², P,Q,R=∫r|Sn|²,∫r|Ωn|²,∫r(Sn)·(Ωn), B=2C. \(\int div(rAu)=0\) gives C+P=O+Q since ∇r=Aᵀn and (S−Ω)n·(S+Ω)n=|Sn|²−|Ωn|². D=2(C+P−R), Dm=P+Q−2R. Trace-free ∣S∣²≥(3/2)∣Sn·n∣²+2∣(Sn)_⊥∣²; antisymmetric O≥2Q, so 3Q≤C+P and 2|R|≤P⊥+Q. Then 3Dm≤2C+5P+3P⊥≤6C and 3D≤7C+7P+3P⊥≤12C. Lower D/(2C)≥1+x−√(x(1+x)/3); its minimum for x≥0 is (1+√(2/3))/2≈.90824829. Thus Dm≤B, .90824829B≤D≤2B. C=0 case immediate. Integration with spatial cutoff valid on smooth H^s prefixes with u,A sufficiently integrable. This is **global weighted** identity, not zone-wise with flux omitted.

**(4) PASS within smooth terminal.** For actual passive drift/diffusion U(t,s), positive adjoint Z_T(s)=∫_s^T U(t,s)*G(t)dt, mass ∫Z_T(s)=(E(s)−E(T))/ν. Full velocity magnitude regularization rδ=√(r²+δ²), φδ=rδ−δ, dδ=|A|²/rδ−|Aᵀu|²/rδ³≥0. Exact \(\mathcal Lφδ=−nδ·b−ν dδ\). Pair with adjoint and integrate, initial and pressure bounded by ∥u0∥∞ and regular pressure, mass Z_T bound. Taking δ↓0 uses dominated convergence for other terms, so limit dissipation exists and is nonnegative; not assume only r|∇n|² at zeros. Its inequality supplies a necessary, terminal-dependent signed pressure work, no global upper.

**(5) PASS.** Holder with ||∇u||18/7≤||∇u||₂^(2/3)||∇u||₆^(1/3) and Sobolev yields coefficient S₀^(1/3); optimize Y^{2/3} vs νY, use ||u||9³≤(9/4)S0²Dm≤(9/4)S0² B. Therefore (log X)'≤2S0³B/(3ν²), and finite singular T* entails X≳(T*−t)^−1/2 by cubic enstrophy inequality. The displayed lower log pressure cost follows. Passive terminal derivative/jerk equality follows from a'=−U(T,t)b(t), a''=−U(T,t)ℒb; integration by parts of (s−t0)(C3''−J3') retains endpoint R3(t0) and derivative cancellation C3'(T)=J3(T). Use t0>0 for higher derivatives. No new dissipation subtraction.

**Examples:** page6 exact periodic solution, particle energy derivative positive at the stated diagonal point, angular return at γ=2log2, energy (1−log2)²≈.09416. R³ cutoff curl is truly divergence-free; nonlocal pressure projector error O(L^-1) at fixed interior point follows from shell support and far kernel O(L^-3) times volume O(L³). Positive local acceleration is compatible with global energy loss. Page7 exact two-mode shear gives K=(1+q²)/(1+q)², q=4e^-6t; .68→.5→.68. Affine curl perturbation uses traceless B and ∇×[(Bz)×z]/3=Bz, vorticity stretching 8 and −Δp=4 at x0. Linear heat cutoff scaling and small-amplitude Duhamel justify strict global coherence reversal on genuine R³ fields. Thus claim that every renewed particle or coherence event can only produce a local loss is FALSE, though total loss is irreversible. Numerical controls p.8 reported from PDF, not independently rerun. No claim of R³ singular example.

## Improved signed-history price by existing stronger CORE constant

From audited signed-p3 C5,
\[
 (\log X)'≤\frac{2 A_*³ S_0²}{3ν²}D_m≤\frac{2 A_*³ S_0²}{3ν²}\mathcal B .
\]
Same A_* (sharp weighted HY), \(c_*=3\log2/(A_*³S_0²)>37.67223733\). Thus on any n completed first doublings beginning at a,
\[
 \int_a^{t_n}\mathcal B\,dt\ge \tfrac12 c_*ν² n.
\]
Can also derive from D≤2B and previous record price. Relative to PDF (5), updated terminal log lower coefficient \(3ν²/(4 A_*³S_0²)\) (not a new energy price). Restarting adjoint at a bounds initial term by \(\|u(a)\|_\infty(E(a)-E(T))/ν\). Hence normalized \(\mathcal P_{a,t_n}/ν²≥c_* n/2-O_a(1)\). This holds for every fixed regular a and no assumption on angle monotonicity.

On compact initial homotopy, use G4: for ε→first nonregular εc, d=|ε−εc|, B_V=ν^-2∫_a^H D≥log(1/d)/223−O_a(1), so D≤2B in (3) and (4) imply
\[
 \boxed{\mathcal P_{a,H}/ν²\ge \log(1/d)/446-O_a(1).} \tag{PH1}
\]
Uniform initial term for each fixed a<T* via smooth prefix dependence and Emax. This is the same geometric pressure history on completed regular neighboring trajectories, not a second payment in addition to signed p3. It remains a lower bound, not an upper across ε.

## Exact pressure × flow through the *history* zones

This is a new joint pressure circuit interpretation. For δ>0 and actual terminal T, define \(\eta_{\delta,T}(s,x)=Z_T(s,x)/r_\delta(s,x)\ge0\). Then
\[
 \mathcal P_{a,T,\delta}
 =-\int_a^T \langle \eta_{\delta,T}u,\nabla p\rangle ds
 =\int_a^T\int p\,u\cdot\nabla\eta_{\delta,T}\,dxds.
\]
At fixed regular time, for almost every level λ>0, Ωλ={ηδ,T>λ} has outward nλ. Define Qλ=∫(u·nλ)+=∫(u·nλ)-, and flow-weighted pressures p_in,p_out as in P3. Coarea gives
\[
 \boxed{\mathcal P_{a,T,\delta} =
 \int_a^T\int_0^\infty Q_\lambda(s)[p_{{in},\lambda}(s)-p_{{out},\lambda}(s)]\,d\lambda ds.} \tag{PH2}
\]
For δ fixed on smooth prefix (a>0 or approximation from a>0), Z_T from bounded smooth drift and decaying G is spatially decaying, H¹ and bounded; ηδ is smooth on interior, H¹ with denominator≥δ. Thus level sets bounded for almost every positive regular λ and integration by parts/coarea justified by \(pu\in L²,\nablaηδ\in L²\); endpoints by limit. Gauge cancels. No artificial separate pressure field. The zones are selected by actual future deformation filtered through past advection-diffusion, divided by current regularized speed; not necessarily material. Only instantaneous physical pressure traction counted; no moving-boundary kinetic term discarded in P1/P2. If Qλ=0 that channel contributes zero; never independently choose its pressure drop. Different δ/terminal may change geometry; pass δ↓0 **only in the total signed integral** using dominated \(|nδ|\le1\) and finite mass Z_T on smooth prefixes, not a claim of each channel's convergence or absolute uniform variation.

PH2 has exactly the same circuit form as P3a for speed levels, but the history weight has geometry included. The equality between local \(\Delta p\,Q\) channels and the p3/history works uses the same full pressure Poisson law and deformation; it is not an enforced conductance. PH1 requires that even after summing all incoming/outgoing channels and time, their signed history response grow at least logarithmically in critical parameter distance. This is the single remaining physical question in this approach.

## Status

PASS identities and stated necessary bounds; PDF numerical values not rerun. PH1–PH2 new compatible bridge, no new independent energy or proposed pointwise sign. Existing geometric-return counterexamples rule out assuming local irreversible coherence loss; P14 rules out energy-only pointwise quadratic global power cap. The actual cumulative signed channel upper on repeated shrinking zones remains OPEN. Both A/B; ¾D₃ untouched.
