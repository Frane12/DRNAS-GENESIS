# CORE/GENESIS — pressure × flow × time: physical power ledger and energy clock

31.12.2026. Frane's circuit analogy: pressure difference ↔ voltage, volumetric flow ↔ current, power integrated over time ↔ energy, flow distribution ↔ actual nonlinear evolution. Full unforced incompressible R³ NS, ν>0. All energies per unit density. No imposed resistance law, no separate zone evolution. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Start with the actual physical circuit, not an electrical model

For A_ij=∂_j u_i, S=(A+Aᵀ)/2, e=|u|²/2, stress τ=−pI+2νS, the momentum equation is D_tu=div τ. It gives
\[
\partial_t e+\nabla\cdot[(e+p)u-2\nu Su]=-2\nu|S|².
\tag{P1}
\]
On a fixed zone include advective kinetic flux; on a material zone Ω(t) carried by u, that advective term cancels against boundary motion:
\[
 E_\Omega'=-\int_{\partial\Omega}p\,u\cdot n\,dS+
 2\nu\int_{\partial\Omega}(Su)\cdot n\,dS-
 2\nu\int_\Omega |S|²\,dx. \tag{P2}
\]
On a closed boundary let q=u·n, Q=∫q_+dS=∫q_-dS, where q_- is the nonnegative negative part; equality by div u=0. Define p_out=∫p q_+/Q and p_in=∫p q_-/Q when Q>0. Then
\[
 \boxed{W_{p,\Omega}=-\int pq\,dS=Q(p_{\rm in}-p_{\rm out}).} \tag{P3}
\]
If Q=0, W_p=0. This is exact pressure difference times normal-volume-displacement rate. For a material boundary q is *boundary motion* relative to fixed space, not mass crossing relative to that moving boundary. Pressure traction can do work on it despite zero material mass flux. For fixed zones q is actual Eulerian flux. The weighted pressures are determined by u and the full Poisson law \(-\Delta p=\operatorname{tr}A²,\ p=R_iR_j(u_i u_j)\); neither pressure nor flow is independently configurable. A pressure constant on the interface does no net work. No assumed Ohm law or Bernoulli formula for viscous unsteady flow.

On a material partition with shared interfaces, W_p of adjoining zones is equal and opposite, same for traction terms. Sum once and obtain global physical power
\[
 P(t)=2\nu\int |S|²=\nu\int |A|²=2\nu Z,\qquad
 E'=-P,\qquad E(a)-E(b)=\int_a^b P\,dt.
\tag{P4}
\]
The two local dissipative densities \(2\nu|S|²,\nu|A|²\) are not identical pointwise; their integrals coincide by div u=0 and integration by parts. P1 uses physical stress; next section uses gradient ledger. No pressure creates net energy in this closed unforced system even if it supplies one region at another's expense.


### The exact p3 circuit from all speed zones (bridge to L7/M5)

At a fixed time, for a.e. speed level λ>0, take Ω_λ={|u|>λ}, outward normal n_λ=−∇|u|/|∇|u||. This is generally **not a material zone**; only its instantaneous pressure flux is used. Define Q_λ,p_in,λ,p_out,λ by P3 on the entire speed surface (including all disconnected components). Coarea and incompressibility give the exact representation
\[
 J_3(t)=\int_0^\infty Q_\lambda(t)[p_{{\rm in},\lambda}(t)-p_{{\rm out},\lambda}(t)]\,d\lambda .
\tag{P3a}
\]
Indeed J3=∫p u·∇|u| and W_p on each superlevel is −∫p u·n_λ. The divergence-free net flux ∫u·n_λ=0 does **not** make its pressure-weighted power zero unless the pressure-weighted in/out means agree. The saturated high test from L1 equals exactly \(\int_M^\infty Q_\lambda(p_{\rm in,\lambda}-p_{\rm out,\lambda})d\lambda\), not the raw hard mask of ∇p. Thus the original p3 pressure work is literally a continuum of actual pressure-drop × flow channels across speed levels, summed signed before time integration. This connects P3 to the previous high-speed local increment target: replacing p with πℓ keeps identical Q, and averaged βℓ has the proved small contribution. Every channel is determined by the same u/p, and return flux is included. This does not impose a circuit resistance or assert a universal bound on the sign of Δp_λ.


## 2. Response, redistribution and material jerk are part of the same P3 power

For a smooth material surface, area-vector deformation satisfies \(D_t(n\,dS)=-A^T n\,dS\) since div u=0. Therefore derivative of displacement flux at each material surface element is
\[
 \frac{d}{dt}(u\cdot n\,dS)=(D_t u-Au)\cdot n\,dS=u_t\cdot n\,dS.
\]
Thus for a.e. t,
\[
 Q'=\tfrac12\int_{\partial\Omega}\operatorname{sign}(u\cdot n)\,u_t\cdot n\,dS,\qquad
 W_{p,\Omega}'=-\int_{\partial\Omega}[(D_tp)u+p u_t]\cdot n\,dS. \tag{P5}
\]
At flux zero the absolute value chain holds a.e.; no division by Q needed. Differentiating once more in the smooth material-surface integral gives
\[
 W_{p,\Omega}''=-\int_{\partial\Omega}\big[(D_t²p)u+2(D_tp)u_t+
 p(u_{tt}+(u\cdot\nabla)u_t-(u_t\cdot\nabla)u)\big]\cdot n\,dS .
\tag{P6}
\]
In particular pressure jerk cannot be chosen as a separate sign: Poisson differentiated gives \(-\Delta p_t=2\operatorname{tr}(A A_t)\), \(-\Delta p_{tt}=2\operatorname{tr}(A_t²+A A_{tt})\). Material derivatives include convection. Area transport was retained. Gauge p→p+c(t) changes none of P3–P6 by divergence-free u,u_t and their commutator in P6. Contributions at common material interfaces cancel with opposite normals at every derivative. This mathematically instantiates the user chain pressure–flow–distribution–evolution–time. The sign of Wp' or Wp'' need not be negative. These identities are not an energy loss estimate for the actual pressure Hessian.

## 3. Exact change of the global viscous power: localized pressure exchange

Set g=ν|A|², the gradient-ledger density with ∫g=P. The full gradient equation
\((D_t-\nu\Delta)A=-A²-\nabla²p\) gives
\[
 \partial_t g+\nabla\cdot(ug-\nu\nabla g+2\nu A\nabla p)
 =-2\nu²|\nabla A|²-2\nu A:A² .
\tag{P7}
\]
Check \(A:\nabla²p=\partial_i(A_{ij}\partial_j p)\) by \(\partial_i A_{ij}=0\). Pressure is **exact divergence flux** in this gradient-power ledger, not directly a global source. It changes the evolving deformation and hence later cubic source. 
For any smooth space-time partition weights χ_i summing to1 define P_i=∫χ_i g. Exact
\[
 P_i'=-2\nu²\int χ_i|\nabla A|²-2\nu\int χ_i A:A²
 +\int g\,\partial_tχ_i+\int(ug-\nu\nabla g+2\nu A\nabla p)\cdot\nabla χ_i.
\tag{P8}
\]
All moving-zone exchange terms sum to zero. No claim that arbitrary mask boundary terms vanish individually; no new energy debit. Global
\[
 P'=-2\nu²Y-2\nu\int A:A²,\quad Y=\|\Delta u\|₂²=\|\nabla A\|₂².
\tag{P9}
\]
The usual cubic estimate via \(\|A\|₃³\le C X^{3/4}Y^{3/4}\), X=P/ν, optimizes to P'≤Cν^-5 P³. Related periodic extremizing calculations: [Lu & Doering (2008)](https://iumj.org/article/4718/) and [Ayala & Protas (2016)](https://arxiv.org/abs/1605.05742); neither establishes singularity. Their instantaneous optimization is distinct from the dynamical repeated-regeneration question.

## 4. Energy clock instead of external time: what infinite power actually costs

For nontrivial smooth u, P>0 on the considered records. Let e_d=E(0)−E(t), de_d=Pdt. Exact
\[
 \frac{d\log P}{de_d}=\frac{P'}{P²}.
\tag{P10}
\]
If this gain were bounded above by C depending on the initial datum across its maximal prefix, then \(P(t)≤P(0)e^{CE(0)}\), global regularity via enstrophy continuation. More generally finite \(\int(P'/P²)_+de_d\) suffices. **Not proved.** Finite energy alone tolerates an integrable divergent power (e.g. scalar power (T−t)^−1/2), which isn't a proposed PDE solution.

Let I_j=[t_j,t_{j+1}] be first completed doublings P_j→2P_j, m_j^E=∫_{I_j}P=E(t_j)−E(t_{j+1})>0. Keep all returns. The mean gain on the same interval with respect to the energy clock is exactly
\[
 \bar k_j=\frac{\log2}{m_j^E},\qquad \sum_j m_j^E≤E(0). \tag{P11}
\]
A hypothetical finite singularity requires \(\bar k_j→∞\). All trajectories including yojo drops obey this. Under bounded fast record A (X_j=R_j∫Z/ν³ bounded), m_j^E≤Cν⁴/R_j, so \(\bar k_j≥c R_j/\nu^4\). B may have oscillating clock but m_j^E→0 regardless.

A less restrictive target than pointwise P'≤CP²: on infinitely many disjoint dyadic blocks J≤j<2J, prove Σ \bar k_j≤C J² (path constant allowed). Cauchy implies Σ m_j^E≥log2/C on each such block, contradiction with energy. Or any upper k_j with Σ1/k_j=∞ where bound holds. Sparse exceptions cannot be discarded. P11 alone says necessary cost, not a way to bound k_j.

## 5. The gain must be produced in increasingly concentrated deformation zones

Work on \(\Theta_j=\{t\in I_j:P(t)>P_j\}\). By absolutely continuous chain of log_+(P/P_j),
\(\int_{\Theta_j}P'/P=\log2\), with all signed returns above the front. Let \(\gamma_j=\log2/(4m_j^E)\). Split actual global cubic term from P9 at \(|A|=\gamma_j P(t)\) on these times. Since \(|A:A²|≤|A|³\),
\[
 \int_{\Theta_j}\frac{-2\nu\int_{|A|\le \gamma_jP} A:A²}{P}\,dt
 \le 2\gamma_j\int_{\Theta_j}P\,dt\le\tfrac12\log2.
\]
No derivative of this mask; it is a split of a scalar integral, not independently evolved field. Hence
\[
 \boxed{\int_{\Theta_j}\frac{-2\nu\int_{|A|>\gamma_j P} A:A²-2\nu²Y}{P}\,dt
 \ge \tfrac12\log2.} \tag{P12}
\]
All viscosity remains in the same inequality; no ¾D₃ spent. Same high-gradient zones must provide this after the signed cost, not merely have a large maximum. Physical measure on these times by Chebyshev:
\[
 |\{|A|>\gamma_j P\}|\le\frac{1}{\nu\gamma_j²P}\le
 \frac{16(m_j^E)^2}{\nu P_j(\log2)^2}.
\tag{P13}
\]
So the relevant **relative** gradient threshold |A|/P grows at least as 1/m_j^E, and available volume shrinks correspondingly. Under fast A, threshold ≳R_j²/ν³ and volume ≲ν^6/R_j³ (natural length ν²/R_j); includes all A and B clocks without imposing geometry. A bound on volume alone does not exclude it.

The same complete record loss of kinetic energy determines threshold; this is an observation over a record, not a predictive input for a new PDE. Use P8 for actual zone primopredaje, P5–P6 for pressure/flux regeneration, and preceding p3 M5 for corresponding high-speed local pressure after D_hi. Do not equate P12 (gradient production) and M5 (velocity p3 work) or add them as independent prices; both come from one evolution. From prior log-enstrophy inequality \(\int_{I_j} D/\nu²≥37.67223733\) with all returns, linking the energy-clock logarithm to the same signed p3 price. The needed upper remains genuinely dynamical.

## 6. Exact R³ countertest: a universal energy-only quadratic pointwise cap is false

One cannot prove \(P'≤C(E,\nu)P²\) using only instantaneous energy and fixed ν for all legal fields. Construct smooth compact solenoidal initial data with P'>0. Start with periodic trigonometric
\[
 U=(\sin y,0,\sin x-\sin(x+y)).
\]
Per periodic unit volume, direct trigonometric orthogonality gives \(-\langle \nabla U:(\nabla U)^2\rangle=1/4,\ \langle|\Delta U|²\rangle=3\). In fact A32=−cos(x+y), A31=cos x−cos(x+y), A12=cos y, the sole A² nonzero contribution to contraction is A32 A31 A12, whose mean is −1/4. The vector potential \(W=(0,-\cos x+\cos(x+y),-\cos y)\) has curl W=U. Fix nonnegative smooth compact χ not identically zero, and actual R³ datum
\(v_L=\mathcal A\nabla\times[\chi(x/L)W(x)]\).
Divergence zero exactly, smooth, compact. As L→∞, averaging periodic products with slow cutoff yields
\[
 L^{-3}\int -A(v_L):A(v_L)^2\to \mathcal A³\int χ³/4,\qquad
 L^{-3}Y(v_L)\to3\mathcal A²\int χ² .
\]
Cutoff derivative errors O(L^-1) in normalized integrals by Leibniz; averaging finite Fourier oscillations by change x=Ly and Riemann–Lebesgue. Choose \(\mathcal A>12\nu\intχ²/\intχ³\). For all sufficiently large finite L, P'(0)>0 from full NS P9. This legal datum can be used in the full local strong solution; no artificial removal of pressure.

Now fix such v and scale \(v_\lambda(x)=\lambda v(\lambda x)\). At fixed ν, actual NS scaling gives \(E_\lambda=E(v)/\lambda,\ P_\lambda=\lambda P(v),\ P_\lambda'=\lambda³P'(v)\). To fix energy **exactly** to any E_*>0, add a fixed distant compact solenoidal b with scalar amplitude chosen for \(E(b_\lambda)=E_*−E_\lambda\) when λ large, supports disjoint. Both fields are one initial state for full R³ equations. Initial E,P,Y and cubic integral add by disjoint supports. Full pressure has nonlocal influence; its contribution to P' integrates to zero exactly, not imposed zero local pressure. Thus 
\[
 \frac{P'(0;v_\lambda+b_\lambda)}{P(0;v_\lambda+b_\lambda)^2}
 =\frac{\lambda³P'(v)+O(1)}{(\lambda P(v)+O(1))²}\to+\infty .
\tag{P14}
\]
Every initial state has E=E_* with fixed ν. It falsifies a universal instantaneous quadratic power gain cap based on those scalars (also one based on bounded E alone). It does not falsify a path-dependent bound involving the whole initial condition, nor establish any singularity. High initial growth isn't perpetual growth. No numeric fake field or proxy used.

## Status / next target

DOKAZANO P1–P14 as identities, necessary/conditional continuation criteria, and explicit initial countertest respectively. Need establish genuine upper on repeated signed high-gradient production P12 or mean energy-clock slope P11 from evolution P5–P8. Pressure redistribution cannot be arbitrarily tuned; but no proof that it invariably destroys coherence by sufficient amount. The proposed naive pointwise cap based on energy alone is refuted; dynamic cap remains OPEN. Both A and B, no use of ¾D₃.
