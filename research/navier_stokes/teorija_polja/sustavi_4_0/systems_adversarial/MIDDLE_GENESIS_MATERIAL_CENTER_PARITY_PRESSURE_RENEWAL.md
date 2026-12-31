# GENESIS — exact material-center parity renewal of the odd pressure source

31.12.2026. Follow-up to [odd-source history](MIDDLE_CORE_ODD_PRESSURE_BLOCK_KILLED_HISTORY_GAP.md) and [adaptive local pressure](MIDDLE_GENESIS_ADAPTIVE_ODD_PRESSURE_P3_P4_HOMOTOPY_BRIDGE.md). Full R³, ν>0. One fluid, one actual material center/history, no assumed growing surrounding volume. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## Opposite source depends only on cross-parity interaction

Pick X(t) an **actual material path** with X'=u(X,t), e.g. through a source point of the receiver replay. Set \(v(y,t)=u(X(t)+y,t)-u(X(t),t)\), 
\[
 E(y)=[v(y)+v(-y)]/2,\quad O(y)=[v(y)-v(-y)]/2.
\]
E even, O odd, both solenoidal. Their gradients are odd/even respectively. With A=∇u, q=tr(A²), exact algebra
\[
 q(X+y)-q(X-y)=4\,\operatorname{tr}(\nabla E\,\nabla O).
\tag{MCP1}
\]
Neither pure parity self interaction contributes. The even part of q is tr((∇E)²+(∇O)²); do not infer each trace positive. Same q in O4, not a second pressure model. For fixed physical radius ℓ:
\[
 d_\ell(X)=-\frac1{2π}\int_{|y|<\ell}\frac{y}{|y|³}
 \operatorname{tr}(\nabla E\nabla O)\,dy .
\tag{MCP2}
\]
Sign follows y displacement toward donor from X and factor 1/2 for odd part. For moving radius add exact shell in its evolution as prior O5. This is the odd near pressure from opposite donor sides; all isotropic and same-parity contributions cancel before taking absolute values. A purely odd local affine strain or rotation does not generate this dipole, but exterior can influence later dynamics.

## Full centered evolution and true replenishment mechanism

Subtract material acceleration of X, not ∂t u(X) alone. Then
\[
 \partial_t v+v·\nabla_y v-\nu\Delta_y v
 =-\nabla_y[p(X+y)-(\nabla p(X)-\nu\Delta u(X))·y].
\]
Let p_e,p_o be even/odd parts of the **same** p(X+y), define \(P_o=p_o-(\nabla p(X)-\nu\Delta u(X))·y\) (linear relative-frame term; zero Laplacian, not an arbitrary pressure adjustment). With \(L_o=\partial_t+O·\nabla-\nu\Delta\), exact parity equations:
\[
 \boxed{L_o E+(E·\nabla)O=-\nabla P_o,\qquad
 L_o O+(E·\nabla)E=-\nabla p_e .}\tag{MCP3}
\]
\(-\Delta P_o=2\operatorname{tr}(\nabla E\nabla O)\). Linear/odd relative correction matters even when using local cutoff. Full p_e determines O jointly with E, not independently. Pressure and diffusion at X are not optional. Opposite sampling points X±y are generally not material trajectories themselves; E/O coupling in MCP3 accounts for their drift discrepancy.

The physical mechanism for renewing opposing-source difference is now explicit: O strains/rotates existing even mismatch, E feeds back quadratically on O, and actual local boundary flux redistributes both. The near pressure requires the cross term, so two independently measured magnitudes or pure pressure amplitude alone do not decide its sign.

For smooth even compact cutoff χ(y,t) (can move radius), f=|E|²/2, \(S_O=\operatorname{sym}\nabla O\) and full frame odd pressure:
\[
 \frac{d}{dt}\int χ f
 =-\int χ E^TS_O E-\nu\int χ|\nabla E|²
 +\int f(\partial_tχ+O·\nablaχ+\nu\Deltaχ)+\int P_o E·\nablaχ.
\tag{MCP4}
\]
Proof: multiply first MCP3 by χE, integrate div O,E=0. No boundary pressure disappearance except whole partition sum; χ compact because E may include nondecaying constant −u(X). Positive interior or boundary renewal is possible despite ordinary viscosity. No assuming a fixed sign or that enough outside material must enter. For global exact inversion symmetry about a fixed point with odd initial velocity, uniqueness preserves symmetry and zero center velocity, hence E=0 and the center odd pressure vanishes. Does **not** make a locally symmetric neighborhood dynamically isolated, or prove global regularity of all inversion-symmetric fields.

## Same recent-channel target and how to falsify it

Insert MCP2 directly into the actual gated adjoint recent signed work (O3/O7 or J5/J6), at each measured source point and its real material-center history. Original \(Z\nabla F_K\) and physical q field unchanged. The cross interaction and original diffusion and pressure/transport/receiver terms live in the same record; do not count MCP4 diffusion as a separate debit from D_B. Next test: ∆q by direct A and by 4tr(∇E∇O), then sign-preserving radius integral and same h contraction; separate interior −EᵀS_O E, physical diffusion and all χ boundary loads before time summing. The condition requiring proof is suppression of this *weighted signed* history cross response below c_*/4 on shared late blocks, not merely small unweighted parity norm. No such inequality follows yet. Existing exact odd/sign countertest and actual NEMESIS finite replay remain consistent.

### Optional exploratory spacetime analogy, not a premise

Velocity-gradient decomposition into expansion, shear and rotation is structurally analogous to the congruence of relativistic worldlines and Raychaudhuri's focusing equation. In incompressible flat-space NS expansion is fixed zero, trace law \(0=-\mathrm{tr}A²-\Delta p\); in GR expansion evolves with shear, vorticity, curvature and acceleration divergence, not this incompressible Poisson constraint. No inference of regularity or singularity in one system from the other. See [Mohseni on Raychaudhuri and worldline congruences](https://arxiv.org/abs/1502.07833), [Constantin local pressure formulas](https://arxiv.org/abs/1309.5789). 

**DOKAZANO MCP1–MCP4 on regular prefixes; OPEN** cumulative upper and A/B. No numeric replay of this new parity decomposition yet; no synthetic proxy. ¾D₃ netaknuto.
