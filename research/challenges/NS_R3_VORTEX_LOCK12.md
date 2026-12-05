# NS R3 VORTEX-LOCK12 — adaptive background removal and self-feeding obstruction

Research-only successor to LOCK11 #244 exact head 8761d5dbd90b9584f19775647d050694e81ddc78. Its arithmetic audit 47500611086 succeeded. Refs #243, #235, #153. Whole-space unforced incompressible NS, fixed nu>0, normalized Poisson pressure, smooth finite-energy prefix on [t0,T), ordinary energy law, standard suitable extension and strong continuation assumptions as in LOCK10. No novelty or universal regularity claim.

## 1. Full pressure-aware cubic flux telescope

Write r=|x-a| and F_a(u)=-int (p[u]+|u|^2/2) u_r/r^2 dx, p[u]=R_i R_j(u_i u_j) with fixed decaying gauge. Define the symmetric-in-first-two trilinear form
 T_a(f,g,h)=-int [R_i R_j((f_i g_j+g_i f_j)/2)+(f.g)/2] h_r/r^2 dx.
F_a(u)=T_a(u,u,u). If u=v+w, exact telescoping gives
 F_a(u)-F_a(v)=T_a(w,u,u)+T_a(v,w,u)+T_a(v,v,w).
All pressure-source and transport couplings are retained. The final slot term is necessary; bounding only mixed pressure sources is insufficient.

For smooth finite-energy fields with w in L-infinity and u,v in H1, there is a finite universal C, independent of a, such that
 |F_a(u)-F_a(v)| <= C ||w||_infinity (||grad u||_2+||grad v||_2)^2.
Proof: when w is in either of the first two slots, use Cauchy in L2(r^-2 dx), boundedness of double Riesz transforms in that weighted space (power -2 is strictly in (-3,3), the A2 range), and ||w f/r||_2<=||w||_infinity ||f/r||_2. The translated Hardy inequality ||f/r||_2<=2||grad f||_2 bounds both remaining factors. For the final slot, use r^-2 in weak L^(3/2) with uniform norm in a, Lorentz Holder, Riesz-transform boundedness on L^(3,1) by real interpolation of strong Lp estimates, and the sharp-index Sobolev embedding dot H1 into L^(6,2). Thus
 |T_a(v,v,w)|<=C||w||_infinity ||p[v]+|v|^2/2||_(3,1)
 <=C||w||_infinity ||v||_(6,2)^2 <= C||w||_infinity ||grad v||_2^2.
The Lorentz indices satisfy 1/3=1/6+1/6, 1=1/2+1/2 and 1=1/3+2/3 with second-index reciprocal 1=1+0 for pairing against weak L^(3/2). These are standard weighted CZ, Hardy, Lorentz Holder and Sobolev results, not estimates of pressure by a local scalar pressure model. E.g. Sobolev-Lorentz embedding: https://doi.org/10.1515/acv-2026-0046, Theorem 3 (apply to compact approximants on expanding domains, or classical whole-space Riesz-potential proof); J. Peetre, Espaces d'interpolation et theoreme de Soboleff, Ann. Inst. Fourier 16 (1966) 279–317; Muckenhoupt weighted singular-integral theory. The same proof works for the backward heat Newton flux of LOCK03 because |grad phi|<=r^-2. No derivatives of w in time enter this algebraic identity.

## 2. Adaptive shrinking spatial smoothing with finite mixed budget

Let E0=||u(t0)||_2^2/2, G(t)=||grad u(t)||_2^2, H(t)=int_t^T G(s) ds, H0=H(t0). H0<=E0/nu, H is absolutely continuous, H'=-G a.e., and H(t)->0. The case H0=0 is trivial (u=0). Set tau0=T-t0, choose b0>0, and define
 b(t)=b0 max(((T-t)/tau0)^(1/4),(H(t)/H0)^(1/3)).
For t<T this is positive, b(t)->0 and b(t)>=b0 (H/H0)^(1/3). The scale is a diagnostic for a hypothetical terminal time, not a prospective algorithm using known future energy. Let w(t)=g_b*u(t), v=u-w, g_b(x)=b^-3 g(x/b) for a nonnegative smooth Gaussian of unit integral. Both fields are solenoidal; w is a smooth spatial average, not a physically disjoint exterior fluid or a separately assumed NS solution. Young gives
 ||w||_infinity <= ||g||_2 b^-3/2 sqrt(2E0),
 ||grad v||_2 <= 2||grad u||_2.
Then the full mixed flux bound gives, uniformly in a,
 int_t0^T |F_a(u)-F_a(v)| dt
 <= C_g sqrt(E0) int_t0^T b(t)^-3/2 G(t) dt
 <= 2 C_g sqrt(E0) b0^-3/2 H0 < infinity.
Indeed on H>0, int H^-1/2 G dt=2 sqrt(H0), by the chain rule with positive regularization and monotone convergence. On H=0, G=0 a.e. No claim is made that b can shrink at an arbitrary prescribed speed. This bound holds even if w grows without a uniform bound as t approaches T. It depends only on ordinary energy for its numerical upper bound (H0<=E0/nu), but choosing the scale itself uses the actual future dissipation. Both sides of the integrated estimate have physical units of nu^2. Under NS scaling b0 scales as length, E0 and H0 as lambda^-1, and the bound is invariant.

## 3. Exact reduction of the global gate

For every fixed center a, the cumulative signed original feed and cumulative signed residual self-feed differ by an absolutely convergent integral, uniformly bounded over centers. Thus a singular center must have
 lim_{t up T} int_t0^t F_a(v(s)) ds = +infinity
 by LOCK10. Conversely, if liminf of that residual signed cumulative feed is finite at EVERY fixed center, LOCK10 yields global strong continuation (via weighted energy, CKN one-point criterion and exterior integrability/compact covering). Reference for CKN criteria: Lei and Ren (2024), https://doi.org/10.1016/j.aim.2024.109654, Theorems 5–6. This is a reduction, not a proof of the residual bound. No NS PDE is assigned to v; in particular differentiating v and omitting terms from the time-varying filter would be invalid. All residual interactions remain. 'Self-feed' refers to T(v,v,v), not an isolated autonomous vortex.

## 4. Adverse control and next frontier

The LOCK10 contracting balance countercontrol already has ordinary energy identity, normalized pressure and one-center weighted energy balance, but violates momentum (nonzero exterior pressure quadrupole). For that family, H(t) is proportional to sqrt(T-t), so the new b(t) decays as (T-t)^(1/6) (up to constants near T), while its velocity support scale ell decays as sqrt(T-t). Hence b/ell tends to infinity. Its total signed F_0 integral diverges; the mixed contribution is nevertheless absolutely integrable by the preceding estimate, so the residual self-feed diverges. Equivalently, rescaling to ell, the smoothed compact prototype tends to zero in L3 by ||g_(b/ell)*w_proto||_3 <= C (b/ell)^-2 ||w_proto||_1. This countercontrol is NOT an NS trajectory and is not a counterexample to regularity. It shows that the new reduction plus energy/Poisson/one-center balance alone does not close the residual bound. Need an additional dynamical estimate from full momentum that prevents self-regeneration in v, even as the scale b tends to zero. Do not equate spatial smoothing with a proof of geometric isolation or assume the residual is close to a special swirl class. No new standalone campaign or change to main, active registry, scheduled orchestrator or existing certificates.

## 5. Executed checks and status

Executed exact BigInt JavaScript checks before committing: {"cubic_telescopes":512,"nonzero_omitted_slot_controls":512,"adaptive_tail_budget_fixtures":512,"scope":"finite algebra and exact scalar integrals; not pressure estimates or NS trajectories","native_CORE":"NOT_RUN","global_regularity":"UNKNOWN"}. The pressure-slot checks use an arbitrary linear tensor-to-scalar map to check exact cubic expansion, not a numerical Riesz solver. Adaptive tests check exact scalar integration and endpoint bounds on H segments. These are arithmetic checks, not a proof verifier for the analytic inequalities or a fluid evolution. Reproduce node research/challenges/ns_r3_vortex_lock12.js. Independent analytic review and exact-head CI pending at creation. Native CORE NOT_RUN; universal regularity UNKNOWN.