# DRNAS — Branch A: exact log 2 threshold and fixed-center terminal Bernoulli budget

31 Dec 2026. **A ONLY. DOKAZANO conditional on a hypothetical A path:** uniform positive *ideal-versus-real* log gap, strong actual terminal L² trace, necessary critical kinetic concentration at a fixed singular center, exact logarithmic weighted-energy growth on EVERY sufficiently long block, sustained signed angular Bernoulli inflow on a fixed relative annulus. **OPEN:** independent upper cap on available ideal production ≤ log 2 per record, or exclusion of the new signed flux necessity. Global regularity OPEN; B deferred; ¾D₃ untouched. No new numerical experiments.

Bases: [G1–G4](https://github.com/Frane12/DRNAS-GENESIS/commit/5dea41dfb92d0c28545fe6e55c22eb6ac315c696), [MA1–MA4](https://github.com/Frane12/DRNAS-GENESIS/commit/b20e8170a590e289ab660e0c677755a98268fd55), [fixed-center precursor (5) and annular work A1–A5](https://github.com/Frane12/DRNAS-GENESIS/commit/a6f607c6ed5f4f65a418038db34dc2996cb35d1c). Keep the actual neforsirani 3DNS history on R³, all returns, canonical pressure and a single kinetic-energy law.

## 1. User's log 2 threshold, with exactly the SAME numerator distinguished

Let \(Z=\|\omega\|_2^2/2\), \(I_j=[t_j,t_{j+1}]\) consecutive first hits of \(R_j,2R_j\), \(Q(u)=Z'=P(u)-\nu\|\Delta u\|_2^2\). A means \(\sup R_j m_j/\nu^3<\infty\), \(m_j=\int_{I_j}Z\); hence \(c_MR_j\le Z\le2R_j\) on the whole interval. The true net log work is exactly
\[
\int_{I_j}\frac{Q(u)}{Z}\,dt=\log2 ,
\]
regardless of intervening negative returns.

For the previously defined ideal aligned magnitude-only budget \(\mathcal B\), (G1) gives
\[
\mathcal B(u)-Q(u)=L_{\rm eig}+\nu D_{\rm dir},\quad
L_{\rm eig}=\int(\lambda_{\max}(S)-\xi^TS\xi)|\omega|^2,\quad
D_{\rm dir}=\int(|\nabla\omega|^2-|\nabla|\omega||^2).
\]
Using (G3) on each actual active stretching cylinder, \(\nu\int_{I_j} D_{\rm dir}\ge\delta_M R_j\). Therefore
\[
\boxed{\int_{I_j}\mathcal B(u)/Z\,dt\ge \log2+\delta_M/2.}\tag{L1}
\]
The upper bound \(Z\le2R_j\) gives the factor 1/2. For the actual frozen high filter \(v_j=P_{>K_j}u\), the absolute error control (25)/low-mode comparison and \(Z\ge c_MR_j\) give
\[
\sum_j\left|\int_{I_j}Q(v_j)/Z\,dt-\log2\right|<\infty .
\]
The same-cylinder high orientation loss in (G4) implies \(\int_{I_j}\mathcal B(v_j)/Z\ge\log2+\delta_M/4-\epsilon_j\) for suitable \(\sum|\epsilon_j|<\infty\). Thus the strict lower gap in the user's **logarithmic** units is proved. To close A by that route, independently prove for the SAME ideal numerator
\[
\liminf_{J\to\infty}J^{-1}\sum_{J\le j<2J}\int_{I_j}\mathcal B(v_j)/Z\,dt\le\log2
\tag{L2, OPEN}
\]
(or on any infinite late blocks whose lengths tend to infinity). Reusing the exact identity for Q as an upper bound for B is invalid. The geometric cost is already included inside Q; it cannot be subtracted twice. MA1–MA4 also prevent asserting that perfect local eigenline alignment necessarily breaks or prevents positive stretching.

## 2. A new cap/contradiction route on the original terminal trace (no ancient-adjoint identification)

For the next proof set ν=1, and shift the hypothetical first singular time T to 0 when convenient. A gives, for \(h=T-t>0\),
\[
\|\nabla u(t)\|_2^2\le C h^{-1/2},\qquad \|u(t)\|_\infty\le C h^{-1/2},
\quad\|\nabla u(t)\|_\infty\le C h^{-1}
\]
on the late tail by the genuine past smoothing argument. Enlarge constants on any fixed earlier compact regular interval [a,t₀].

Write \(N=\mathbb P((u\cdot\nabla)u)\) as the actual projected advective term. Sobolev and Hölder give \(\|N(t)\|_{3/2}\le C h^{-1/2}\). In the exact Duhamel formula from fixed a, heat smoothing into L² on lags <H and into L⁶ on lags ≥H yields bounds \(CH^{1/4}\) and \(CH^{-1/4}\), respectively, since \(T-s\ge t-s\). Same Chebyshev split at H proportional to inverse squared amplitude as in the ancient gate. The initial heat field is uniformly in L³, because u(a)∈H¹∩L². Hence the actual **original** fluid has a uniform \(L^{3,\infty}\) bound for a≤t<T. Finite integration horizon only decreases the estimates.

The exact Duhamel integral up to T exists in L², as \(\|e^{(T-r)\Delta}N(r)\|_2\le C(T-r)^{-3/4}\) is integrable. Splitting at a fixed earlier time and then shrinking the final interval proves \(u(t)\to u_T\) strongly in L². More quantitatively, restart the exact formula at t:
\[
\begin{aligned}
\|u_T-u(t)\|_2
&\le \|(e^{h\Delta}-I)u(t)\|_2
 +C\int_t^T(T-r)^{-3/4}dr\\
&\le \sqrt h\,\|\nabla u(t)\|_2+Ch^{1/4}
\le C h^{1/4}. \tag{L3}
\end{aligned}
\]
Thus u_T∈L²∩L^{3,\infty} by a.e. subsequence and the uniform distribution bound. This is the actual unique terminal trace, not an independently chosen distribution. Strong L² ensures the pre-terminal smooth energy equality and local energy inequality extend to this trace. No smooth continuation follows from (L3).

The earlier local-renewal (5) gives at least one fixed singular accumulation center x_* of late pressure-active events (finite cover at each earlier scale). Use this x_*; do not choose a different center for each radius. For any singular point, in fact,
\[
\boxed{c r\le F_T(r):=\int_{B(x_*,r)}|u_T|^2\le Cr
\quad(0<r<r_0).}\tag{L4}
\]
Upper bound: the uniform weak-L³ ball inequality. For the lower, suppose \(\varepsilon_k=F_T(r_k)/r_k\to0\) along r_k↓0. Set \(L_k\to\infty\) with \(L_k\varepsilon_k\to0\) (e.g. \(\varepsilon_k^{-1/2}\) if nonzero, any diverging sequence when zero), \(\rho_k=r_k/L_k\). Then for each fixed K,
\[
\|\rho_k\,u_T(x_*+\rho_k\cdot)\|^2_{L^2(B_K)}\le L_k\varepsilon_k\to0
\]
eventually. Consider the actual zoom-ins \(U_k(y,\tau)=\rho_k u(x_*+\rho_k y,T+\rho_k^2\tau)\), −1≤τ<0. Each is a weak L^{3,∞} solution in the sense used by Albritton–Barker (energy-class correction to the Stokes evolution, zero initial correction; both original solution and Stokes term are energy-class on its own scaled interval). Initial weak L³ bound uniform by scale invariance. The compactness and terminal-trace convergence in [Albritton–Barker §4, (4.17)–(4.20), Proposition 4.2](https://arxiv.org/pdf/1811.00502#page=10) produce a weak L^{3,∞} limit with terminal value zero, hence bounded near τ=0. But each zoom-in is singular at (0,0), and persistence of singularities (their Proposition 2.3) forces the limit to be singular there. The hypotheses here are the published global weak-L³ compactness, not a local strong-L² convergence assertion used in place of it. Contradiction. Thus (L4). In original units the lower and upper have factor ν².

In particular, at one fixed physical x_* and every sufficiently small radius, choosing \(B_0>2C/c\) gives a genuine terminal annulus with \(F_T(r)-F_T(r/B_0)\ge cr/2\). The terminal trace has logarithmically divergent local L³ and inverse-radius weighted energy, yet finite ordinary L². This strengthens the earlier outer-energy gate of a rescaled ancient limit: no interchange of expanding-radius and record limits is needed.

## 3. Exact relation to the ONE fixed-center weighted energy, for all complete blocks

Still ν=1, define \(r=|x-x_*|\) and
\[
W(t)=\tfrac12\int_{\mathbb R^3}|u(t,x)|^2/r\,dx,\qquad
\mathscr W(\ell)=\tfrac12\int_{r\ge\ell}|u_T|^2/r\,dx .
\]
For ℓ=√h the inner contribution to W is ≤\(C h^{-1}\int_{r<\ell}r^{-1}dx\le C\) from the actual velocity bound. For the exterior, use (L3) and \(\int_{r\ge\ell}(|u(t)|+|u_T|)^2/r^2\le C/\ell\), proved by dyadic shells via the uniform weak-L³ ball bound. Hence
\[
\boxed{W(t)=\mathscr W(\sqrt h)+O(1)}\tag{L5}
\]
with absolute error uniform on the late history. The outside-weight error is ≤\(Ch^{1/4}\ell^{-1/2}=C\) by ordinary L² Cauchy. No differentiation of a moving cutoff in (L5); it is an algebraic comparison at each endpoint only.

The same terminal profile on all radii has annular lower cost c/2 in the unhalved weighted energy for each disjoint multiplicative annulus \(r/B_0<|x-x_*|<r\). Since \(\sqrt{T-t_j}\asymp_M1/R_j\), (L5) implies for ALL sufficiently late j and all L≥1
\[
\boxed{W(t_{j+L})-W(t_j)\ge c_0 L-C_0,}\tag{L6}
\]
and the upper is \(C_1L+C_2\) by the upper ball energy bound. In original units divide W by ν² and use ℓ=√(νh). Constants depend on the fixed path/A bound and center, not j,L. Fix L large enough to get a uniform positive lower per block. This is a genuine *block* lower, stronger than two independent O(log R) upper/lower estimates for W itself.

Now test the exact local kinetic energy equation with the time-independent weight \(r^{-1}\), using \(\Delta(r^{-1})=-4\pi\delta_{x_*}\). For all t<T,
\[
\boxed{W'(t)+\nu\int|\nabla u|^2/r\,dx+2\pi\nu|u(x_*,t)|^2
=\mathcal J(t):=-\int (e+p)\,u\cdot(x-x_*)/r^3\,dx, \qquad e=|u|^2/2.}\tag{L7}
\]
The pressure is canonical; a constant gauge drops globally by incompressibility. Derive first with mollified inverse-radius weight and outer cutoffs, then pass to the limit at any compact smooth prefix. Smoothness near the center permits the delta term and integrability of \(r^{-2}\); at infinity the nonlinear flux is in L² and the exterior gradient of r⁻¹ in L². The weighted diffusion is already the actual physical dissipation with this one test, not a new independent reserve. Combining (L6),(L7) yields on every such block
\[
\nu^{-2}\int_{t_j}^{t_{j+L}}\left[
\mathcal J-\nu\int|\nabla u|^2/r-2\pi\nu |u(x_*,t)|^2\right]dt
\ge c_0L-C_0 .\tag{L8}
\]
A universal o(L) cap on this *same signed* weighted net influx would exclude A. We do not have the cap. The exact weighted budget is not added to the enstrophy budget as independent paid energy.

## 4. The actual shared alignment needed from the surrounding shells

Set ν=1 for estimates. The full Bernoulli flux vector \(F=(e+p)u\) obeys \(\|F(t)\|_2\le Ch^{-3/4}\) by Sobolev and \(p=\mathcal R_i\mathcal R_j(u_i u_j)\) in L³. The canonical pressure bound \(\|p\|_\infty\le C/h\) follows from Newton kernel, \(\|q\|_\infty\le C h^{-2}\) and \(\|q\|_1\le Ch^{-1/2}\), split at radius √h. Thus \(\|F\|_\infty\le C h^{-3/2}\). With ℓ=√h, the parts of \(\mathcal J\) at r<ελ and r>Aλ (λ=ℓ here) have absolute bounds \(C\epsilon/h\) and \(CA^{-1/2}/h\), respectively: the inner integral of r⁻² is O(ελ), and the exterior L² norm of r⁻² is \(C(A\ell)^{-1/2}\). Integrating in actual time, \(\int_{t_j}^{t_{j+L}} dt/h=\log(h_j/h_{j+L})=2L\log2+O(1)\). Choose fixed ε>0 small, A large so these two discarded work terms ≤c₀L/4 for all large L (absorb constant by choosing L₀). Thus the net **signed** flux necessary in (L8) also requires positive flux of at least cL in the moving annulus εℓ<r<Aℓ through that same block.

As in previous A4, pressure sources can further be restricted to \(d\ell<|y-x_*|<D\ell\), d<ε/2 and D>2A. The actual Riesz stress pressure pieces from farther inner/outer sources at any receiver radius in the annulus have bounds \(C(d\epsilon^{-3}+D^{-2})/\ell^2\) from the uniform weak-L³ ball energy. Since \(\int_{\epsilon\ell<r<A\ell}|u|r^{-2}dx\le C\), their total work is at most \(C(d\epsilon^{-3}+D^{-2})\int dt/h\). Choose d,D fixed to retain cL. This is a pressure decomposition of the same true field, not a truncation of its evolution.

### An exact angular covariance on each sphere (all times)

In the same fixed-center similarity variables
\[
s=-\log(h/h_0),\quad y=(x-x_*)/\sqrt{\nu h},\quad
 V=\sqrt{h/\nu}\,u,\quad \Pi=(h/\nu)p,\quad B=|V|^2/2+\Pi .
\]
Here B denotes Bernoulli enthalpy, not the previously used high-storage field or branch B. By div-free smoothness on the entire enclosed ball, \(\int_{\mathbb S^2}V_\rho(\rho,\theta,s)d\theta=0\) at every sphere, with \(V_\rho=V\cdot\theta\). Write \(\bar B(\rho,s)\) for its sphere mean. Direct radial integration gives exactly
\[
 h\mathcal J/\nu^2=-\int_0^\infty\int_{\mathbb S^2}
 [B(\rho,\theta,s)-\bar B(\rho,s)]\,V_\rho(\rho,\theta,s)\,d\theta\,d\rho .
\]
The radial Jacobian cancels the inverse-square weight. The normalization is physical; \(ds=dt/h\). The previous tail estimates, with the *full* B retained, prove for all late blocks L≥L₀
\[
\boxed{-\int_{s_j}^{s_{j+L}}\!\int_\epsilon^A\!\int_{\mathbb S^2}
 (B-\bar B)V_\rho\,d\theta\,d\rho\,ds\ge c_3 L.}\tag{L9}
\]
This is an actual favorable angular **Bernoulli–radial velocity alignment** across the surrounding zones, not merely the vortex/strain angle or q sign. The same full pressure is involved. Both factors are uniformly bounded on the similarity annulus; Cauchy therefore requires
\[
\int_{s_j}^{s_{j+L}}\int_\epsilon^A\int |B-\bar B|^2\ge c_4 L,\qquad
\int_{s_j}^{s_{j+L}}\int_\epsilon^A\int |V_\rho|^2\ge c_5 L .\tag{L10}
\]
Both also remain necessary on a common positive-measure fraction of the window in the sense of the pointwise product: the nonnegative part of \(-(B-\bar B)V_\rho\) has ≥c₃L integral, bounded magnitude and total domain measure O(L). Hence a subset of measure ≥cL has both magnitudes ≥c and the constructive sign. Conditional exclusions: any actual candidate whose normalized radial motion or angular Bernoulli fluctuation vanishes in mean square on a sequence of these SAME center blocks fails (L9). Mean-zero radial flux by itself does not imply zero Bernoulli flux.

## 4.1. Same cylinder: favorable surrounding-zone correlation, nonfrozen Poisson source, and directional loss

Fix one L≥L₀. The normalized duration H_j=s_{j+L}−s_j is bounded above and below by positive constants depending on L. In (L9) remove sufficiently thin strips at the angular-annulus radial boundaries and at the time endpoints; the bounded integrand costs arbitrarily small absolute amounts, uniformly in j. A remaining point satisfies \(-(B-\bar B)V_\rho\ge c>0\). The derivative bounds from the fixed-center similarity analysis (including those for the sphere mean of the canonical pressure) give a fixed spatial radius and time duration such that the same product is ≥c/2 throughout an interior cylinder \(\mathcal C_j\). Its center in y lies in a fixed compact annulus, with the physical x_* kept unchanged.

At x_* the proved precursor (5) transfers onto every sufficiently late earlier similarity slice: a uniform nonzero local vorticity integral on the same fixed ball. Thus the proof of (11) in the supplied local renewal analysis works on *any* fixed cylinder in that late tail, not only the original positive Hessian cylinder. Indeed if \(\int_{\mathcal C_j}|D_{d_j}Q|^2\to0\) for 0≤d_j≤d_* along a subsequence, translate similarity time by the center time and extract a fixed spatial point limit in the compact annulus. The whole-space locally smooth full NS profile in physical frozen units has all necessary past vorticity lower bounds; analyticity in space and time forces a small-period Poisson source on the entire connected ancient time interval, as in (11)–(12), contradicting the signed (8). This gives a fixed positive lower bound on \(\int_{\mathcal C_j}|D_dQ|^2\) for these *same* favorable Bernoulli cylinders uniformly 0≤d≤d_*. There is no inferred sign for \(D_dQ(B-\bar B)V_\rho\).

Independently, if \(\int_{\mathcal C_j}D_{\rm dir}(\Omega)\to0\), the same compactness and analyticity argument as in G3 gives parallel-vorticity lines on a nonzero open patch of a slice (or an identically zero vorticity on the cylinder's open spatial ball). The latter contradicts the inherited (5) by analytic continuation; the former extends a fixed-direction vorticity to R³ and contradicts its L² integrability and divergence-free character. Consequently the same favorable Bernoulli cylinders carry nonzero directional viscosity. In similarity variables \(\tilde Z=\|\Omega\|_2^2/2\),
\[
\int_{\text{physical }\mathcal C_j}\frac{\nu D_{\rm dir}(\omega)}{Z}\,dx\,dt
=\int_{\mathcal C_j}\frac{D_{\rm dir}(\Omega)}{\tilde Z}\,dy\,ds
\]
where on the left \(D_{\rm dir}\) denotes its density. This follows from \(\omega=h^{-1}\Omega,\ Z=\nu^{3/2}h^{-1/2}\tilde Z\) and \(dx\,dt=(\nu h)^{3/2}h\,dy\,ds\). Hence the local normalized loss is bounded away from zero on each such fixed block. It is still the already-counted directional loss, not an extra debit. The important addition is simultaneous actual occurrence: favorable signed inward Bernoulli correlation can be required on a cylinder where the full Poisson profile cannot remain frozen and direction-curvature viscosity cannot vanish. Proving an incompatibility or a common upper cap needs a new signed estimate, not the mere coexistence of these necessary facts.

## 5. What is still the actual problem?

(L1) rigorously supplies Frane's >log 2 lower bound for the ideal numerator. (L2) is still unproved: no substitution of the true-Q identity for \(\mathcal B\), no double-counted orientation viscosity. The new fixed-center trace and (L8)–(L10) give an independent way to falsify A, or to test whether the same adverse geometry and pressure must also sustain the signed angular Bernoulli correlation. We have **not** shown that correlation incompatible with (MA3), (G3) or phase renewal; all must be tracked on the same true evolution, with common spatial masks, pressure and time endpoints. The ordinary finite energy law permits geometrically summable unweighted shell costs even though this inverse-radius weighted signed cost grows linearly per block. No contradiction yet.

NEMESIS should retain actual fixed-center spheres, full pressure (and gauge), all signed angular/timing terms and weighted boundaries, resolution controls rather than imposing a hypothetical T onto a finite smooth run. No new numerics claimed. CORE desk derivation verified algebra and the cited weak-L³ compactness hypotheses. B is deferred. ¾D₃ netaknuto.
