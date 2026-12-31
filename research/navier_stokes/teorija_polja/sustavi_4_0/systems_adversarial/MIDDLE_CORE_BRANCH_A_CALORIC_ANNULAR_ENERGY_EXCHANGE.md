# Branch A — CORE audit of local Poisson renewal and signed annular energy exchange

31 Dec 2026. **Conditional analytic results from full 3DNS in A. A and B OPEN. GLOBAL REGULARITY — OPEN; ¾D₃ untouched.** No new NEMESIS run claimed.

Bases: [outer energy persistence](https://github.com/Frane12/DRNAS-GENESIS/commit/fa739841b3f9244a50afc0b2303ad0ea47e5f0cd), [supplied local renewal proposal](https://github.com/Frane12/DRNAS-GENESIS/commit/0f2fa270008fe0df4c581a9f2480659ea3725ebd), and terminal-ring reduction e4098b6e. Same pressure-selected center, subsequence and full velocity; no artificially isolated donor field.

## 1. Independent desk audit of supplied (1)–(15)

**DOKAZANO under the stated A assumptions.** The mathematical chain checks, subject to the distinctions below. The numerical section is supplied evidence, not a new independent simulation.

- (1): integrate \(Z'/Z^2\le CZ/\nu^3\) from any t in record j to the actual next first hit: \(1/Z(t)-1/(2R_j)\le C m_j/\nu^3\). Thus \(Z\ge c_MR_j\) even after all returns. The minimum time for doubling follows from \(Z'\le CZ^3/\nu^3\), upper duration from m_j and the lower Z; the next entire interval gives the lower bound on T−t even at the last endpoint. Logs of remaining time differ by bounded positive amounts per record.
- (2)–(3): fixed local parabolic past estimates and the uniform gradient L² bound give the required higher derivative and canonical pressure bounds. Derivatives of v, including v_τ and v_ττ, may be controlled in inhomogeneous norms; do not assume v itself globally L² uniformly. The polynomial weights in Π_s and Π_ss are exactly from the scaling derivative y/2·∇. Canonical pressure via q∈L¹∩L∞ or Riesz stress; no free spatial harmonic pressure.
- (5): the concentration contradiction covers the difficult λ_i→0 case. On each compact τ<0 the limit is smooth; at τ=−1 it is globally curl-free, div-free and L⁶, hence zero. Bounded mild uniqueness gives zero for every −1<τ<0. Uniform \(C|\tau|^{-3/4}\) dominates the local cubic velocity and pressure integrals on B₁. The CKN criterion on a cylinder ending at −λ_i/2 (strictly before T) makes the local velocity bounded, whereas (4) and bounded second derivatives force a nearby velocity ≥cη/√λ_i. No regularity at T assumed. [Published criterion (2.14)–(2.15)](https://arxiv.org/pdf/1811.00502#page=6). Greedy disjoint balls yield a finite uniform cover of future event centers. Limit x_* lies in singular set and inherits the lower bound at each fixed prior time. This does NOT guarantee all original event centers approach x_* at the finest event scale.
- (6): multiplying the similarity momentum by V and y/2 gives exactly \((\partial_s+\mathcal L_s)\mathcal B=\Pi_s-|\Omega|^2\). The extra pressure derivative is essential. [Pineau–Vicol (7.7)–(7.8)](https://arxiv.org/pdf/2607.09619#page=25) confirms the underlying algebra; their periodicity is not assumed here.
- (7): adjoint sign is correct: \(\rho_s=\mathcal L_s^*\rho\) and thus conserves mass under backward time; the actual bounded drift plus OU confinement ensures a uniform second moment and a strictly positive ball lower bound after one backward time unit. Test with spatial cutoffs and pass to infinity via the second moment (B and its first derivatives grow at most linearly). Differentiating \(\langle\rho,\mathcal B\rangle\) gives the displayed **positive** vorticity expenditure and bounded Bernoulli endpoints.
- (8)–(10): the error in replacing Π_s by D_dΠ is \(O(dH)\), not a new energy. Subtracting the time mean of ρ loses at most \(2\sup|\Pi|\), because the two time edges each have length d. Uniform d∈[0,d_*] is legitimate after choosing H₀ first and then d_*. For fixed d>0, smooth dyadic inverse-Laplacian kernels have L∞=O(K) and L¹=O(K⁻²); summing both tails and spatial leakage gives a finite signed family at a fixed similarity radius. No identification with the original Hessian dual.
- (11)–(12): local D_dQ=0 in a compactness limit implies exact small-period recurrence on an open cylinder; d=0 first yields any sufficiently small positive d' on a smaller time interval. Spatial analyticity propagates across R³; the time rescaling uses a *fixed* dilation as in (12), so time analyticity holds distributionally after testing q=∂i∂j(v_i v_j). [Dong–Zhang Theorem 3.1](https://arxiv.org/pdf/1907.01687#page=8) applies to bounded mild solutions, not arbitrary weak solutions. The analytic identity extends on τ<0; canonical pressure in L³ removes harmonic differences. This contradicts (8) of the actual limit, whose prior-vorticity condition is inherited. No claim for isolated equal-time pairs or periods >d_*.
- (13): the original q/S_m positive overlap persists on a small fixed cylinder via the previously proved bounded source and kernel time Lipschitz estimates with the two genuine age endpoints. The scale-change Jacobian is \(R_n\sqrt h/\nu^{3/2}\), positive and bounded above/below for fixed terminal L. Multiplying (11) by a positive lower bound of the original product gives (13). Choice of subset may depend on d; no signed correlation of the difference with S_m follows.
- (14)–(15): recentering time (not space) at each earlier unit interval keeps (5) for its whole prior history; the same compactness argument yields uniform positive variation on the ball. Since \(V_++V_-=\int|Q_s|\) and \(V_+-V_-=Q(b)-Q(a)\), (15) is exact. Sign reversal here means derivative variation, not crossing Q=0.

**NUMERIČKI supplied / REFINE.** Arithmetic checks only: −0.01164836447+0.06929041503=0.05764205056, difference from the direct 0.05764204005 is 1.051e−8; 1.03898408887−0.03898397798=1.00000011089. N16→N20 absolute renewal changes by 15.46%, so spatial REFINE remains. The supplied 8 resolutions are not an R³ singular profile and were not rerun by this audit.

## 2. New same-center precursor: surrounding kinetic energy at EVERY earlier similarity scale

Use (5) and the uniform local higher derivative bounds in (2). Let ψ be a smooth cutoff equal to 1 on B_{A₀}, supported on B_{2A₀}. On every allowed earlier slice,
\[
\kappa\le\int\psi|\Omega|^2
=\int V\cdot\operatorname{curl}(\psi\Omega)
\le C\|V\|_{L^2(B_{2A_0})}.
\]
The product derivative on ψ is retained; the second factor is bounded by the fixed slice \(\dot H^2\) and \(\dot H^1\) bounds. Thus \(\int_{B_{2A_0}}|V|^2\ge c>0\). Since \(\|V\|_\infty\le C\), pick d₀>0 sufficiently small to remove at most c/2 energy inside B_{d₀}. We obtain
\[
\boxed{\int_{d_0<|y|<2A_0}|V(y,s)|^2dy\ge c/2.}\tag{A1}
\]
On each actual earlier slice this means, for \(\ell=\sqrt{\nu(T-t)}\),
\[
\int_{d_0\ell<|x-x_0|<2A_0\ell}|u(x,t)|^2dx\ge c\nu^2\ell .
\]
Same center x₀ as the late event, or its fixed accumulation center on the common tail. This is a true lower kinetic-energy requirement in spatial surroundings, not an assertion that the pressure alone produces energy or that the shell is a permanent donor.

## 3. Exact heat-tested energy: the outer component must be SUPPLIED by net signed influx

Now take the same nonzero ancient pressure-active profile U from the preceding outer-energy report, ν=1. Write p canonical, e=|U|²/2, \(F=eU+pU\). We know \(\|U(t)\|_6+\|U(t)\|_\infty\lesssim(-t)^{-1/4}+(-t)^{-1/2}\) with separate bounds \(\|U\|_6\le C(-t)^{-1/4}\), \(\|U\|_\infty\le C(-t)^{-1/2}\); and the uniform weak-L³ bound. In particular \(\|F(t)\|_2\le C(-t)^{-3/4}\) by Calderón–Zygmund \(\|p\|_3\le C\|U\|_6^2\).

Let χ be smooth radial nonincreasing, 0≤χ≤1, equal to 1 on B₁ and supported on B₂. Set \(\phi_K(t)=e^{(-t)\Delta}\chi(\cdot/K)\) for t≤0. It is an exact backward caloric test, \((\partial_t+\Delta)\phi_K=0\). Smooth full NS gives
\[
\frac d{dt}\int e\phi_K+\int |\nabla U|^2\phi_K
=\int (e+p)U\cdot\nabla\phi_K .
\]
All terms finite; standard spatial cutoffs can be removed using U∈L⁶, p∈L³, ∇U∈L² and the Gaussian/Schwartz test. The heat-test boundary contribution of viscosity is included exactly in \(\phi_t+\Delta\phi=0\); viscous dissipation stays on the left. For t=−BK²,
\(\int e\phi_K\le CK^3/(BK²)=CK/B\).
The terminal lower energy is ≥cK/2, so if B is sufficiently large, direct integration yields
\[
\boxed{\int_{-BK^2}^0\int (e+p)U\cdot\nabla\phi_K
\ge c_1K+\int_{-BK^2}^0\int|\nabla U|^2\phi_K.}\tag{A2}
\]
This holds for all sufficiently large K in the same profile. No sign assumed for individual spatial/time contributions. One could also send B→∞: heat kernel bound \(\|\nabla\phi_K(-h)\|_2\lesssim \min(K^{1/2},K^3h^{-5/4})\) and ∥F∥₂ ensure absolute convergence of the signed work, and the old boundary vanishes. We keep B fixed for comparison.

## 4. The necessary exchange lives at comparable radius and EARLIER comparable time

Using \(\|\nabla\phi_K\|_2\le C K^{1/2}\), the last short time portion contributes in modulus at most
\[
 C K^{1/2}\int_0^{\eta K^2}h^{-3/4}dh=C\eta^{1/4}K .
\]
Fix η small enough that this is ≤c₁K/4. Over the remaining h∈[ηK²,BK²], after dilation \(\phi_K(-h,x)=\phi_1(-h/K²,x/K)\), the spatial gradient restricted to \(|x|<\epsilon K\) or \(|x|>AK\) has L² norm ≤K^{1/2}o_{\epsilon\downarrow0,A\uparrow\infty}(1), uniform on that compact h/K² range. The full F L² integral bound then makes the discarded work ≤c₁K/4. Choose ε,A fixed, and write I_K=[−BK²,−ηK²], \(\mathcal R_K=\{\epsilon K<|x|<AK\}\). Exactly on the true field,
\[
\boxed{\int_{I_K}\int_{\mathcal R_K}(e+p)U\cdot\nabla\phi_K\ge c_2K.}\tag{A3}
\]
The weight is inward radial, but the integrand is signed Bernoulli flux; it is not asserted that advective or pressure flux alone is positive. Both retained through the same actual time history.

### 4.1. All important pressure sources can also be chosen at comparable spatial radii

Fix d<ε/2 and D>2A. Split the exact canonical pressure from Riesz stress into sources \(|y|<dK\), \(dK\le |y|\le DK\), \(|y|>DK\). Denote the middle part by p_shell; this is a linear decomposition of pressure of the same velocity, not a new NS solution. For x∈R_K the disjoint pieces have no singular integral across x. The kernel is bounded by C/|x−y|³, and the uniform Lorentz bound gives \(\int_{B_r}|U|²\le Cr\) for every r and time. Then
\[
 |p_{\rm inner}(x)|\le C d\epsilon^{-3}K^{-2},\quad
 |p_{\rm outer}(x)|\le C D^{-2}K^{-2}.
\]
The latter follows by summing dyadic radial shells. Since \(\int_{\mathcal R_K}|U|\le CK²\), \(|\nabla\phi_K|\le C/K\), and |I_K|≤BK², total discarded pressure work is ≤\(C(d\epsilon^{-3}+D^{-2})K\). Choose d,D so this is <c₂K/2. Consequently
\[
\boxed{\int_{I_K}J_K(t)dt\ge c_3K,\quad
J_K(t)=\int_{\mathcal R_K}(e+p_{\rm shell})U\cdot\nabla\phi_K.}\tag{A4}
\]
All omitted actual pressure terms have explicitly bounded error; none was set to zero by definition. The pressure gauge is canonical; a spatial constant must not be added after restricting the signed flux.

For \(E_K(t)=\int_{dK<|y|<DK}|U|²\), the Type-I L∞ estimate gives ∥U∥∞≤Cη/K on I_K (constant depending on η). The middle pressure L² estimate from its stress gives \(\|p_{\rm shell}\|_2\le C K^{-1}E_K^{1/2}\). Cauchy and the velocity cubic term imply
\[
 |J_K(t)|\le C K^{-2}E_K(t)\le C/K .
\]
Thus necessarily
\[
\boxed{\int_{I_K}E_K(t)dt\ge c_4K^3.}\tag{A5}
\]
Additionally there is a set of times of measure ≥c₅K² on which simultaneously \(J_K(t)\ge c_6/K\) and \(E_K(t)\ge c_7K\) (use the upper bound C/K, subtract the times below c₃/[2(B−η)K]). This is an actual common-time signed positive exchange and surrounding kinetic storage, after explicitly bounded pressure tails. It differs from merely observing large local vorticity or pressure.

## 5. Original-field diagnostic and the exact missing bridge

At the pressure-selected x_n,t_n, set ℓ=Kν²/R_n, and return to the physical time window
\[
[t_n-B\ell^2/\nu,\ t_n-\eta\ell^2/\nu].
\]
The dimensionless K is fixed first. Local smooth convergence for n→∞ at this fixed K gives the middle-stress shell calculation (bounded CZ on L² and local compactness); the full pressure convergence uses canonical gauge and uniform gradient/Sobolev control on fixed compact times. Consequently (A4) transfers, along the same active subsequence for every fixed sufficiently large K, to signed physical influx ≥cν²ℓ. Physical energy on the common-time donor shell is ≥cν²ℓ; set of times has measure ≥cℓ²/ν. Then grow K, without recentering or switching paths. These are lower requirements on the actual full 3DNS dynamics, not a simulated removal of zones.

A new **sufficient A-exclusion** would be depletion on a common subchain of expanding radii in that order of limits:
\[
K^{-3}\int_{-BK^2}^{-\eta K^2}E_K(t)\,dt\to0,
\]
or directly \(K^{-1}\int_{I_K}J_K\to0\) (absolute values not required). This is a genuine necessary signed flux chain across all comparable parabolic scales. For K values with successive ratio >√(B/η), the earlier time windows are pairwise disjoint; their normalized signed influx has nonsummable positive cost. **But the original unweighted energy prices are \(\nu²\ell\)** and geometric scales can have summable prices in native units. Ordinary energy cannot yet be used to claim a bound for the normalized sum. (A1) already demonstrates why expecting bare local energy depletion while preserving a strong late source is insufficient; an actual incompatible condition is needed.

The supplied (8),(10),(13) add a compulsory nonstationary pressure source and signed correlation on similarity time windows; (A3)–(A5) supply an earlier signed annular exchange on the same core. We have not proved that the two positive mechanisms necessarily consume incompatible amounts on one common event or that the pressure-only piece has a compulsory negative sign.

**OPEN:** prove failure of the simultaneous positive signed exchange and renewal along infinitely many scales, with full pressure and no double accounting. A, B remain OPEN. No ¾D₃ used.
