# CORE/GENESIS — odd pressure source, block high-speed history and genuine diffusion gap

31.12.2026. Read all 116 lines of Frane's DRNAS_Dot_lokalni_tlacni_rad(1).md, baseline a71fc720, current verified e6605ae22274920bc39efc3035320c967c5cefae. Companion [joint recent channel](MIDDLE_GENESIS_JOINT_RECENT_HIGH_SPEED_PRESSURE_CHANNEL.md). Full unforced R³ NS. One fluid, all returns, no assumption that surrounding volume must increase or enter the core. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Independent audit of attachment (1)–(6)

(1) PASS: G=2|S|² is the true strain density, globally ∫G=X=||∇u||₂², not pointwise |A|². Prior CORE Dm≤Bcal=∫rG, stronger HY enstrophy log bound yields ∫_B Bcal≥c_* nν²/2 (c_*>37.67223733). Complete first doubling records include signed returns. g_B=m/ν with m=E(t_j)−E(b). 

(2) PASS: K=c_*nν³/(12m), F_K(v)=φ_K(|v|), φ_K=(r−K)_+³/r². Above K, φ'_K=1−3K²/r²+2K³/r³=(1−K/r)²(1+2K/r), φ''_K=6K²(r−K)/r⁴; both zero from below at K. Hessian radial φ'', tangent φ'/r ≥0. Globally C² with locally Lipschitz Hessian (C^{2,1}); no zero-speed division. φ_K≥r−3K exactly. Thus H_B≥c_*nν²/4, with fixed threshold through history.

(3) PASS: V=Λ(1−r²/K²)_+²≥0 and V F_K=0. From L+V acting on F_K(u) and the true killed adjoint, obtain H_B=initial−∫Z∇F_K(u)·∇p−D_B with D_B≥0 exactly (Hessian quadratic times ν). Mass identity ∫Z+∫V Z=remaining receiver mass≤g_B. Future geometry of actual u is unchanged; only test is suppressed. Initial term zero when K>||u(a)||∞. Finite Λ arbitrary and may depend on block; no claim that its choice by itself creates a contradiction.

(4) PASS: canonical q=tr(A²)=|S|²−|ω|²/2, |q|≤|A|², pressure via Newton gradient absolutely integrable near x on smooth prefix. Far gradient ≤P(s)/(4πνℓ²). For ℓ=sqrt(E(a)m/n)/ν², |W_far|/(nν²)≤(4π E(a))^-1∫_{||u||∞>K}P. Fixed finite singular prefix T*: dominated convergence using ordinary ∫P and K→∞. Not uniform over arbitrary changing initial fields. Can even take radius ℓ times α_K^{1/4}, α_K=E(a)^-1∫ gated P→0 (if nonzero), yielding bound O(α_K^1/2). No assumed hard spatial minimum. (5) follows; D_B not subtracted twice.

(6) PASS: -∇p_< is odd spherical source d_q, factor 1/(8π) from opposite orientations. For affine q, d_q=−ρ∇q/3. No radial symmetric component. Exact particularly useful identity:
\[
 G_{<\ell}(z)=\frac{1}{4π}(1/|z|-1/\ell)_+,\qquad d_\ell=-\nabla (G_{<\ell}*q).
\]
G_<ℓ is continuous at ℓ, so first derivative has no surface delta. Newton's spherical averaging gives \(p_< =p-\bar p_\ell\), i.e. the sharp-radius split is exactly same full pressure minus its spherical mean. Distribution \(-\Delta G_< =δ_0-\mu_\ell\), μ_\ell uniform probability measure on sphere radius ℓ. Thus -Δp_<=q−spherical average q. Derivative of sharp kernel in the *next* step has surface term; retain it.

## 2. NEW: high-speed histories have a proved diffusion/absorption spectral gap, independent of geometry

This is additional control beyond the unweighted mass bound. For fixed K and actual time s, high-speed outer set \(\Omega(s)=\{r>K/\sqrt2\}\) has |Ω|≤v_K=4E(a)/K² by ordinary energy. For any f∈H¹, scalar or vector:
\[
 \|f\|₂²\le S_0² v_K^{2/3}\|\nabla f\|₂²+\frac4\Lambda\int V|f|²
\]
since V≥Λ/4 on complement and Hölder+Sobolev on Ω. Let
\(\gamma_K=\nu/(S_0² v_K^{2/3})\), choose **finite** Λ≥4γ_K. Then
\[
 \nu\|\nabla f\|₂²+\int V|f|²\ge\gamma_K\|f\|₂².
\tag{O1}
\]
Uniform on same prefix, no assumptions about connectivity, boundary shape, migrations, strain sign, or growing volume outside. If known actual volume v(s) smaller, get instantaneous γ(s)=min{ν/(S_0² v(s)^{2/3}),Λ/4} and exponential of its integrated value. 

Actual killed scalar transport-diffusion evolution U_V obeys the L² energy law because div u=0, V≥0, so norm contracts by exp(−γ_K(t−s)). The time-reversed adjoint has the same energy bound. Nash smoothing remains valid with V≥0 (L1 sub-Markov), same constants as no V by L1/L2 energy and Sobolev, then duality. Split propagator into three equal age segments, L1→L2, L2→L2 gap, L2→L3:
\[
 \boxed{\|U_V(t,s)^*f\|_3≤C[\nu(t-s)]^{-1}e^{-\gamma_K(t-s)/3}\|f\|_1.} \tag{O2}
\]
No derivative of drift required. This is a genuine heat leakage price of keeping a *test history* inside small high-speed zones, not added physical dissipation or physical killing of particles.

With b=∇p, ||b||3/2≤CX, mass of G receivers g_B=m/ν and |∇F_K|≤1, old signed contribution (absolute) for lag≥τ:
\[
 |W_{\rm old}|\le\frac{C E(a)m}{\nu³\tau}e^{-\gamma_K\tau/3}.
\tag{O3}
\]
Divide by nν², use m/n=c_*ν³/(12K). Take fixed dimensional speed Kref>0 and τ_K=6γ_K^-1 log(2+K/Kref). Then \(|W_{\rm old}|/(nν²)=o(1)\), since γ_K∼ν K^{4/3}/E(a)^{2/3} and exp term (2+K/Kref)^−2. Hence **shorter source age** \(O(K^{-4/3}\log(2+K/Kref))\) vs previous energy-only O(K^-1). This works on a fixed path for A/B and uniform upper E(a) across a compact family (spatial tail still requires separate uniformity).

Conditional A with previously proved RF1/weak L³ bound gives v_K≤C_A K^-3, hence choose finite Λ with γ_K≳_A K² (physical units ν etc), τ_K=O_A(K^-2 log(2+K/Kref)). At natural record speed this is near natural diffusive time. Do not equate this common block K to an individual record R_j without checking m/n. 

The adjoint can be chosen with finite Λ as above; all of attachment identity (3) and D_B remain exact. Old-time and spatial-far estimates also hold together by triangle on the same pair integral, without treating them as separate energy prices. Define truncated recent killed receiver weight; old W_< may differ from full old W by the old far piece, bounded directly by nonnegative absolute far integrand using mass (4). Thus the signed near, recent part minus the **full** D_B still ≥(c_*/4−o(1))nν² on fixed hypothetical path. Cannot replace weighted D_B by a separately charged lower price. Larger Λ does not diminish this necessity; may restrict accessible histories but may also change D_B.

## 3. Full odd-source evolution and genuine sign structure

Set A_ij=∂_j u_i, H_p=∇²p, L=D_t−νΔ. Exact from L A=−A²−H_p:
\[
 F_q:=Lq=-2\operatorname{tr}A³-2\operatorname{tr}(AH_p)-2\nu\sum_i\operatorname{tr}((\partial_i A)^2).
\tag{O4}
\]
The last trace-square is not Frobenius square, may be negative. At fixed x drift and x±ρθ donor, write u±, q±. Then
\[
 L_x d_q(x,\rho)=\frac{1}{8π}\int_{S²}\theta[
 F_q(x-\rho\theta)-F_q(x+\rho\theta)
 +(u(x)-u_-)\cdot\nabla q_--(u(x)-u_+)\cdot\nabla q_+]\,d\theta.
\tag{O5}
\]
Here L acts on each translated field with drift u(x); no donor transport dropped. Integrated dℓ yields Ldℓ. Equivalently kernel Kℓ(z)=z/(4π|z|³)1_{|z|<ℓ}, \(Ld_\ell=K_\ell*F_q+\int K_\ell(z)[u(x)-u(x-z)]\cdot\nabla q(x-z)dz\). If integration by parts is used, term \(\nabla_z K_\ell(u(x)-u(x-z))q(x-z)\) includes the sharp surface correction at |z|=ℓ; contact at origin vanishes with velocity increment. Neither side has fixed sign. Odd difference retained before absolute values.

To pair actual h=Z v_F, v_F=∇F_K(u), write f=v_F·dℓ and full b_f=−∇p. On regular prefix (weak derivatives at r=K by Lipschitz Hessian):
\[
 L f=D²F_K(u)[b_f,d_\ell]
 -ν\sum_i D³F_K(u)[\partial_i u,\partial_i u,d_\ell]
 +v_F\cdot Ld_\ell-2ν\sum_i\partial_i v_F\cdot\partial_i d_\ell .
\tag{O6}
\]
Here D²F≥0 but the first term is **not a negative braking term**; if dℓ=b_f it is nonnegative. Others include real geometry changes and pressure Hessian as O4/O5. V f=0 since v_F=0 below K. Pair (b−s)f with adjoint:
\[
 W_< = (b-a)\langle Z(a),f(a)\rangle+
 \int_a^b (b-s)\langle Z,Lf\rangle ds-
 \int_B (b-t)\langle G,f\rangle dt.
\tag{O7}
\]
Initial term zero on late blocks. Endpoint receiver term is not optional, and the factor (b−s) is exact via L[(b−s)f]. This exposes one common signed time bill using all source positions, actual h and true receiver. No uniform upper for O6/O7 established; in particular taking moduli of each term does not yield needed negative sign. 

## 4. CORE countercheck: instantaneous odd-pressure alignment both signs on legal R³ data

To test a universal local sign assumption, choose χ smooth compact =1 on B2, 
\[
 u_0^{\pm}=A_0\nabla\times(0,0,\chi(x)(x_2+x_2²/2\mp x_1³/3)).
\]
In that ball u0±=A0(1+x2,±x1²,0), solenoidal exactly by curl. At origin r=A0, n=e1; q±=tr A²=±4 A0² x1 throughout ball. For ℓ<1 and x near0, odd source of this exact q is \(d_\ell^\pm=\mp(2/3)A_0²\ell²e1\). Choose any A0>K. The local high-speed pressure acceleration \(\phi_K'(r)n\cdot d_\ell\) takes **both strict signs**, stable at small positive times in genuine full local NS. Reversing sign changes actual deformation, not arbitrary independently chosen pressure. For positive receiver weights (finite Λ and nonzero G on subsequent interval) the local h contraction shares these signs. No additional outside volume is needed to change sign; full p still includes it. This is an exact local countertest, not a proof of either sign for integrated W_< or a long block. Numerical DNS not rerun here.

## Status

**CORE PASS** attachment (1)–(6), O4–O7 exact full-source/receiver identity; new O1–O3 give actual volume-based exponential damping of high-speed test history and sharpen its time localization. A refinement retains prior weak L³ assumption. **REFUTED** universal instantaneous sign of local odd pressure; **OPEN** strict averaged deficit for signed W_<−D_B on same late blocks, even with finite chosen Λ and shorter ages. No claim Λ itself creates deficit; no assumption surrounding fluid must maintain core or enter it. Need test/upper bound on recent directional pressure-Hessian and deformation interactions O6, with receiver endpoint O7. NEMESIS finite simulation not performed, no arbitrary proxy. Both A/B OPEN; ¾D₃ untouched.
