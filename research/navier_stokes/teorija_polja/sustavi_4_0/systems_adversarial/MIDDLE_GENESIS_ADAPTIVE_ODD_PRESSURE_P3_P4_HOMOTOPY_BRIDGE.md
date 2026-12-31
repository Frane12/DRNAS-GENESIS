# CORE/GENESIS — redistribution vs sustaining growth: adaptive odd pressure and p4 homotopy

31.12.2026. Priority: actual full 3DNS mechanism of recurrent power growth, not imposed surrounding volume. Baseline a71fc720; independent CORE on aa926ece plus subsequent attachments. Full unforced R³, ν>0. One fluid, one canonical pressure, one energy ledger, no ¾D₃. GLOBAL REGULARITY OPEN.

## 1. Independent CORE status

Two independent CORE reviews of user's supplied derivations and prior main:
- DRNAS_Dot_lokalni_tlacni_rad(1).md (1)–(6) and [O1–O7](MIDDLE_CORE_ODD_PRESSURE_BLOCK_KILLED_HISTORY_GAP.md) PASS, including C^{2,1} gated F_K, pressure odd kernel sign, V F_K=0, finite Λ and actual positive killed adjoint, sharp surface term, three-segment Nash gap, all donor drift and terminal bounds. The Bcal≥Dm proof uses global weighted null identity \(\int r(2a²+3ζ\cdot h+\mathrm{tr}M²)=0\), A in n frame [a,ζᵀ;h,M], tr M=−a. Adding 1/3 of this zero to Bcal−Dm yields nonnegative integrand \(|h|²-a²/3+(4/3)|sym M|²+(2/3)|skew M|²\), since |sym M|²≥a²/2. C5 direct Dm lower gives c_* nν²/2. No reversed use of D≥2Dm. Both A/B.
- Read all six pages DRNAS_Preraspodjela_i_odrzavanje(1).pdf. Independent CORE (1)–(5) PASS. Moving-zone Reynolds boundary includes pressure/traction and relative advective flux; nonmaterial speed zones allowed, pressure work ≠ net kinetic replenishment. F_a=∫[r³/3−ar²/2+a³/6]1_{r>a}, W_a=(r−a)_+u, ∂aF_a=−H_a. Hessian radial 2r−a, tangent r−a, no delta in first derivative due C¹ density. Far forcing =−∇(spherical mean p), magnitude ≤X/(4πR²). When a′=X/(2πR²), Θ=a′H_a−J_a,far≥aa′/2 ∫(r−a)_+≥0. Both viscosities/stores correct. Numerical example in PDF is one full R³ initial snapshot, not reproduced here. 
- Read 12-page DOT_tlak_Gram_trzaj.pdf, independent CORE pp2–3,10–11 and pp4–9,12 PASS. Relative polygon \(47x+93z≤36\), add λ=5/9 of same null identity, coefficients 140/36 and 47/36. Same pressure transport/mixed tensor contraction: symmetric double Riesz operator norm ≤2√2 by heat representation. Max relative constant 
\[
K_{\rm rel}=\frac{\sqrt{9/35}}{3\sqrt3π²}(\sqrt{97/70}+4\sqrt{18/35})^3
=0.6547727551300895,\quad 1/K_{\rm rel}=1.527247418535796.
\]
At x=z=9/35; right polygon branch m(x) concave decreasing and m+6xm′<0, left increasing. Correct Hölder/Young, \(B3²≤(4/3)E B4\). Cell estimate 16000δ(B+X0) via overlap≤2 and maximal norm16, no number-of-levels factor. Exact signed jerk (7) retains parent endpoint. Gram (8) and directional residual factor 2/[7(1+λ)] with λ≤3/4 PASS; conditional expectation in speed strips. Relative proof below, cell (9) with powers 1.8,1.7,√s√B subleading, direct filtered jerk (14) retains signed Ω, no derivative of indicator. Reported PDF torus kinematic checks are not claimed true NS solutions. 
- All necessary statements, no global upper inferred.

## 2. NEW stronger moving p3 gate: retain full sharp c_* rather than 17.95

Use full p3 C5/6 (c_*=37.672237338933...). For a(t),R(t) as in second attachment, exact
\[
 J_{a,<}=F'_a+νD_{>a}+\Theta,\quad \Theta≥0,\quad
 0≤D_3-D_{>a}≤2aX.
\]
If B(t)=E(t)−E_ref>0, \(a=cν³/B,\ R=B/(\sqrt{2πc}ν²)\), so a′=X/(2πR²), aR=ν√(c/(2π)). For any fixed c>0 a finite singular path has B=E−E*, B′=−νX, and \(B(t)≥ν⁴/(C_1X(t))\) by integrating (1/X)'≥−C_1X/ν³ using X→∞, with C_1 from standard cubic enstrophy inequality. Thus over full first n record prefix 
\[
 \liminf_{n→∞}\frac{\int J_{a,<}}{nν³}\ge c_*-2c\log2.
\]
In particular aR=ν (c=2π) raises PDF 17.95015943535 to **28.96189297772**. Fixed c chosen independent of n; no limit-exchange needed.

**Stronger adaptive gate, independently suggested and checked CORE:** set B0=B(s0), \(L=2+\log(B0/B)\), 
\[
 a=\frac{ν³}{B L},\qquad R=\frac{B}{ν²\sqrt{2π(L^{-1}-L^{-2})}}.
\tag{GQ1}
\]
As B↓0, a↑∞, R↓0, a′=ν⁴X/B² (1/L−1/L²)=X/(2πR²). Direct far work still paid by moving threshold, no new physical dissipation. Loss ≤ \(2ν\int aX=2ν³\log(L(T)/2)=O(ν³\log(2+n))\) because log(B0/B(t_n))≤n log2+O(1). The complete energy-constrained prefix gives
\[
 \boxed{\liminf_{n→∞}\frac{\int_{s0}^{t_n}J_{a,<}}{nν³}\ge c_*,
 \qquad
 \liminf_{n→∞}\frac{\int_{s0}^{t_n}\mathcal V_a}{nν⁴}\ge c_*.}
\tag{GQ2}
\]
The same leading constant for ∫νD_>a by C5 and paid log n. \(\mathcal V_a=\inf_\psi\int_{r>a} r²/(2r−a)|p_<-\psi(r)|²\); pressure neutral functions cancel by div u, Cauchy with D_>a and exact Θ yields \(\mathcal V_a≥ν² D_>a+2ν(F'_a+\Theta)\). These inequalities apply to full prefixes; do not claim surplus every late arbitrary block, where endpoint storage matters. Terminal reference B=E−E(T)+ν⁴/X(T) per finite prefix works too; recompute whole prefix, never splice different terminal refs. No uniformity of fixed-path dominated convergence across changing families inferred. Neither the pressure work nor variance is a new independent energy bill.

## 3. Exact cause of different signs, and why the full indirect pressure cannot be removed

For any given time let s(x)=u·f, f=−∇p, and A_±=∫_{r>a}s_±, μ_±=A_±^-1∫_{r>a}(r−a)s_± if nonzero. Then kinetic pressure contribution Φ(a)=A_+−A_− and higher moment J_a=A_+μ_+−A_-μ_-. Φ(a)≤0 with J_a>0 implies A_+≤A_- and **μ_+>μ_-**. Thus a zone can gain a higher moment even while losing net kinetic energy: actual pressure preferentially accelerates its faster velocity levels. This is redistribution, not evidence that more surrounding volume is needed. No inference of indefinite persistence. Apply to full or same near p pressure; their signed sums must match.

Differentiate local odd pressure with moving R(t) using O4/O5:
\[
 {\cal L}d_{R(t)}=\int_0^{R(t)} {\cal L}_x d_q(\rho)d\rho
 +R'(t)d_q(R(t)).
\]
The last moving-radius boundary is mandatory, its sign not fixed by R'<0. It is not physical damping. Full q evolution retains both donor transport velocities, tr(AH_p) and indefinite trace-square viscosity. For varying speed gate F_{p,a} below, time derivative similarly contains explicit a′ derivative; avoid differentiating nonsmooth masks without regularization. In O6 \(D²F_K[b_f,d_\ell]\) is precisely a candidate positive acceleration-regeneration term even with positive viscosity; pressure gradients may align. If direct far work is paid, far pressure must still appear in the full carrier b_f and pressure Hessian H_p in this derivative. 

**Exact legal initial control of that term:** take compact curl equal to \(u^{loc}=A_0(1+x_2,-x_1²,0)\) on B2, q=−4A0²x1, dℓ=(2/3)A0²ℓ²e1 on inner ball, A0>K. Add distant compact horizontal swirl \(w=(∂_2\psi,-∂_1\psi,0)\) radial smooth potential centered at −L e1, disjoint supports. Stress T=∫w⊗w=diag(t,t,0), t>0. Full pressure outside remote support has leading \(p_w(x)=(3\hat z^T T\hat z-\mathrm{tr}T)/(4π|z|³)+O(|z|^{-4})\), z=x+Le1; differentiated remainder O(L^-5), Hessian O(L^-5). At 0, (−∇p_w)_1=3t/(4πL⁴)+O(L^-5)>0. Scaling the amplitude of w so its square/L⁴ is a chosen large constant M gives a prescribed positive leading gradient and Hessian O(M/L), without altering *any* local initial speed, A,q,dℓ, or local support. Center +L e1 reverses gradient. Fix M large to overcome bounded local O6 terms then choose L sufficiently large; at origin and small neighborhood \(D²F_K[b_f,d_\ell]\) can have either sign and dominate other O6 terms (Ldℓ depends on local H_p, O(M/L), local donor drift and local A; higher derivative/diffusion terms fixed). This gives both signs of instantaneous *local* Lf (for fixed K,ℓ)—not of integrated W or long block. Every field is finite-energy smooth compact with full pressure; energy varies with M,L. Direct far term may be bounded over a fixed path, but assuming indirect zero would wrongly eliminate real feedback. Countertest does not refute a cumulative bound along one fixed initial field.

## 4. Independent strong homotopy necessity from disjoint true critical intervals

Use dimensionless ν=1 as DOT PDF. For first nonregular parameter εc, \(s=\log(1/|\epsilon-\epsilon_c|)\), reference U critical solution on its maximal regular prefix, V_s neighboring globally regular paths. Lipschitz initial path L²,L³ and common H. Relative CORE \(K_{\rm rel}=.6547727551\) leads \(\liminf B3/s≥1/K_{\rm rel}\); \(\liminf E B4/s²≥3/(4K_{\rm rel}²)=1.749363508...\). **Stronger result independent of A/B:** choose \(F(t)=8/(9S²)\int_0^t||U||_9³\to∞\), t_n where F=R=2^n, I_n disjoint with F increment R/2. Uniform for s∈[R,2R], reference U until t_n, σ=.9 and K_rel/σ²<5/6 gives sup ||w||3≤Le^-R/6 and ∫D3(w)≤C(1+R)e^-R/2. Error energy Young gives ∫||∇w||²≤Ce^-R/3. Therefore \(e_n=\int_{I_n}||∇U||²,\ \sum e_n≤E\), \(\int_{I_n}||∇V_s||²≤2e_n+Ce^{-R/3}\), and by Minkowski in L³_t L9_x then Sobolev, ∫_{I_n} D3(V_s)≥R/4. Local Cauchy \( (\int D3)^2≤(4/3)(\int X)(\int D4)\) implies
\[
 \sup_{R≤s≤2R} s²/B4(V_s)≤(256/3)(2e_n+Ce^{-R/3}),\quad
 \boxed{\sum_n\sup_{2^n≤s≤2^{n+1}}s²/B4(V_s)<∞,\ B4/s²→∞.}
\tag{GQ3}
\]
No changing witness within these true critical intervals. W4=B4+O(1), so same. DOT cell Z approximates W4 via |W4−Z|≤C_η+η B4, hence same necessity for fixed η<1 or shrinking error choices, and directional Γ≥Z²/B4. Direct j4 filtered jerk: ∫j4=B4−R4(0), off-mask absolute error≤C√τ+θB4, so τ=s⁴ fixed per terminal and θ<1 gives retained signed action diverging faster than s². No spectral gap assumed, no discarded negative work. This gives a sufficient target along one approaching sequence: O(s²) of any one of these true actions contradicts. A choice O(s² log s) on a sequence in **every sufficiently late dyadic s-bin** also contradicts summability (not arbitrary sparse sequence). 

## 5. NEW bridge: the superquadratic homotopy necessity is entirely visible in *local odd pressure and equal-speed channels*, no new Gram probes

For p≥3 use simpler shifted convex moment
\[
 F_{p,a}(u)=\frac1p\int(r-a)_+^p,\quad
 w_{p,a}=(r-a)_+^{p-1}n,\quad
 H_{p,a}=\int(r-a)_+^{p-1}.
\]
Exact full moving test
\[
 J_{p,a,<}=F_{p,a}'+νD_{p,a}+\Theta_{p,a},\qquad
 \Theta=a'H_{p,a}-J_{p,a,>}.
\]
Here \(D_{p,a}=\int_{r>a}[(p-1)(r-a)^{p-2}|\nabla r|²+r(r-a)^{p-1}|\nabla n|²]\). Choose a′=X/(4πR²) (R may depend on t, but fixed at each x) and \(|w_{p,a}|=(r-a)_+^{p-1}\), so |J_far|≤a'H_{p,a}, Θ≥0. Ordinary energy controls moving a over whole horizon when R fixed. For p≥3 compare powers via mean value theorem and use r≤a on excluded set:
\[
 0≤D_p-D_{p,a}≤(p-1)aD_{p-1}.
\tag{GQ4}
\]
At p4, relative bound loss 3a B3. Units ν=1 again. On each regular V_s choose constant radius R=s^-1/2, \(a(0)=s\), \(a(t)=s+(E(0)-E(t))/(4πR²)=O(s)\) from ordinary energy. For s sufficiently large initial F4,a=0 by uniform initial L∞. Since B3²≤(4/3) E B4 and GQ3,
\[
 \int_0^H J_{4,a,<}\,dt≥B4-3\sup a\, B3
 = (1-o(1))B4,\quad
 \boxed{\int_0^H J_{4,a,<}/s²\to+\infty.}
\tag{GQ5}
\]
This is the actual signed near pressure from q-odd increments on high *growing* speed levels, independent of Gram conditioning, retains complete H recovery, all threshold terms and full pressure elsewhere. In physical units same statement after DOT nondimensionalization. Radius and threshold fixed by parameter, not arbitrary trajectory modifications. For weaker B4≳s² alone one could choose a0=s^1/2,R=s^-1/4 to get loss o(B4).

Coarea: with \(\theta_a(r)=(r-a)_+³/r\), \(w_{4,a}=\theta_a(r)u\), so
\[
 J_{4,a,<}=\int_{r>a}(p_<-\psi(t,r))\theta'_a(r)u·\nabla r
 =\int_a^\infty \theta'_a(\lambda)Q_\lambda\Delta p_{<,\lambda}\,d\lambda,
 \quad \theta'_a(r)=(r-a)^2(2r+a)/r².
\]
Here ψ arbitrary speed-level neutral scalar, exact coarea; same genuine pressure, not autonomous truncated flow. Define weighted pressure variance
\[
 {\cal V}_{4,a}=\inf_\psi\int_{r>a}
 \frac{(r-a)^2(2r+a)^2}{3r²}|p_<-\psi(t,r)|² .
\]
Then \(|J_{4,a,<}|²≤{\cal V}_{4,a}D_{4,a}\) by radial term3(r−a)² and |n·∇r|≤|∇r|. Time Cauchy and GQ5 give \(\int {\cal V}_{4,a}≥(1-o(1)) B4\), hence same divergence and dyadic reciprocal summability. This is a new local target: proving only \(\int J_{4,a,<}=O(s²)\) (or \(\int{\cal V}_{4,a}=O(s²)\)) on even one approaching sequence excludes the first critical parameter. It is narrower than entire p4/Gram action. It is NOT proved from energy or the positive history gap. No extra price added. 

## Status and physical next step

CORE verified all stated chains. GENESIS GQ1–GQ5 and exact physically attainable sign feedback provide a sharper common target: high speed, one pressure, its true asymmetric near source, and actual trajectory history. We cannot assert surrounding volume must rise, nor remove its indirect role in geometry. No instantaneous sign cap is valid on all legal data. Still need *cumulative* signed local pressure upper/strict gap on one true sequence, both A/B. ¾D₃ untouched. NEMESIS actual periodic killed-history controls tracked separately; no numeric reconstruction presented as full R³ proof.
