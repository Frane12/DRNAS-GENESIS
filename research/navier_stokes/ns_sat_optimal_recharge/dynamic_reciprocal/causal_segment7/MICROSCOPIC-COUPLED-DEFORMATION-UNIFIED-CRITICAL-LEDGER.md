# Microscopic coupled deformation and unified critical ledger (25 December 2026)

**New closed sectors and exact integrated accounting; NOT a proof of global regularity.** Continues WEIGHTED-GEOMETRIC-BRIDGE-VELOCITY-POLARIZED.md and the closest-distance potential/logarithmic power-memory bridge, without re-opening their algebra. The newly controlled source is the actual combined pressure/viscosity force on sufficiently microscopic radii, including arbitrary strong memory with the displayed log² loss. A further moving microscopic subset admits a bound with **no** log loss. At the end one common nonnegative stock, one dissipation partition, all remaining terms, and the precise continuation implication are stated. Smooth unforced solenoidal R³ NS on its existing smooth strip, initially sufficiently regular finite-energy data (e.g. H^m, m sufficiently large). E=||u||²/2, Z=||ω||², A2=||Δu||², M_Z=max_{s<=t}Z(s), L=log(M_Z/Z0), Q=M_Z/Z0>=1. If Z0=0 the finite-energy solenoidal datum is zero and trivial. E'=-νZ. Use proved P0=∫A2/M_Z² <=1/(ν Z0)+C E0/ν^5 and S(T)=∫||u||∞ <=C_{T,u0,ν}(1+L(T)). The letter M below denotes actual pair memory, not M_Z.

## 1. Same local deformation produces the common relative-velocity gradient

Coordinates X=(x+x')/2,y=x−x',rho=|y|,n=y/rho,d=U−V,m=(U+V)/2,q=n·d,w=(|U|+|V|)/2,D=∂t+m·∇X+d·∇y. Let L_U=∇u(x),L_V=∇u(x'), C=(L_U+L_V)/2, B=L_U−L_V. Exactly ∇X d=B, ∇y d=C; ∇X m=C, ∇y m=B/4. The *full* material gradient equations, not prescribed tensors, give
D C=−C²−B²/4−(K_p,U+K_p,V)/2+νΔ_X C,
D B=−(CB+BC)−(K_p,U−K_p,V)+νΔ_X B,
where K_p=∇²p from the actual Poisson solution. The common Laplacian acts on each endpoint exactly. In particular with S_C=sym C,
(1/2)D |B|_F² = −S_C:(BB^T+B^TB)−B:δK_p+(ν/2)Δ_X|B|²−ν|∇X B|².
Trace cyclicity cancels both antisymmetric C contractions exactly; it does not make the strain contraction negative. This is the actual shared deformation/gradient response: the difference of endpoint strains, which enters the polarized common-viscosity square, is driven by the **same mean deformation** that evolves the relative velocity gradient, together with the actual pressure Hessian and diffusion. No universal pointwise direction of feedback follows. At any fixed y an X-high-frequency localization supported |k|>=k0 has ∥∇X B_high∥²>=k0²∥B_high∥². When evolving a moving projector, its time derivative and the transport commutators are retained; this isolated observation is not a second paid dissipation. Regression checks exact B,C trace algebra and the remaining coupled square below.

## 2. A record-dependent microscopic radius from full parabolic dynamics, not an empirical cutoff

We need finite smooth-strip pointwise bounds with explicit powers of M_Z, not a uniform assumed bound of u. Write G_j=||∇^j u||∞ (G0=||u||∞). Then for integer j=0,1,2,3,
G_j(t)<=C_j( ||∇^j u0||∞ + ν^(-(2j+1)) M_Z(t)^(j+1)) <= C_{u0,ν,j} Q(t)^(j+1).
Here is a self-contained smoothing argument for the powers, on the already existing solution. On any interval ending at t let K=C_S sqrt(M_Z(t)), so ||u||6<=K by Sobolev. Choose τ=ε ν³/K⁴, ε fixed sufficiently small for j<=3. If t>=τ, start at t−τ and use the exact projected mild equation. Heat gradient kernels from L^p to infinity have norm bounded C (νr)^(-j/2-3/(2p)) (with Leray projection combined with at least one derivative; this follows by scaling the smooth differentiated heat/Riesz kernel; its decay and L^{p'} bound for p=3,6 follow from the integrable differentiated kernel). The standard Gagliardo–Nirenberg inequality, applied with L6 and highest derivative L∞, gives for m>=1
||∇^m(u⊗u)||6<=C_m ||u||6||∇^m u||∞;
indeed each product of derivatives of orders j,m−j has exponents 6m/(m−j),6m/j, and corresponding powers whose product is exactly K G_m. The m=0 case is direct.

Set X_m(h)=sup_{0<r<=h}(νr)^(m/2+1/4)G_m(t−τ+r). The initial heat contribution is <=C_m K. In the Duhamel integral split at r/2 relative to the evaluation time r. On the first half, put all m+1 derivatives on the heat kernel from L3 to infinity, use ||u⊗u||3<=K²; this contributes <=C_m ν^-3/4 h^1/4 K² to X_m. On the second half put m derivatives on u⊗u and the one heat derivative from L6 to infinity; the time integral is bounded by C_m ν^-3/4 h^1/4 K X_m(h). Since that coefficient <=C_m ε^1/4, take ε small and absorb it, giving X_m(τ)<=C_m K. Substitution yields the stated powers. For t<τ start at zero and use the bounded initial ∇^m u0 plus the full-time product L6 estimate and one derivative heat kernel ∫_0^t(νr)^-3/4 dr; absorb on the same small interval. M_Z(t) is a bound only on the already existing past, so this is not an assumption of existence until a future time. No finite global Lipschitz norm has been assumed.

For q_p=tr((∇u)²) in the Poisson pressure equation, ∥q_p∥1<=Z, ∥q_p∥∞<=C G1², ∥∇q_p∥∞<=C G1 G2. Use the actual pressure Hessian Calderón–Zygmund kernel, its angular cancellation and local delta term: split at radius a=r0/Q, subtract q_p(x) in the inner ball. Then ||K_p||∞<=C(G1²+a G1G2+a^-3 Z)<=C Q^4 (r0 fixed positive). This is an elementary kernel bound on the same smooth strip. Also the earlier exact pressure increment gradient formula (third derivatives of Newtonian G with velocity increments) gives
||∇p||∞<=C (G1² b+G0²/b) for any b>0,
hence <=C G0 G1 by balancing b=G0/G1; zero field handled directly. No external forcing or independent pressure specified.
Full material acceleration mathcal A=−∇p+νΔu thus satisfies
||∇mathcal A||∞<=C Q^4,
||mathcal A||∞<=C(G0 G1+ν G2),  ||mathcal A||₂<=G0 sqrt Z+ν sqrt A2.
The last follows from the L² pressure gradient projection of advective acceleration. Elementary bounded-function finite differences (or GN with L∞ endpoints) yield G1<=C G0^(2/3)G3^(1/3), G2<=C G0^(1/3)G3^(2/3). With G0<=C Q and G3<=C Q^4, these imply
**G0 G1 ||∇mathcal A||∞ +G1²||mathcal A||∞ <= C G0 Q^6 <= C Q^7.**
The pressure part uses G0 G1³, and the viscous part G1²G2<=C G0^(5/3)Q^(16/3)<=C G0 Q^6. All constants depend on initial field, viscosity, fixed physical length r0, not grid or number of records.

## 3. Exact full force on the microscopic sector, including the inherited memory gradient

Retain previous nonnegative polarized stock F_star=(c/3)∫χ H^T Ktilde d, c=3/(8π), H=δh, h(u)=|u|u, M=s^-3 with actual minimum distance s following same labels from zero, beta=M rho³−1, Ktilde=3rho^-3 A+κ M I, κ=1/4. No replacement of pressure, w, or beta. Ktilde<=C M I, H^T Ktilde d>=0. Define the actual combined force density (no separate signs assumed)
F_force=(c/3)[ δ(Dh(u)mathcal A)^T Ktilde d + H^T Ktilde δmathcal A].
It is exactly P_star plus V_star in endpoint form. Because Dh is Lipschitz and ||Dh||<=2G0, |d|<=rho G1, |H|<=2G0|d|, the full force satisfies
|F_force|<= C M rho² [G0 G1||∇mathcal A||∞+G1²||mathcal A||∞] <= C M rho² G0 Q^6.
This is a norm bound AFTER retaining the joint relative and speed-derivative force; the previous signed cubic cancellation remains exact and is not estimated again. On a fixed dyadic shell R_j=2^-j R0 with rho in [R_j/4,R_j], the previous critical power-memory result for the SAME original history gives on beta>=1
M/ell_j(s)^2<=C b_{f_j}²,  ell_j=1+log(R_j/s),
∫∫_{rho<=R_j} b_{f_j}(t)^2<=t C_f E0/ν  (C_f independent of radius).
Choose smooth radial annular partition chi_j>=0 covering a fixed near cutoff chi, supports as above, ∑chi_j=chi, |chi_j'|<=C/R_j. No material history reset between shells. On beta>=1, the absolute force integral multiplied by λ_j=ell_j^-2 is therefore <=C R_j² G0 Q^6 t E0/ν per shell.

On beta<1, Ktilde<=C rho^-3. Instead of any assumed uniform bound on the memory or the speed work, use L² actual endpoint acceleration and the relative-increment inequality ∫|d|² dx<=rho² Z (up to angular constant). For either pressure or viscosity jointly, the integral of the force over rho<=2R is bounded by
C (G0 R+G1 R²) sqrt Z (G0 sqrt Z+ν sqrt A2).
Proof: |δ(Dh A)|<=2G0|δA|+C|d||A_V|; use ∥δA∥₂<=2∥A∥₂, ∥d∥₂<=rho sqrt Z, |d|∞<=rho G1 and integrate the exact endpoint weights rho^-3 in spherical shells. Nonnegative λ_j<=1 or any mask <=1 only decreases this upper bound. With R<=C r0 Q^-3, the expression is <=C(1+sqrt A2/M_Z). Its time integral is uniformly finite by P0 and Cauchy. No assumed D3.

Summing the strong-memory bounds on actual shells with R_j<=C r0 Q^-3 gives ∑R_j²<=C R², hence
∫_0^T |combined force with λ_j on this microscopic sector| (integral of absolute density) <= C_T(1+L(T)).
This uses the proven cumulative speed S(T). If we take the more microscopic radius
**R_*(t)=r0 Q(t)^(-7/2)**,
the pointwise G0<=C Q absorbs the remaining Q^-1; the same full log-weighted force is bounded by C_T **uniformly** independent of L(T), even as M_Z grows without bound. This retains the exact squared-log history loss, not an a priori log-record comparison.

There is also a genuine UNWEIGHTED strong-memory sector. Let ell_j(s) be smoothly extended positive and nondecreasing along closest-distance history, matching the exact formula on s<=R_j. Let ψ_j=ψ(ell_j(s)^2 R_j/R_*(t)), ψ a smooth nonincreasing cutoff equal to one for argument<=1 and zero for argument>=2. On shell support with ψ_j>0, ell_j² R_j<=2R_* and hence R_j<=2R_*. Since ell_j nondecreases along each actual pair and R_* nonincreases with global records, Dψ_j<=0 a.e. This is bookkeeping on a selected sector, NOT a physical brake. On beta>=1 the UNWEIGHTED force times ψ_j is bounded per shell by C Q^7 R_* R_j t E0/ν. Sum R_j<=C R_* over these shells: **the actual unweighted force in this sector has a uniform cumulative energy-clock bound C_T**, with no assumed bound on beta and no lower separation cutoff. This includes arbitrarily large beta as R_j/R_* tends to zero; outside it the corresponding history-loss bound is not removed. Moderate beta part is already bounded as above.

The other exact terms on these sectors also close:
- R_star=(c/3)(1+κ)(D M)H·d>=0, supported on beta=0, M=rho^-3, D M=−3q/rho^4 on new compression records. On rho<=2R, ∫|R_star|<=C G0 G1 Z R² using |q|<=G1 rho and the chord bound ∫|d|² dx<=rho² Z. Uniform integrated on R=R_* and also finite O(1+L) on R=r0 Q^-3. No new record count assumed.
- Annular cutoff term (c/3)(D chi_j)H^TKtilde d, with |D chi_j|<=C G1 on its support. Strong beta and λ_j bound per shell <=C R_j² G0 G1³ t E0/ν<=C R_j² G0 Q^6 t E0/ν; ψ_j unweighted uses ell_j² R_j²<=2R_*R_j, same summation. Moderate beta <=C G0 G1 Z R² after summing. These are actual absolute upper bounds of the drift terms, not dropping them.
- If one separately differentiates a log-weighted microscopic stock, Dλ_j<=0 (ell_j increases only on new compression records) and Dζ(rho/R_*) includes scale contraction and relative drift. With ζ nonincreasing, the scale contraction part is nonpositive bookkeeping; relative drift bounded by C G1 and the same cutoff estimate. In the FULL stock used below all partition derivatives cancel exactly with complementary stock; none is declared physical dissipation.
- In the actual log-weighted viscous source the original joint square and memory-gradient terms have NOT been discarded. For any weight a_j depending on X, the exact integration by parts of the endpoint viscous term equals −(cν/3)∫χ_j [a_j(∑G_j+δQ_h·Ktilde d)+∑(∂X_i a_j)(H_i^T Ktilde d+H^T Ktilde d_i)] with notation from previous polarized note. The endpoint bound just proved bounds this entire combined quantity on that sector, including the cutoff/memory derivative term. One cannot also claim the negative square of the same sector as an unused debit. This proves an actual microscopic joint-source bound, not just memory-stock exposure.

## 4. One partition of ONE nonnegative stock, full ledger including interface terms

Use a fixed physical near radius R0 and exact chi (sum chi_j); no need to move the outer radius. The previously established signed far pressure bound W_far<=C R0^-5/2 sqrt(2E0) Y=:c_far Y, valid for fixed R0 and a finite time upper bound. Y=∫|u|³/3. Use ONE nonnegative stock
S_total=Y+F_star =Y+(c/3)∫ chi H^T Ktilde d,
not Y plus copies of F_geo,F_sep,F_star, or historical derivative potentials. The exact full near cubic pressure kernel has already been canceled in this representation; no re-estimation of it. Earlier alternative log potentials and their derivative/energy bounds supply the estimates above, not new independent stocks or debits.

For each annulus define ζ_j=ζ(rho/R_*(t)) with smooth near cutoff, and μ_j=ψ_j+(1−ψ_j) ζ_j λ_j, γ_j=1−μ_j (here γ_j is the MASK, not a derivative and not the earlier geometric efficacy). Both nonnegative. At current rho in shell support λ_j in (0,1]. μ partitions the closed unweighted sector first, then a log-weighted portion of its complement at ultra-microscopic separation. ALL other pressure/viscosity source is γ. These are source allocations, not extra stocks. They are exact μ+γ=1. If differentiating the corresponding restricted stocks, Dμ+Dγ=0; the full stock is unchanged, so their interface terms cancel. No use of mask contraction as a physical loss. The absolute force, drift and record contributions with μ are uniformly integrable by section 3; overlapping parts are assigned once. R_star on the rest γ has the previously proved further record sector w|d|²/|q|<=κ_env(t,rho), ∫κ_env<=K0, now bounded by K0 Z/4 through the factor 5/2 in the polarized representation. Remove only that portion of γ record, not another copy of R_comp. The open record contribution is γ outside this measurable envelope. No derivative of the record envelope is used because this partitions the source, not a differentiated stock.

Write exact full annular ledger:
S_total'+D3=W_far+∑_j ∫∫[(D chi_j)(c/3)H^TKtilde d+chi_j (r_star+p_star+v_star)],
where r_star=(c/3)(1+κ)(D M)H·d, p_star+v_star=F_force in endpoint form, D3=ν∫ |u|(|∇u|²+|∇|u||²). Allocate μ part of ALL three source terms to the uniform C_micro(T) bound. On γ keep signed cutoff and pressure (not individually forced negative) and the open part of the record. For γ viscosity alone use the earlier exact integration by parts, with its REQUIRED mask derivative and full curvature. To make this explicit let i coordinate of common translation, d_i, m_i, H_i as above; use P_h=(Dh(U)+Dh(V))/2, C_h=Dh(U)−Dh(V), S_h=sym(Ktilde P_h)>=w Ktilde/2. Define
b_i=Ktilde C_h m_i+[(1+κ) (∂Xi M)/2](P_h d+H),
B_i=γ b_i+(∂Xiγ)/2(P_h Ktilde d+Ktilde H).
Here γ=γ_j per shell, and S_h is that previously proved coercive positive matrix. The exact remaining weighted gradient form (after integrating by parts in X, χ_j independent of X) is
G_{γ,i}=γ[2 d_i^TKtilde H_i+(1+κ)(∂Xi M)(H_i·d+H·d_i)]
          +(∂Xiγ)(H_i^TKtilde d+H^TKtilde d_i)
=2γ(d_i+S_h^-1 B_i/(2γ))^T S_h(d_i+S_h^-1 B_i/(2γ))
 − B_i^TS_h^-1 B_i/(2γ)
 + γ(1+κ)(∂Xi M)d·C_hm_i+(∂Xiγ)d·Ktilde C_hm_i.
On γ=0, derivative of nonnegative mask zero a.e.; use the original undivided expression and define this square/remainder as zero there. At w=0 use the prior regularized identities; no singular arbitrary inverse. This re-completion incorporates the exact remaining mask-gradient term, not a silent cancellation. Define Q_remaining=(cν/3)∑∫chi_j sum_i[the positive square above]>=0, plus **signed** remainder V_rem consisting of the negative-square correction with the opposite sign, both signed cross terms with minus signs and −γ δQ_h^TKtilde d. Neither sign nor finite total of V_rem is assumed. The common square is used ONLY on γ, because μ was bounded in original endpoint form. This avoids counting viscosity twice. At pair diagonal the smooth-strip increment bounds justify the fixed radial cutoff limits.

## 5. Explicit weak remainder allocation in THIS polarized representation

This is not adding the old wKd weak mixed estimate to the new cross stock. It is an upper bound of a sub-sector of the exact remaining V_rem, with one critical-dissipation allocation. By Ktilde comparable to M I, S_h>=w Ktilde/2, ||C_h||<=C|d|, ||P_h d+H||<=4w|d|, the square correction and signed cross terms above have total upper bound (before the positive constant cν/3)
C [γ M |d|²/w∑|m_i|² + w|d|²(γ |∇X M|²/M+M |∇Xγ|²/γ)].
Indeed bound |B_i| by C|d|[γ M|m_i|+γ w|∂XiM|+w M|∂Xiγ|], use the inverse bound and one quadratic Young inequality on each of the two cross products. The curvature part |γ δQ_h·Ktilde d|<=C γ M |d|∑(|G_i|²+|H_i|²), with G_i=∂i U,H_i here endpoint gradient ∂i V (not the polarized increment; notation only in this estimate). Thus the signed entire residual is bounded above by the SUM of the two nonnegative densities
A_vel=C γ M (|d|²/w+|d|) (|∇U|²+|∇V|²),
A_mem=C w|d|²[γ |∇X M|²/M+M |∇X γ|²/γ].
All terms in G_γ and curvature remain exact outside their controlled subset. Constants fixed by the explicit coercivity κ=1/4; no data-fitted coefficient.

On any measurable subset where
γ M (|d|²/w+|d|)/min(|U|,|V|) <= rho^-3 e_v(t,rho),
γ|∇X M|²/M+M|∇Xγ|²/γ <=rho^-3 e_m(t,rho),
with radial envelopes satisfying ∫_0^{R0}e_v d rho/rho and ∫_0^{R0}rho e_m d rho sufficiently small explicit constant multiples respectively (depending only on C,c), combine endpoint integration and angular Jensen. For A_vel the angular/Fubini coefficient is <=8π C times ν∫|u||∇u|² times radial integral. For A_mem use w|d|²<=3|δg|²/2, g=√(2/3)|u|^1/2u, and ∫_{S²}∫|δg|²<=4π rho²||∇g||²/3, giving ≤2π C times ν||∇g||² times its radial integral. Use the **exact single critical splitting** D3=D_g+D_c, D_g=ν||∇g||², D_c=ν∫(|u||∇u|²/3+|u||∇|u||²/6). Then D_c>=ν∫|u||∇u|²/3. Choose the respective constants small enough (e.g. after including c/3 require the first radial integral <=1/(32π C c), the second <=3/(8π C c); using larger C if needed) to spend <=D_c/4+D_g/4. No finiteness of D3 assumed: this is absorption on a finite existing strip. The envelopes can be chosen radially decaying, and are a selection of a measurable sector, not asserted globally or a temporal switch. To avoid count duplicating radial annuli at same pair, use ∑chi_j<=1 with the same radial envelopes, or preassign fractions if using different envelopes. Mask derivative included in the second condition. At zero speed or γ=0 keep undivided densities; only assert the mask where divisions valid. Keep exact residual and its sign on the complement, not a new renamed conjecture. This is a genuine weak-part bound in the current representation in addition to the microscopic endpoint-source bound, on disjoint source allocations. 

## 6. Final inequality, explicit uncovered terms, and the actual continuation implication

On any already smooth strip [0,T], let C_closed(t)>=0 be the sum of absolute upper bounds from section 3 on μ force, record and drift, plus the old rest record envelope K0 Z/4. Its prefix integral is bounded by C(T,u0,ν,R0) uniformly in all records, scales and reactivations. The envelope absorption in section 5 uses at most D_c/4+D_g/4 of D3, not D3 plus its components. Define the **actual signed uncovered sum** R_open as:
(1) rest γ exact pressure work p_star (full pressure and speed Jacobian, not an independent field);
(2) rest γ record r_star outside the displayed energy-clock record envelope;
(3) rest γ exact radial cutoff drift Dchi_j;
(4) the signed remaining V_rem outside the weak residual mask of section 5, with ALL memory-gradient/interface, mixed-velocity and curvature pieces; the corresponding nonnegative Q_remaining is kept on the LHS.
If a user wishes to identify microscopic loss separately: exterior of the unweighted ψ mask includes arbitrary larger ell_j than sqrt(2R_*/R_j), and the unremoved portion of the log-weighted micro region is (1−ψ_j)(1−ζ_j λ_j), as well as larger separations. There is NO proven equivalence of ell_j(s) with 1+L on all these pairs. The exact grouping above is the full original signed leftover, not an assumption of its instantaneous positivity or its boundedness.

Consequently the FULL critical inequality in this representation is
**S_total' +(3/4)D3+Q_remaining <= c_far S_total +C_closed(t)+R_open(t).**
S_total>=Y>=0; initial stock finite under the stated smooth finite-energy data. All constants for the PROVED terms are uniform for t<=T_* finite, independent of resolution, number of dyadic shells, memory magnitude and number of passages; dependence only on initial norms, ν, fixed cutoff and selected envelope constants, and finite T_* upper bound. There are no additional kinetic-energy accounts or overlapping weak-sector debits from alternative previous stocks. No future bound on R_open follows from these calculations. In particular the velocity-polarized pressure work and strong remaining viscosity/record drift are not bounded by the signed time-test estimates for wU alone. Thus **the requested uniform full cumulative upper bound is not established yet.**

For clarity, if one actually proved sup_{t<T_*}∫_0^t R_open<=C_* (or a proved shared absorption and bounded integrable coefficient on S_total), then integrating the inequality and Gronwall would yield uniform S_total and ∫D3 on [0,T_*). This is not assuming finite D3. The continuation implication can be derived directly without an endpoint criterion: g=√(2/3)|u|^1/2u, D_g<=D3, Sobolev gives ||u||9³<=C||∇g||². Thus ∫||u||9³ dt<=C/ν∫D3 finite. In the full enstrophy equation
P<=||u||9||∇u||_{18/7}||Δu||₂<= C||u||9 Z^(1/3) A2^(2/3)
(using incompressibility and interpolation between ∇u L² and L6). Young gives Z'+ν A2<=Cν^-2||u||9³ Z. Gronwall gives uniform H¹/enstrophy up to T_*, permitting local strong H¹ continuation (standard local smooth existence time depending on ν and H¹; same energy local estimate). Smooth regularity for positive times then follows from parabolic smoothing. This is a rigorous sufficient route once the real missing uniform estimate is proved; it is not a declaration of regularity. An O(1+L²) upper bound for this DIFFERENT critical source alone would not directly imply uniform D3 or enstrophy; do not identify it with the original J_r criterion without a proven link.

Regressions: 512 exact rational tests of joint C/B Gram and remaining masked square (including mask gradients), plus 128 dyadic partial-sum bounds. These validate algebra, not the unresolved analytic step. No numerical field or physical preokret inferred by this note.
