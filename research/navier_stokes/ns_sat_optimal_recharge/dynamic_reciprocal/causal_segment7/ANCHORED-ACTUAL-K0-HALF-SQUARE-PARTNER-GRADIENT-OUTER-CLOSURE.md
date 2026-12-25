# Outer low-amplitude full-h K0 mixed viscosity: exact half-square partner-gradient decomposition and sublevel audit
25 Dec 2026. **Actual original full-h master new disjoint exterior subshares.** Preserve 3/4 D3, no assumptions of recovery, no use of capped h as full h. Uses existing integral Z and a=A2/M². Full pressure and all other open source terms unchanged.

## 1. Ownership
All new source selections act only on the remaining original full-h Gamma−L and its matching untouched Q coefficient after the earlier micro, weak, velocity cone, relative-cap and matching full-cross, adaptive R_pair/high-speed, R_nu, Wcrit and T_j closures. For fractional ownership let theta_j be the remaining coefficient; each new allocation is theta_j times the exclusive indicator, subtracting earlier allocations once, in the order below. Do not select previous replacement Qstar. Preserve other same pair original components if previously separately allocated. Source partitions do not generate mask derivatives. Original K=kappa I+3nn^T, kappa=1/4, shell weight chi_j rho^-3 and prefactor nu c/3, h(v)=|v|v. Use r=|U|,s=|V|,w=(r+s)/2,d=U−V; gradients a_i,b_i, B_i=a_i−b_i,m_i=(a_i+b_i)/2; S=sym(K(Dh_U+Dh_V)/2)≥wK/2, l_i=K(Dh_U−Dh_V)m_i, Q_i=2(B_i+S^-1 l_i/2)^T S(B_i+S^-1 l_i/2), G_i=Q_i+Gamma_i−L_i, L_i=l_i^T S^-1 l_i/2. All inequalities extend a.e. via Lipschitz Dh at zero, with U=V=0 zero combined curvature. No division in the final mask involving w=0 and d=0.

## 2. New logarithmic relative selector
At each smooth time denote N_nu number of outer dyadic shells r_j>R_nu=(Z+a)/(ZA2)^(3/4), stopped at fixed R0; finite, bounded by C(1+log_+(R0/R_nu)). Define Tlog=(1+a/Z)/(1+N_nu), select |d|²≤w Tlog on untouched complement of previous T_j=(R_nu/r_j)^delta(1+a/Z). Use original direct large-chord estimate or exact fresh small-chord matching half Q replacement as in 8fe62d9c... . Explicit residual per-shell ≤C Tlog Z. Sum at most N_nu such shells gives C(Z+a), independent of N_nu and its time changes. Old geometric threshold may be smaller than log threshold on far shells; no claim nonempty at every time. Same signed half-square ownership unchanged.

## 3. Direct relative-gradient reaction without amplitude truncation
Set beta=|d|/w for w>0, B²=sum_i |B_i|²,m²=sum_i|m_i|². For beta≤beta0<1/2, velocity chord away from zero, difference D²h Lipschitz along chord with const C/w. Exact pure/cross expansion from 26963f0e... gives
Gamma−L >= −C w [beta² (m²+B²)+ beta m B].
Meanwhile Q_i/2=z_i^T S z_i >=(1/2) B_i^T S B_i−(1/4) l_i^T S^-1 l_i >= (w/16)|B_i|²−Cw beta² |m_i|².
Thus select beta≤beta0 and B≥K_* beta m, with fixed beta0 small and K_* large so combined loss ≤w B²/16 (e.g. choose C beta0²≤1/64, C/K_*²≤1/64, C/K_*≤1/64 with enlarged C covering all constants). On this actual gradient-dependent sector G=Q+Gamma−L≥Q/2≥0. Retain half matching Q and drop only controlled joint negative source; no new critical or kinetic budget. Old weak ratio smallness uses tiny radial envelope charged to Dc/4 and old favorable cone uses velocity geometry only; no such overlap selected. This genuine sufficient local condition need not persist through time.

## 4. Stronger half-square self/partner decomposition, algebra
Define own O_i=r|a_i|²+s|b_i|², partner P_i=s|a_i|²+r|b_i|². Claim universally
**G_i−Q_i/2≥c_* O_i−C_* P_i**,
with fixed positive constants for actual K (here c_* is a new generic constant, not old relative-cap constant). Derive first one-endpoint reference. Set V=0,b_i=0,r=1; e=U/r. By U scaling result scales by r. For a variation a=alpha e+z tangential, phi_K(U)=|U| U^TKU has Hess
D²phi_K[a,a]=6k alpha²+8 alpha e^TK z+2z^TKz+k|z|², k=e^TKe.
In e,n plane let x=(n·e)², k=(1+12x)/4,t=(13−12x)/4, off-diagonal b_K with b_K²=9x(1−x), kt−b_K²=13/16, k+t=7/2. Reference Hess G matrix [[6k,4b_K],[4b_K,2t+k]]. S=[[k,3b_K/4],[3b_K/4,t/2]], detS=D/32, D=13−18x+18x²∈[17/2,13]; l=L a, L=K Dh_U/2=[[k,b_K/2],[b_K,t/2]], sym(L)=S. Therefore Q/2=2S+(1/4)L^T S^-1 L. Direct multiplication:
(L^T S^-1 L)_11=13k/(32 detS),
(L^T S^-1 L)_12=39 b_K/(128 detS),
(L^T S^-1 L)_22=13t/(64 detS).
Hence G−Q/2 entries
X=k(4−13/(4D)), Y=b_K(5/2−39/(16D)), Zref=k+t−13t/(8D).
They satisfy X≥(7/2)k, |Y|≤(7/3)|b_K|, Zref≥k+(4/5)t, trace≤33/2. Determinant lower:
(7/2)k²+(14/5)kt−(49/9)b_K²
=(553/90)k²−(833/90)k+637/144
≥637/144−(833/90)²/(4·553/90)>9/10.
Positive diagonal and determinant imply min eigen >= (9/10)/(33/2)>1/20. Out-of-plane tangent has G−Q/2 eigen 2kappa+k−(9/8)kappa≥7kappa/8+k≥1/4 (since S=kappa/2, L=kappa/2). At degenerate n parallel e this formula applies to either tangent. Thus reference G−Q/2≥r|a|²/20 exactly (uniform orientation).

Now with arbitrary V, b_i=0, compare diagonal G−Q/2 to V=0. When s≤r, Dh_V perturb norm ≤2s, S difference O(s), inverses bound C/r and difference ≤Cs/r² by inverse identity. l_i comparison O(s|a_i|), l_i=O(r|a_i|). Expand Q/2=B^T S B+B·l+(1/4)l^T S^-1 l. Every difference ≤Cs|a_i|². G diagonal differs from reference only by −D²h_U[a_i,a_i]·KV, bounded Cs|a_i|². When s≥r, crude absolute bound on G−Q/2 by C(r+s)|a_i|² gives same lower statement after increasing constant. Consequently a_i diagonal ≥r|a_i|²/20−Cs|a_i|². Symmetry gives b_i diagonal ≥s|b_i|²/20−Cr|b_i|². Cross terms of G and Q have bound C(r+s)|a_i||b_i|, by ||Dh_U||≤2r, bounded D²h, ||S||≤Cw, ||S^-1||≤C/w, ||C_h||≤Cw. Split r and s factors before Young, charging <=r|a_i|²/40+s|b_i|²/40 to the *actual* positive reference Hess and C'(r|b_i|²+s|a_i|²) to partner. This proves claim with c_*=1/40 after increasing C_*. No separate D3 budget used; own and partner are terms of the same full G.

This permits two new actual exclusive source allocations:
(i) actual local gradient/speed antialignment P=sum P_i≤(c_*/C_*) sum O_i: G≥Q/2, no RHS debit and retain half matching Q.
(ii) adaptive far radius R_far=min[(sqrt(E) Z/(Z+a))^(2/3),(Z^(3/2)/(Z+a))²] (constant factors absorbed). On actual shells r_j≥R_far use above G≥Q/2+c_* O−C_*P; retain half matching Q, own positive term may safely be retained or dropped only here. Partner budget, no selectors needed for upper estimate:
∫dxdy chi_j rho^-3 |V||grad U|² ≤C min(r_j^-3/2 sqrt(E), r_j^-1/2 sqrt(Z)) Z.
First via convolution kernel L² and ||u||₂, second via kernel L^(6/5) and homogeneous ||u||₆≤C√Z; symmetric V term same. At each t choose smaller branch for R_far; geometric sum for all r_j≥R_far of its corresponding bound ≤C(Z+a). If R_far>R0 no new shells. This can move to finer radii when a/Z large; no assumption on that ratio or universal shell coverage. Old fixed-far and all previous allocations explicitly excluded. These estimates control all local speeds on selected untouched source; applicable to actual remaining low-w. The new positive own Hess share is part of same full Hessian and never counted as independent D3 or added to old Q. Retain exactly at least half matching original Q (not half of an existing retained half). No old square double spent.

## 5. Low-speed local kinetic truncations: exact obstacle to whole outer closure
For r=|u|, moving positive L(t) and Phi_L(r)=r³/3 below L, Lr²/2−L³/6 above, derivative matched at threshold. Exact full NS material transport cancels after space integration:
(d/dt)∫Phi_L +ν∫[min(r,L)|grad u|²+1_{r<L}r|grad r|²]
=−∫(min(r,L)−L)u·grad p +(L′/2)∫(r²−L²)_+.
Pressure constant subtraction uses div u=0. No singular level measure because first derivative matched; cap moving term as displayed. Pressure integrating by parts =∫_{r<L}p u·grad r. Cauchy with actual cap radial dissipation only leaves C_epsilon ∫_{r<L}r p²≤C L E^(1/2) Z^(3/2), not known integrable uniformly. Direct pressure bound C L sqrt(E)||grad p||₂≤C L sqrt(E) M^(1/2)Z^(3/4)a^(1/4) also not proved integrable. Endpoint ≤L E but not bounded if L grows. Normalizing Phi_L/L yields bounded endpoint but only pays sublevel dissipative weight divided by L; multiplying back repeats actual critical weight defect.

Alternative velocity Huber H_L=r²/2 below L, Lr−L²/2 above. Its weighted stock L H_L satisfies exact pressure contribution −L²∫_{r>L}p u·grad r/r², and actual dissipation below L: L|grad u|²; above L: (L²/r)|grad_tan u|² only. Moving threshold term L′∫[H_L+L(r−L)_+]. Crucially pressure is radial grad r, not the above-cap tangential dissipative gradient. Difference L E−∫L H_L=(L/2)∫(r−L)_+² restores complementary radial dissipation and returns original weighted kinetic identity, not free extra budget. Neither cap identity controls full low w with actual time-varying outer Wcrit without additional pressure and moving-cap bounds. These are exact local balances and explicit obstructions, not new open lemmas presented as closure.

## 6. Updated scope
Surviving original full-h mixed residual lies outside all previous shares AND outside the new log selector, actual relative-gradient sector, local own/partner condition and adaptive far radius. In particular its shell r_j>R_nu and r_j<R_far, w<Wcrit_j and |d|²>w max(T_j,Tlog), and fails new gradient/speed conditions. No proof this region is always empty or receives uniformly finite cost. All remaining pressure, geometry and unmatched components preserved with actual signs. No repeated D3 or Q. Global regularity remains open.


## 7. Conservative explicit universal norm constants for own/partner inequality
||K||=13/4, ||Dh(U)||≤2r, ||Dh(V)||≤2s, ||D²h(U)[a,a]||≤3|a|² (similarly V). S norm ≤(13/4)(r+s), S^-1 norm ≤16/(r+s). For b_i=0 and s≤r, comparing S and l to U-only reference,
||ΔS||≤13s/4, ||ΔS^-1||≤(16/r)^2(13s/4)=832s/r²,
||l||≤(13/2)r|a_i|, ||l0||≤(13/4)r|a_i|, ||Δl||≤(13/4)s|a_i|.
Quadratic inverse difference satisfies
|l^T S^-1l−l0^T S0^-1l0|
≤||l+l0||·||S^-1||·||Δl||+||l0||²||ΔS^-1||
≤(507+8788)s|a_i|².
The full G−Q/2=B^T S B+B·l+Gamma−l^T S^-1 l/4 a-diagonal difference is therefore bounded by [13/4+13/4+39/4+(507+8788)/4]s|a_i|²<2500s|a_i|². Here Gamma a-diagonal perturb is ≤3||K||s|a_i|². If s≥r use crude |G−Q/2|≤(13/4+13/4+39/4+169/4)(r+s)|a_i|²≤117s|a_i|²; choose enlarged 3000s|a_i|² covering lost positive reference and all cases. Same for opposite diagonal.

Cross: Gamma contains no cross a_i,b_i exactly. Each of B^T S B and B·l contributes cross ≤(13/2)(r+s)|a_i||b_i|. Writing l=D_i(a_i+b_i), D_i=K(Dh_U−Dh_V)/2, ||D_i||≤(13/4)(r+s); inverse part contributes ≤(1/2)||D_i||²||S^-1|| |a_i||b_i|≤(169/2)(r+s)|a_i||b_i|. Total ≤100(r+s)|a_i||b_i|. Young with own share 1/40 on each r|a_i|² and s|b_i|² gives cross partner loss ≤100000(s|a_i|²+r|b_i|²). Reference own coefficient 1/20 now becomes 1/40; partner total ≤103000. A safe explicit universal result is therefore
**G_i−Q_i/2≥(1/40)O_i−110000 P_i.**
The local partner mask P≤O/4400000 is sufficient to retain matching half Q with no RHS charge. Conservative constants, not sharp measured geometry. Uses no D3.


## 8. Exact adverse instantaneous witness: large relative gradient alone does NOT impose a brake
Take n=e1, K=diag(13/4,1/4,1/4), U=(1,0,0), V=(12,16,0), B=(-1/5,1,0). Along each endpoint assign only z derivative a_z=B/2,b_z=−B/2, other derivatives zero. Thus m_z=0, gradient traces zero and Q_z=2B^T S B. Exact rational calculation:
Dh_U B=(-2/5,1,0), Dh_V B=(104/25,772/25,0), P_h B=(47/25,797/50,0),
B^T S B=2763/1000.
D²h_U[B,B]=(27/25,−2/5,0), D²h_V[B,B]=(233/3125,5694/3125,0), difference=(3142/3125,−6944/3125,0).
Kd=(-143/4,−4,0), Gamma=(1/4)(D²h_U−D²h_V)[B,B]·Kd=−169101/25000.
L=0, Q=2763/500, and **G=Q+Gamma=−30951/25000<0**. Thus even entire exact full Hessian is negative in this common relative-gradient direction, not merely its half-square remainder. Relative-gradient dominance m=0 cannot by itself replace small-beta condition; no universal local sign assumption.

These jets are realizable by actual smooth finite-energy solenoidal R³ initial field: take two points separated along e1 and disjoint balls, each local affine profile v(x)=v0+A x with assigned value and trace-free derivative A (only z column with x,y entries). Vector potential P(x)=−x×v0/2−x×(A x)/3 has curl v, using divergence-free constant/homogeneous-linear identities. Multiply P by compact smooth cutoff equal1 near respective point and take curl; sum patches. This retains both exact local jets, compact support, smoothness and divergence-free condition. Standard local smooth unforced NS solution exists from this datum for fixed nu>0; pressure is that solution's full Poisson pressure. Instantaneous viscous Hessian statement independent of pressure, not a singularity or cumulative counterexample. No assertion unfavorable geometry persists. This verifies why actual outer complement cannot be dropped merely because local relative gradients dominate mean gradients.
