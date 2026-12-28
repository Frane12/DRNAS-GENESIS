# Material regeneration: exact G entropy, geometric defects and continuation threshold
28 Dec 2026. **PROVED exact full-NS identities, geometric family and quantitative necessary singular rate; independently audited by CORE. A nonlinear cumulative upper bound for J remains OPEN.** All estimates use only the same actual unforced smooth finite-energy history on R³, ν>0. No second expenditure of the protected 3/4 D3. The G-entropy and original pressure-memory paths are separate sufficient criteria, not additive dissipation budgets.

## 1. Geometry and exact defect family
Write s=|u|, n=u/s on s>0, d=div n, k=(n.grad)n, r=grad_perp(log s) with perpendicular projection I−n⊗n. Incompressibility yields n.grad s=−sd, and G=(u.grad)u=s²(k−dn). Use the actual cubic physical viscosity
  D0=nu int s(|grad u|²+|grad s|²)
    =nu int [2s|grad s|²+s³|grad n|²].
At each point choose orthonormal coordinates with first axis n and transverse two-plane. The derivative of n takes values in that plane; its restriction to the plane is a real 2x2 matrix B, trace d, with decomposition B=(d/2)I+S0+Omega (symmetric traceless and antisymmetric). Its axial column is k. Define weighted nonnegative integrals T=int s³d², K=int s³|k|², R=int s³|r|², S=int s³|S0|², O=int s³|Omega|², C=int s³ r.k.
  D0/nu=(5/2)T+2R+K+S+O.
The exact identity div k=n.grad d+tr((grad n)^2), and div(s³ n)=−2s³d, give
  int s³ tr B²=−2T−3C,   O−S=(5/2)T+3C.
At zeros use a smooth speed cutoff chi(s/eps) vanishing up to eps, equal one beyond 2eps, and spatial cutoff chi_R. The derivative of the speed cutoff contributes terms bounded by C 1_{eps<s<2eps} s|grad u|², since s|grad n| and |grad s| are bounded by |grad u|. They vanish by dominated convergence. Spatial cutoff terms bounded by C/Rspace int s²|grad u| vanish (u in L4, grad u in L2). Weighted quantities extend by zero on {s=0}; no division by s on its zero set.

Taking an exact convex combination of the two algebraic expressions for D0, completing the same square, for 0≤lambda≤1:
  D0/nu = (5/2)(1+lambda)T + (1−9lambda²/8)K
           +2 int s³|r+(3lambda/4)k|² +(1+lambda)S+(1−lambda)O.
At lambda=0 obtain D0≥nu(5T/2+K). At lambda=2/3 obtain D0≥nu(25T/6+K/2), with exact defect
  D0/nu−25T/6−K/2 = 2 int s³|r+k/2|²+(5/3)S+(1/3)O.
No summing these lower bounds. Optimizer of the lower envelope is lambda=min(1,10T/(9K)) for K>0; when K=0 use lambda=1. This optimizes this family, not a proof of optimality among actual solenoidal fields.
Near equality at lambda=2/3 with defect delta implies |C+K/2|≤sqrt(K delta/2), and hence |5T/2−3K/2|≤3delta+3sqrt(K delta/2), by the exact relation. In particular K≈5T/3 when delta=o(T+K). All necessary equality conditions follow from nonnegative displayed defects; they are not established properties of a singular trajectory. The direct transport geometric integral int |G|²/s=T+K is controlled by this same D0, without extra expenditure.

Countertest to a reverse inequality: let A(y,z), eta(X) real smooth compactly supported, choose nonzero transverse derivative of A_y; u_L=curl(eta(x/L) A(y,z)e_z)=(eta A_y,−eta' A/L,0). After x=L X, n approaches ±e_x wherever the limiting speed is nonzero and the weighted d and k costs divided by L tend to zero; weighted gradients dominated by s|grad u|² on fixed scaled support. But D0/(nu L) tends to the strictly positive 2 int |eta A_y| |grad_(y,z)(eta A_y)|². These are genuine compact solenoidal data and local NS states. D0 is not bounded above by a fixed multiple of nu(T+K); pure transverse amplitude gradients are missed.

## 2. Full material evolution of direction, geometry and G
A_ij=partial_j u_i, Lmat=D_t−nu Delta, D_t=partial_t+u.grad. On s>0,
  Lmat s=−n.grad p−nu s|grad n|²,
  B_n:=Lmat n=−(I−n tensor n)grad p/s
                 +2nu grad(log s).grad n+nu|grad n|² n,
  Lmat d=div B_n−grad s.k−s tr((grad n)^2),
  Lmat k=(B_n.grad)n+(n.grad)B_n+s d k−s(k.grad)n
                 −2nu sum_i (partial_i n.grad)partial_i n.
These are local product and transport-commutator formulas, not uniform bounds; individual n derivatives are not extended by division at zeros.

Set P=Leray, H=P G=G+grad p, Lmat u=−grad p. Direct product rule on G=(u.grad)u gives exactly
  Lmat G=−(u.grad)grad p−(grad p.grad)u−(G.grad)u
           −2nu sum_j,k (partial_k u_j) partial_k partial_j u.
Because div u=div H=0,
  Lmat G=−div T_G,
  T_G=grad p tensor u+u tensor H+2nu A A^T.
The transport deformation −(G.grad)u is essential; omitting it destroys the full equation. All tensor contractions use div on the second index. The Reynolds tensor T=u tensor u obeys
  Lmat T=−grad p tensor u−u tensor grad p−2nu A A^T,
  T_G=−Lmat T+u tensor G.
The latter exact rewriting retains all four sources but does not pay them: inserting it and integrating by parts in time and space recovers the same G entropy identity, not an additional storage with a known upper bound.

## 3. Fixed-b log entropy and exact zero handling
Let b>0 be a fixed reference with units of |G|; g=|G|, e=G/g where g>0, f=log(1+g/b), Phi=(g+b)f−g, psi=f e. At G=0 psi=0; D_G psi has continuous extension I/b, radial eigenvalue 1/(g+b), angular eigenvalue f/g. Thus a C² convex radial entropy on vector G. For smooth solutions finite-prefix integration by parts is justified by smooth cutoffs, Sobolev regularity and integrability of G and its derivatives. Grad G=0 a.e. on its zero set; angular integrands extend there by zero and radial terms have the continuous weak formula. No artificial epsilon in denominators or loss of sign. The exact law is
  d/dt int Phi + D_rad + D_ang = int T_G:grad psi,
  D_rad=4nu int |grad(sqrt(g+b)−sqrt b)|²,
  D_ang=nu int_(g>0) g f |grad e|².
The full material transport cancels only after integrating divergence-free u. Four signed source contractions can be evaluated independently by pairing psi with the four nondivergence terms in section 2; their sum equals the tensor flux expression.
Define J(t)=int_0^t [int T_G:grad psi−D_ang] dt with J(0)=0. Thus
  int Phi(t)+int_0^t D_rad=int Phi(0)+J(t),   J(t)≥−int Phi(0).
J need not be monotone or nonnegative; all past contributions remain.

## 4. Quantitative necessary singular rate; even subsequence suffices
Take sharp scalar Sobolev constant C_S on R³, C_S²=(4/pi²)^(2/3)/3, from Talenti's original inequality (https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf). Let C_P be a finite L³ operator norm bound for the true Leray projection. No assumption of small C_P. On g≥L b for any fixed L>0,
  g≤c_L (sqrt(g+b)−sqrt b)^2, c_L=(sqrt(1+L)+1)/(sqrt(1+L)−1)→1.
The low-speed part g≤L b has L³ norm ≤(Lb)^(2/3)||G||1^(1/3), and ||G||1≤sqrt(U Z) with U=||u||2²,Z=||grad u||2². The ordinary kinetic clock int Z≤U0/(2nu) and finite horizon give a finite integral of this low part, including all off-record intervals. Therefore, for each fixed L,
  int_0^t ||G||3 ≤ C_(data,L)+c_L C_S²/(4nu) int_0^t D_rad
                ≤ C_(data,L)+c_L C_S²/(4nu) J(t),
with initial entropy absorbed in the finite constant. This proves the requested high/low chain.
From the exact unforced equation u_t−nu Delta u=−H and L³ heat contraction,
  ||u(t)||3≤||u0||3+A_H(t), A_H(t)=int_0^t||H||3≤C_P int_0^t||G||3.
The full cubic energy S0=||u||3³/3 satisfies S0'+D0=−<H,|u|u>, since true transport cancels. Integrate with the above mild bound (A_H absolutely continuous):
  S0(t)+int_0^t D0 ≤ S0(0)+int ||H||3(||u0||3+A_H)^2
                  = (||u0||3+A_H(t))³/3.
Thus the third user inequality holds; no independent assumption of bounded L³. The same D0 is used as an upper/lower comparison, not twice in an energy budget.
Finally the exact unweighted enstrophy law Z'=−2<Lu,G>−2nu||Lu||2² and Sobolev interpolation
  |<Lu,G>|≤C_S^(1/3)||u||9 Z^(1/3) A_pal^(2/3), A_pal=||Lu||2²,
give by optimized Young and the radial cubic Sobolev ||u||9³≤9 C_S² D0/(8nu)
  dlog Z/dt≤C_S³ D0/(3nu³).
For actual record M=max_(tau≤t)Z(tau), choose an attaining time and use monotonicity of the integral of the nonnegative D0; no presumed monotonicity of Z. With X=M/Z0:
  int_0^t D0 ≥ (3nu³/C_S³) log X(t).
Combining the chain proves at EVERY t with X>1
  J(t) ≥ [4*9^(1/3)/(C_P C_S³ c_L)] nu² (log X(t))^(1/3) − C_(data,L).
On a hypothetical finite maximal smooth time T*, H1 continuation implies X→∞. First take liminf along any sequence approaching T*, then L→∞ (no uniform bound of the growing low-part constants required):
  liminf J(t)/[nu²(log X(t))^(1/3)] ≥ 4*9^(1/3)/(C_P C_S³)>0.
Consequently a bounded J, a subcube-root J even on one unbounded record subsequence, or a smaller leading coefficient than this explicit one excludes the singular history. This does not prove any such upper bound. The unweighted D0 route is essential for the subsequence claim; a merely global weighted Stieltjes upper estimate from an envelope for J would not itself justify arbitrary isolated subsequences.

## 5. Exact joint angular square and surviving radial flux
Keep the signed tensor before taking norms. On g>0, grad psi=e tensor grad g/(g+b)+f grad e. With Pi_e=I−e tensor e, the exact completed angular square gives
  J'=int_(g>0) [
    (e^T T_G).grad g/(g+b)
    + f/(4nu g) |Pi_e T_G|²
    −nu g f |grad e−Pi_e T_G/(2nu g)|²].
No projection of pressure along e is presumed. In particular
  e^T T_G=(e.grad p)u^T+(e.u)H^T+2nu e^T A A^T.
Since G=s²(k−dn), e.u=−s d/sqrt(d²+|k|²) and |Pi_e u|=s|k|/sqrt(d²+|k|²) on the joint nonzero set. The radial transport part vanishes when d=0; the angular transport part vanishes when k=0. Neither condition eliminates the physical pressure/mixed-viscosity tensor, and neither is dynamically imposed. The remaining unresolved contribution is the JOINT signed radial flux plus positive angular projection remainder minus its actual negative square. At g→0 the coefficient f/g→1/b, not zero. The exact pure shear u=f(y)e_x has G=0 but A A^T nonzero; perturbations with tiny G can leave a nonzero positive completion term while the negative square cancels it. Thus dropping the negative square creates an artificial quartic gradient source even near shear. Compact long-shear localization is compatible with finite-energy data. This illustrates why no uniform bound of the positive square alone from ordinary energy is available; it is not a counterexample to a properly coupled upper J.
Near equality of a geometric D0 bound only imposes the exact defect conditions in section 1. No logical link has been proved from a large J to near equality of those independent lower bounds. In particular a 'no simultaneous saturation' argument without a quantitative transfer from source to deficits would be circular. Full Poisson, projection and temporal evolution remain in the displayed tensor.

## 6. Actual signed adversarial G test, not a finite-time blowup construction
On a 2π-periodic 3D domain, use a planar-in-xy field with Fourier vectors p=(1,0),(0,1),(1,1),(2,1) and coefficients uhat(p)=c_p(-p_y,p_x,0), c=(1,i,1,1), and conjugates at negatives. Exact Gaussian-integer convolution and rational Leray denominators give
  <G, derivative_t^Euler G> = −216/5
with normalized periodic measure, where derivative_t^Euler G=adv(−PG,u)+adv(u,−PG). Sign reversal u→−u gives +216/5. Independent root reconstruction and CORE agreed; exact executable integer script and output are adjacent.
R³ transfer: choose a real nonnegative Schwartz envelope W with compact Fourier support, v_eta=P[W(eta x) u_periodic(x)], using the sign-reversed datum. For sufficiently small eta, its input Fourier patches stay disjoint and away from zero, smooth compact Fourier support implies v_eta is real solenoidal Schwartz. Under x=X/eta each nonzero-center smooth Leray multiplier P(k+eta xi) converges (with derivatives on compact support) to P(k). Products and physical gradients give leading W² G for G_eta and W² N for N_eta=−P G_eta. At zero center the G leading coefficient vanishes (periodic advective mean zero); low projection acts on the O(eta) envelope and remains O(eta) in every fixed 1<p<infty by Riesz boundedness. Thus the cubic-in-u G Euler tangent has W³ times the periodic leading coefficients with vanishing Lp envelope error. Oscillatory nonmatching centers integrate to zero by the Riemann-Lebesgue lemma; resulting limit is
  eta³ <G_eta, derivative_t^Euler G_eta> → (216/5) int_R³ W^5>0.
Fix a sufficiently small eta once, giving an actual finite-energy datum v. For spatial dilation u_L(x)=v(x/L), with fixed nu,b, g_L scales as L^-1 and Euler G tangent as L^-2; viscosity G tangent scales as nu L^-3. Taylor psi(G_L)=G_L/b+O(g_L²/b²) and radial dissipation bound show
  J'(0) = b^-1 <G_v, derivative_t^Euler G_v> + O_data(1/L)+O_data(nu/L)>0
for sufficiently large fixed L. Opposite u sign gives negative leading term. These are genuine local smooth R³ NS solutions, not just arbitrary state derivatives or an averaged model. This rules out universal instantaneous J'≤0. It does NOT rule out a data-dependent cumulative J upper on each one fixed history.

## 7. Tao discrimination and comparison with pressure route
For the actual averaged Tao cascade write u_t+PG−nu Delta u=F, F=C(u,u)−N with N=−PG, div F=0 and <u,F>=0. Then the full modified material transport gains exactly (F.grad)u+(u.grad)F=div(F tensor u+u tensor F). Equivalently T_G is replaced by T_G−F tensor u−u tensor F, and the entropy gains signed −<F tensor u+u tensor F,grad psi>. No cancellation follows from kinetic neutrality. Also u_t−nu Delta u=−H+F, so the crucial original mild L³ estimate needs the additional integral ||F||3, and the cubic energy and enstrophy receive their actual forcing terms. Hence even bounded original physical-G flux in a Tao history would not imply the original continuation chain. No assertion about its J value without those terms. Compare the prior exact actual Tao pressure-memory discrimination e627042.
The earlier Rsharp route uses selective weighted D_h and actual pressure memory; R_net would subtract a rigorously supported additional physical pressure cost. This new independent J route uses an unweighted full cubic D0 and a transport entropy on G, without relying on any proposed pressure coefficient for R_net. Proof of either sufficient upper would suffice, but their estimates must not be added as independent spending of D3. The present report does not verify a newer proposed R_net coefficient nor its upper bound. Numerics can track both with their respective definitions and gates; finite native fields cannot settle either continuum upper. Global regularity OPEN.
