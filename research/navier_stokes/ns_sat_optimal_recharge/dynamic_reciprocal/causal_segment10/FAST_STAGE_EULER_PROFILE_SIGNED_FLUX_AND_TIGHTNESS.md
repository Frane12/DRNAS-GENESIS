# Fast-stage spatial compactness: positive signed flux survives in an Euler profile
28 Dec 2026. **Conditional continuum theorem (actual same-history 3DNS stages satisfying the stated scale and palinstrophy gates). Not a global regularity proof.** Related to FAST_ORTHOGONAL_GROWTH_LERAY_RESIDUAL_PARITY_OBSTRUCTION.md. The proof does not use or independently certify Codex's inaccessible local lower-bound/atom proof. No new simulation or master dissipation debit.

## 1. Hypotheses, distinct from a scalar growth hypothesis

Let u be one smooth finite-energy unforced solenoidal R^3 NS history with fixed nu>0, L=-Delta, U=||u||_2^2, Z=||grad u||_2^2, A=||Lu||_2^2. Consider a sequence of actual complete first-record doublings with M_j->infinity, endpoints a_j,b_j, Z(a_j)=M_j, Z(b_j)=2M_j, Z<=2M_j throughout I_j=[a_j,b_j]. Let Delta_j=b_j-a_j. For some p in [3/4,1), suppose actual dimensional scales (relative to fixed reference units) satisfy
  K_j comparable to M_j^(2p-1),
  Delta_j comparable to M_j^(1-3p),
  sup_{I_j} A <= C_A M_j K_j^2.
The last bound is a scale-specific stronger assumption than the general cubic record barrier. These gates are NOT consequences here of P_j comparable to M_j^p alone. In particular do not replace the independently observed palinstrophy by an effective regenerated frequency. If the scales differ or fragments live at smaller scales, this theorem does not apply as stated.

Define on 0<=s<=1
  V_j(y,s)=K_j Delta_j u(y/K_j,a_j+Delta_j s),
  pi_j(y,s)=(K_j Delta_j)^2 p_NS(y/K_j,a_j+Delta_j s),
  epsilon_j=nu K_j^2 Delta_j.
Translations of y will be made below, only for the analysis (the original physical history never restarts).
Then V_s+Pi[(V.grad)V]=epsilon_j Delta_y V with exact full Leray pressure; epsilon_j ~ M_j^(p-1)->0.
  ||grad V_j||^2 = K_j^3 Delta_j^2 Z,
  ||L_y V_j||^2 = K_j Delta_j^2 A,
  ||V_j||^2 = K_j^5 Delta_j^2 U.
The first two are uniformly bounded, and ||grad V_j(1)||^2-||grad V_j(0)||^2 = K_j^3 Delta_j^2 M_j >= c_0>0. The rescaled global kinetic energy is bounded for p=3/4, but may grow as M_j^(4p-3) for p>3/4. The following extraction uses homogeneous gradient bounds, not a rescaled energy bound.

## 2. A fixed positive, translation-invariant, signed frequency flux

Choose one smooth function psi(lambda) with 0<=psi<=1, equal to 1 for 0<=lambda<=R, zero for lambda>=2R. Set m(lambda)=int_0^lambda psi(r) dr. Here lambda=|k|^2 in RESCALED units. Define
  E_m(V)=int m(|k|^2)|Vhat(k)|^2 dk = int_0^infty psi(r) ||P_{|k|^2>r} V||_2^2 dr.
m is nonnegative, nondecreasing, m<=lambda, bounded, and m(lambda)^2<=C_R lambda. This is a fixed weighted aggregate of genuine high-pass kinetic energies, not an arbitrary new physical storage account. In particular E_m is finite for dot H^1 fields by the spectral inequality, even if they are not in L^2.
Because
  0<=||grad V||^2-E_m(V)<=int_{lambda>R} lambda |Vhat|^2 <= ||LV||^2/R,
a sufficiently large fixed R (using only the uniform bounds and c0) gives E_m(V_j(1))-E_m(V_j(0))>=c0/2. With N(V)=-Pi[(V.grad)V],
  dE_m/ds=2<N(V),m(L)V>-2epsilon_j <LV,m(L)V>.
Consequently, for the integrated **signed** transfer
  F_m(V):=-2 int_0^1 <(V.grad)V,m(L)V> ds,
one has F_m(V_j)>=c0/2. The viscous term is nonnegative when moved to the left; no dominance or separate dissipation budget is assumed. The identity retains every triad, real complex phase and pressure projection. A pointwise sign of any individual triad is NOT asserted.

## 3. Local compactness and complete NS-to-Euler limit

The homogeneous 3D Sobolev and Fourier split give
  ||V_j||_6 <= C||grad V_j||_2,
  ||V_j||_infty <= C||grad V_j||_2^(1/2)||L V_j||_2^(1/2).
Thus ||(V_j.grad)V_j||_2 and ||partial_s V_j||_2 are uniformly bounded (the projected equation and epsilon_j->0 give the second). For any sequence of centers y_j, on bounded spatial sets V_j(y+y_j,s) is bounded in H^2, its time differences in L^2 are O(|s-s'|), and interpolation plus local compact embedding gives, after subsequence, strong convergence in C([0,1];H^r_loc) for every fixed r<2. Take 3/2<r<2 for local uniform velocity convergence. The limit W is in L^infty_s(dot H^1 intersect dot H^2) and W_s in L^infty_s L^2, and is solenoidal. All these weak bounds follow by lower semicontinuity on balls and then exhaustion. Testing the actual equations with compact space-time solenoidal functions passes the nonlinear product by local strong convergence and eliminates viscosity since epsilon_j->0. Thus
  W_s=-Pi[(W.grad)W]
in the distributional Euler equation and also as an L^2 force identity (the nonlinear product belongs to L^2 and the solenoidal L^2 time derivative is identified by the dense solenoidal tests). No uniqueness, global Euler regularity or positive lower energy is assumed. This limit has the indicated finite-enstrophy regularity; it is not claimed to be a classical smooth Euler solution.

For the compactness argument below, W(s)-W(s') is in L^2 with norm O(|s-s'|) by integrating W_s. Interpolation gives strong continuity of W in dot H^r for 1<=r<2, and the homogeneous embeddings give strong continuity into bounded continuous functions vanishing at spatial infinity. The latter follows from L^6 plus uniform spatial Holder continuity (Fourier Cauchy-Schwarz for any r in (3/2,2)). In particular spatial tails of W in L^infty, of grad W in L^2, and of m(L)W in L^2 vanish uniformly in s on the compact time interval.

## 4. Splitting cannot hide ALL signed flux in dispersed mass

For completeness the translation-profile extraction needed here is elementary with the two gradient bounds. Work with a prescribed small eta>0. Given finitely many already extracted profiles W_i at centers y_{j,i}, define r_j=V_j-sum_i W_i(y-y_{j,i},s). If limsup_j ||r_j||_{L^infty([0,1]xR^3)}>eta, take centers and times where |r_j|>eta along a subsequence. Passing to a time limit in [0,1], the new centers must diverge from each prior center; otherwise local uniform convergence of the original translated sequence to the prior profile and the uniform decay of all other profiles would give r_j->0 there. At the new centers, all prior translated profiles vanish locally uniformly, so the new limit of the original sequence is also the local limit of r_j, has a point of magnitude at least eta, and obeys the same Euler identity and uniform bounds just proved.

Each such profile has a positive uniform lower cost d(eta)>0 in int_0^1||grad W||^2 ds. Indeed from the common spatial Holder modulus and common temporal uniform modulus (interpolate the L^2 time difference with the dot H^r bound, or use the dot H^2 bound at two times), magnitude >=eta/2 persists on a ball and a nonzero time interval within [0,1] of sizes depending only on eta and the common bounds. The L^6 norm lower bound on that ball and Sobolev give d(eta). Uniform moduli do not depend on profile index. For every finite extracted set, translations are pairwise divergent. Local distributional convergence plus the uniform global gradient bound gives weak convergence of translated gradients in L^2_{s,y}; the different profiles' translated gradients are pairwise orthogonal in the limit. Hilbert expansion gives
  int_0^1 ||grad V_j||^2 ds = sum_i int_0^1||grad W_i||^2 ds + int_0^1||grad r_j||^2 ds+o(1).
This bounds the number of extraction steps at fixed eta by C/d(eta). Thus a finite subsequence extraction terminates with limsup ||r_j||_infty<=eta. It does NOT assert compactness of the entire high-frequency history, nor that the limit consists of just one profile.

Now define the exact trilinear form
  T(a,b,c)=int_0^1 <(a.grad)b,m(L)c> ds,
  |T(a,b,c)| <= C_R ||a||_{L^infty_{s,y}} ||grad b||_{L^2_{s,y}} ||grad c||_{L^2_{s,y}}.
For any finite profile extraction, all cross terms containing at least one profile and one distinct profile or remainder tend to zero in the full expansion of T(V_j,V_j,V_j). Details:
* distinct shifted profiles have disjoint local centers; their continuous velocity tails and L^2 gradient/test tails give zero cross terms by truncating on large balls. This applies also if the distinct profiles occupy the first and third slots, using the uniform bound on the middle gradient. If the first two slots are one profile and the third is distinct, the product of the first two is an L^2 localized test and the third slot converges weakly to zero at their center.
* at any extracted center the translated remainder tends strongly locally in C_s H^r for 3/2<r<2, hence locally uniformly and in local gradient L^2. If the first slot is a remainder, use its local uniform smallness and tails of the other profile's gradient or m(L) profile; if the middle is a remainder with a profile first, use local strong gradient and the profile's velocity tail. When first two slots are the same profile and the third is remainder, use its translated weak gradient convergence and m(L):dot H^1->L^2 boundedness, testing against the fixed L^2 product; no spatial locality of the spectral projector is assumed. These estimates also handle all permutations with two remainder factors. All time integrations follow from the common bounds (for each fixed finite set). No absolute values are taken on the retained signed flux sum.
Therefore
  F_m(V_j)=sum_i F_m(W_i)+F_m(r_j)+o(1),
  limsup |F_m(r_j)| <= 2 C_R eta limsup int||grad r_j||^2 ds <= C eta.
Choose eta small enough that the last bound is <c0/4. Because F_m(V_j)>=c0/2, **at least one actual Euler limit profile has F_m(W_i)>0.** The bounded spectral m^(1/2) time derivative and m<=lambda give E_m(W_i(1))-E_m(W_i(0))=F_m(W_i)>0 for that profile. This is the precise signed high-pass transfer conclusion: at least one profile carries positive net weighted transfer toward higher rescaled frequencies. It is not a claim that every fragment transfers positively or that a preselected sharp frequency cut necessarily retains its original sign.

## 5. At p=3/4, tightness prevents physical-space escape of this positive profile

Assume in addition stage times approach a finite terminal time T*. The original physical kinetic-energy measures |u(t,x)|^2 dx have a unique finite weak limit as t increases to T*. To see this, the smooth local kinetic-energy equation tested against any smooth fixed compact scalar cutoff phi yields
  d/dt int phi |u|^2 = int (|u|^2+2p_NS) u.grad phi + nu int |u|^2 Delta phi - 2nu int phi |grad u|^2.
All terms on the right are time integrable on [0,T*): U<=U0, int Z<=U0/(2nu), ||u||_3^3<=C U^(3/4) Z^(3/4), and ||p_NS||_(3/2)<=C||u||_3^2 via the full Riesz pressure. The pressure is chosen in this finite-energy gauge. The same identity with nonnegative smooth tail cutoffs phi_R (zero on |x|<=R, one on |x|>=2R, derivatives O(1/R), O(1/R^2)) gives
  sup_{t<T*} int_{|x|>=2R}|u(t)|^2 dx
   <= int phi_R |u0|^2 + C/R int_0^T* ||u||_3^3 dt
      + C nu/R^2 int_0^T* U dt ->0.
The negative local dissipation is retained in the identity and merely dropped in this upper bound, not reallocated. Thus no energy escapes to spatial infinity; test limits plus tightness determine the terminal measure.

If p=3/4, K_j^5 Delta_j^2 is bounded above and separated from zero. The nonzero profile selected above has a ball and time s0 with positive L^2 mass. The strong local rescaled convergence gives a fixed positive lower bound for original physical kinetic energy in balls of radii O(1/K_j) centered at x_j=y_{j,i}/K_j at corresponding times t_j=a_j+Delta_j s0. Tail tightness forces x_j bounded; a further subsequence converges to x*. By testing any fixed small neighborhood of x* in the terminal measure and letting its radius shrink, that measure has a positive atom at x*. This is a conditional consequence of the explicit scale gates, not an unconditional atom criterion in terms of P alone. It also shows why the positive transfer cannot hide entirely in unboundedly many dispersed profiles for these gates.

For p>3/4 the same rescaled signed flux conclusion holds, but its physical mass conversion factor (K_j^5 Delta_j^2)^(-1) is comparable to M_j^(3-4p), which tends to zero and is geometrically summable. Thus absence of a terminal energy atom cannot exclude this faster sector via this argument.

## 6. What remains
The scale gates in section 1 must be derived from true dynamics/actual e_j if one wishes to apply this reduction to all possible fast records. In particular, P_j by itself is a product of heat memory and orientation averages; it does not determine the palinstrophy upper or the full stage duration. No individual Euler profile, not even one with positive transfer, is a singular NS witness or proves obstruction to an infinite succession. A critical-scale non-atomic conclusion would need an independent proof of absence of atoms, and the faster sector still needs a non-summable dynamical price across the same fluid's record history. The supplied proof excludes the particular loss of all signed flux by spatial fragmentation UNDER THE STATED GATES. It does not exclude singularity. No new energy reserve or D3 expenditure; global regularity OPEN.
