# CORE: actual nonlinear newborn-triad evolution and simultaneous critical feedback

Continue repaired Fourier profile of 28e54e49221bb96cf107a2a32a2a9f2ec27018b7 by real local unforced NS, not assigned selfsimilar history. Real Schwartz solenoidal R³ initial field u0 has six compact Fourier packets of radius ε around ±e1,±e2,±e3 with cyclic polarizations Pξ e2,Pξ e3,Pξ e1 and conjugate phases (one non-even). B(a,b)=−Leray(a·∇b), N=B(u,u), L=−Δ. All Fourier constants common; use unitary Plancherel convention. Choose ε>0 sufficiently small once. No global proof/counterexample, no dissipation debit.

## 1. Actual newborn-band law and exact signed energy complement

Let D be symmetric union of balls radius 2ε (or 3ε) around ±(e1+e2), disjoint from all original parent packets. Orthogonal Fourier projection u_D, N_D commutes with L. At t=0 u_D=0, N_D≠0 by exact phase-removed e3 integral of previous proof. On genuine smooth local NS,
 u_D(t)=t N_D(0)+O(t²) in every fixed Sobolev norm needed.
 E_D(t)=.5t²||N_D(0)||²+o(t²).
 P_D(t)=⟨N_D,u_D⟩, P_D'(0)=||N_D(0)||²>0.
 ν∫_0^t ||∇u_D||² = (ν/3)t³||∇N_D(0)||²+o(t³).
 Exact dE_D/dt=P_D−ν||∇u_D||². Total nonlinear energy transfer zero by incompressibility, so complement P_{D^c}=−P_D and P_{D^c}'(0)=−||N_D(0)||². This is genuine signed energy balancing, not yet critical weighted cancellation.

The exact D-induced parent response derivative is F_D=B(u0,N_D)+B(N_D,u0). Advective trilinear identities for divergence-free a,b,c,
 ⟨B(a,b),c⟩=−⟨B(a,c),b⟩,
 imply ⟨F_D,u0⟩=−⟨B(u0,u0),N_D⟩=−||N_D||².
 Phase and polarization: at k1=e1, feedback q−k2 has both leading polarizations e3, advective scalar vanishes, hence O(ε) relative. At k2=e2, feedback q−k1 receives leading e2·q=1, and the two −i convolution factors with conjugate phase of k1 yield negative multiple of original e^{iθ2}e3. No original e3 packet support intersects these sums. Thus k2 supplies leading D energy, k1 feedback lower order. Exact global sign above holds independently of these approximations.

## 2. Positive critical feedback despite exact energy cancellation

For integer j≥1 define D-linked production derivative
 J_D,j=⟨N_D,L^jN_D⟩+⟨F_D,L^j u0⟩.
 For fixed ε packet shape χ((ξ−k)/ε), ||u0||₂=O(ε^1.5), ||û0||₁=O(ε³). On ξ near q=e1+e2 the phase-removed e3 projection of generated N_D is convolution of two nonnegative bumps times a uniformly positive continuous factor. On a smaller ball of radius c ε, the convolution ≥c'ε³ (rescale overlap), so ||N_D||₂≥c'' ε^4.5. Upper bound O(ε^4.5) follows from convolution. F_D Fourier support bounded, convolution estimates give ||F_D||₂≤C ε³||N_D||₂. On parent support λ=|ξ|²=1+O(ε), so ||(L^j−I)u0||₂≤C_j ε||u0||₂. Hence
 |⟨F_D,(L^j−I)u0⟩|≤C_j ε||N_D||₂².
 Newborn D λ=2+O(ε), so
 J_D,j=(2^j−1+O(ε))||N_D||²>0
 for every fixed j≥1 and ε sufficiently small. In particular P and GA transfer weights (j=1,2) both positive at the first response. This is not a double charge of energy: weights differ by scale.

## 3. Complete original-field derivative (all newborn bands)

No sum of two parent-center wavevectors equals any parent center; small ε ensures exact disjoint Fourier supports N0 and u0. Thus initial P=⟨N0,Lu0⟩=0, GA=⟨N0,L²u0⟩=0, and all higher nonlinear moments zero. For full source J_j=⟨N,L^j u⟩, differentiate actual u_t=N−νLu. Terms involving −νLu in N_t have Fourier support outside parents as before, and term ⟨N,L^{j+1}u⟩=0. Consequently
 J_j'(0)=⟨N0,L^jN0⟩+⟨F,L^j u0⟩,
 F=B(u0,N0)+B(N0,u0), exactly independent of ν at t0. All pressure projections retained.

All distinct-axis generated centers ±e_i±e_j have λ=2+O(ε); at least D has ||N_D||²≥c ε⁹. Same-axis sum centers 0,±2e_j have total N norm² O(ε¹¹): for each aligned input pair polarization perpendicular to its own center, scalar advection factor O(ε); low output near zero has same bound from incompressibility (or output differentiation). No other centers occur, finite sums disjoint for small ε. Therefore for fixed j,
 ⟨N0,L^jN0⟩=(2^j+O(ε))||N0||².
 Parent energy identity ⟨F,u0⟩=−||N0||²; convolution gives identical O(ε) weighted-error bound as D case using ||N0||≥||N_D||. With S=||N0||²>0,
 P'(0)=(1+O(ε))S, GA'(0)=(3+O(ε))S,
 GB'(0)=(7+O(ε))S, GB=⟨N,L³u⟩. All strictly positive for fixed ε small. j=3 is evaluation on smooth known initial field, not a raw C4 upper needed for global continuation.

Orthogonal source S_o=GA−ell P, ell=(UB−ZA)/(UA−Z²). Pairwise Gram expansion shows ell lies between 2 minλ and 2 maxλ on original parent support (nondegenerate strict Gram), hence ell=2+O(ε). Initial P=0 so derivative of ell contributes zero. Therefore
 S_o'(0)=GA'(0)−ell P'(0)=(1+O(ε))S>0.
 Actual orthogonal feedback initially feeds rather than obligatorily brakes.

## 4. Genuine same-history early active record and two reaction channels grow

Use ν=0 local Euler only as continuity reference; final paths always ν>0. Smooth H^s local wellposedness for sufficiently high s gives a common short interval for ν∈[0,ν0] via Sobolev energy estimate (viscosity nonnegative), and convergence as ν↓0 in any lower fixed Sobolev norm on that interval by standard difference estimate with forcing νΔu_Euler. Smooth initial field allows all needed derivatives. This argument is local, assumes no global Euler or NS regularity.

At Euler t=0 all moment first derivatives vanish (P=GA=GB=0), U constant. Z''=2P'=(2+Oε)S, A''=(6+Oε)S, B''=(14+Oε)S. Here m=A/Z=1+Oε,c=Z/U=1+Oε and strict Δ=m−c>0 by R³ spectral Cauchy. Compute physical gradient reaction channels:
 (AV)''=B''−2mA''+m²Z''=(4+Oε)S>0.
 Δ''=(A''−m Z'')/Z−Z''/U=(2+Oε)S/Z>0.
 (ZΔ²)''=Z''Δ²+2ZΔΔ''>0.
 Thus both channels increase for sufficiently small t>0, while P,GA,S_o>0 and Z''>0. At ν=0, n=GA/A, g=Z'/Z>0,
 n/g→(GA'/A)/(2P'/Z)=3/2+Oε>1.
 Hence choose small fixed t1>0 with strict inequalities on Euler trajectory: Z(t1)>Z0, Z'>0, P,GA,S_o>0, both physical gradient channels increasing, n>g. Choose ε then t1 then sufficiently small positive ν by continuity. For true NS, Z'(0)=−2νA0 initially negative, but uniform Z''>0 on short interval gives a minimum then increasing Z; Z(t1)>Z0 by continuity and strict Euler gap. Thus true running record M=Z near t1, K=UA/M²>1 by strict R³ Fourier Cauchy, and same strict n>g>0, S_o>0, both reaction channels growing. No reset. Exact n'(0)=GA'/A+2ν² c[(3−2γ)Δ+γV]>0 from earlier signed derivative formula. At t1 n>g defeats even record logarithm absorption threshold with λ=1 (and any valid upper bound of that actual source). This statement does not assert every other source selector fails.

All conclusions concern genuine finite local solutions, not divergent fixed-data history. They prove that exact newborn-band energy repayment and growing physical response can *coexist with* increased nonlinear critical production and actual record recovery. Additional full nonlinear feedback might eventually dominate; no universal timing, monotonicity or cumulative compensation proved. Full J_E/A and ¾D3 untouched.
