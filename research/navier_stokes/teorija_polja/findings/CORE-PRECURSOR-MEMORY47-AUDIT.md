# CORE PRECURSOR-MEMORY47 — necessary lower-shell recharge before a critical tail crossing

Base observed d36c6c4b97a51f3dd3c151bcee106983863084bc. Continues SHELL43–46 and existing conditional P0. Smooth decaying unforced incompressible R3 NS prefix with rho,nu>0. No bibliographic novelty claim; no independent closure premise.

Fix K>0, h=P_{>=K}u, l=P_{<K}u=a+b where a=P_{<K/2}u and b=P_{K/2<=|xi|<K}u. All cutoffs time independent and solenoidal. Spectral support gives P_{>=K}(a.grad a)=0 (up to null boundary). From exact unweighted high energy balance,
 (1/2)(||h||2²)' + nu||grad h||2² = -<h,(l.grad)l>-<h,(h.grad)l>.
Here the hhh and l-advecting-h terms vanish, not their weighted analogues. Writing l.grad l=a.grad a+l.grad b+b.grad a, Fourier orthogonality and Holder yield
 (||h||2)' + nu K² ||h||2 <= ||grad l||inf ||h||2 + (K||l||inf+||grad a||inf)||b||2.
Norm of matrix gradient here Frobenius or larger than operator norm. The bound holds where ||h||2>0; regularize the norm or use upper right derivative at zero. No Lp bound for sharp radial cutoffs required.

Introduce dimensionless time tau=nu K² t, H=sqrt(K)||h||2/nu=sqrt(2R_K), B=sqrt(K)||b||2/nu. Let q_i=2^(-i)K, l_i=P_{q_i/2<=|xi|<q_i}u, sigma_i=sqrt(q_i)||l_i||2/nu and A_K=sum_{i>=0}(q_i/K)sigma_i. Fourier Cauchy with unitary transform gives ||l_i||inf<=C_F q_i^(3/2)||l_i||2, ||grad l_i||inf<=C_F q_i^(5/2)||l_i||2, C_F=(2pi)^(-3/2)sqrt(4pi/3). Summation gives ||l||inf/(nu K)<=C_F A_K, ||grad l||inf/(nu K²)<=C_F A_K, ||grad a||inf/(nu K²)<=C_F A_K; B=sigma_0<=A_K. Thus
 dH/dtau+H <= C_F A_K H+2 C_F A_K B <= C_F (A_K H+2 A_K²).
The exact preceding bound distinguishes stretching and direct precursor forcing; final majorant discards signs and is sufficient only. This is a geometric frequency-weighted input, with fixed far-low modes suppressed as K increases for fixed state. If A_K<=delta and C_F(delta H_*+2delta²)<H_*, a first upward crossing of H_* is impossible while that bound holds and H starts below H_*. Not an unconditional bound on A_K.

## Necessary precursor memory on every half-to-full crossing
On an interval [a,b] in tau with H(a)<=H_*/2, H(b)=H_*, H<=H_* (take first crossing), variation of constants gives
 H_* <= exp(-(b-a)) H_*/2 + C_F int_a^b exp(-(b-tau))(H_* A_K+2 A_K²)d tau.
Let Z_K=int_a^b exp(-(b-tau)) A_K² d tau. Since kernel integral <=1, Cauchy gives
 C_F(H_* sqrt(Z_K)+2 Z_K)>=H_*/2.
Consequently Z_K>=z_* = [(sqrt(H_*²+4H_*/C_F)-H_*)/4]^2>0. Thus a critical tail cannot arise from half level without a nonzero dimensionless preceding-scale input in its viscous memory. This holds for arbitrary crossing length; no claim that the actual duration is bounded above or that the exponential kernel is the exact nonlinear response. The memory is a necessary lower bound derived from a differential inequality.

By Cauchy with sum q_i/K=2 and shell support,
 A_K² <= 2 sum_i(q_i/K)sigma_i² <= 8 ||grad l||2²/(nu² K).
Converting tau back to physical time, each such crossing requires
 rho nu int_{physical interval} exp(-nu K²(t_b-t)) ||grad l||2² dt >= rho nu² z_* /(8K).
The unweighted dissipation also exceeds this lower bound. Units energy; all H,A,B,Z,z dimensionless. Critical energy of the tail itself is E_K=rho nu² H²/(2K). No contradiction with finite total energy: costs proportional to 1/K sum over dyadic cuts, and intervals/low modes can overlap, so cannot add as disjoint physical losses. Proving a stronger normalized recharge restriction or exploiting signed transfers on an infinite sequence along a fixed path remains open. This refines the duration/input coupling, not a proof of global regularity. Existing conditional P0 remains unchanged.

## State
CHECKPOINT37 128 job 153241302944 still active at check; no new finished 128 results. No new run, no numerical experiment or measured precursor norm in this cycle. Existing SHELL43 results only contain aggregate tails at four times, insufficient for an integrated precursor memory certificate. Do not equate signed measured transfer with the absolute upper bound derived here. Global R3 OPEN.
