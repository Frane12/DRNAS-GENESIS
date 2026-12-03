# R3 CONTINUOUS-BRIDGE01 — exact Fourier–Taylor local signed-gap adapter

Research-only proof obligation #153, #118. Based on confirmed main 5d086b0bb21e100a8cce0c2ffc2d00aff4434395. Related #208 CLOSED-CYCLE01 (head 0f22fc8d8013a42975d5734753b9056a13b682e0), #202 OSGOOD, and #200 ADAPTIVE53. Neither #202 nor #208 is integrated. This adapter does not import their theorem claims, repeat their workers, modify the native registry, alter certificates or change any schedule. PR-only arithmetic regression; new native experiment NOT_RUN.

## Exact whole-space initial family

Use convolution-normalized Fourier transform fhat=(2pi)^(-3) int exp(-ix·xi)f(x) dx; normalized spatial L2 norm is ||f||_2*=(2pi)^(-3/2)||f||_2. Start from the eight Taylor–Green modes k=(±1,±1,±1), coefficients c_k=i(-kx,ky,0)/8. Put A_k=i k cross c_k/3, so curl A=u_TG. Let rho be the convolution of the uniform probability density on [-1/16,1/16]^3 with any even nonnegative smooth probability bump supported in the same cube. Then rho is smooth, compactly supported, nonnegative, mass 1, ||rho||inf<=512, 8<=||rho||2<=sqrt(512). Its inverse Fourier transform chi is real Schwartz. Define v0=M curl(chi A), M>0. Thus v0 is real solenoidal Schwartz on R3. Its Fourier packets are i M xi cross A_k rho(xi-k), disjoint cubes with 3/2<|xi|<2. The norm of the vector factor lies between 19M/128 and 7M/32 using the exact c_k and A_k norms. All 512 triples of mode centers have odd coordinates, and packet offsets cannot sum to cancel them; hence the integral of det S(v0) is exactly zero. The cutoff |xi|>1 includes all initial packets. With normalized spatial integrals, ||S(v0)||_2*<=21M and ||grad S(v0)||_2*>=5M (Plancherel, disjoint supports, solenoidality). No assumption that the lifted initial field is a nonlinear solution.

## Taylor recurrence and full defect

Use Banach norm B(f)=max(||(1+|xi|)^2 fhat||1, ||(1+|xi|)^2 fhat||2/8). For the initial family, B(v0)<=63M/4: Fourier L1<=7M/4 and L2<=14M, support radius<=2. Weight is submultiplicative. For a,b solenoidal, Leray-projected tensor convolution followed by heat and divergence has B norm <= B(a)B(b)/sqrt(nu*t) (multiplier contraction and |xi| exp(-nu*t*|xi|^2)<=1/sqrt(nu*t), Young L1/L2). For compact frequency support of the convolution inside radius K, without heat the corresponding bound is K B(a)B(b).

Define exact continuous Taylor coefficients formally by c_0=v0, (j+1)c_(j+1)=nu Delta c_j-P div sum_(i+l=j)c_i tensor c_l. There is no sampled spatial grid or spectral truncation. c_j has support inside radius 2(j+1), belongs to all weighted L1/L2 spaces, although the projection at xi=0 need not preserve Schwartz decay. Majorants a_0=63M/4 and
  (j+1)a_(j+1)=4nu(j+1)^2 a_j+2(j+2) sum_(i+l=j)a_i a_l
bound B(c_j). v_N=sum_(j=0)^N t^j c_j. All defect coefficients below degree N vanish by construction. Full defect r=partial_t v_N-nu Delta v_N+P div(v_N tensor v_N) has degrees N..2N, with bounds
  r_j=1_(j=N)4nu(N+1)^2 a_N+2(j+2) sum_(0<=i,l<=N;i+l=j)a_i a_l.
For T=nu*h^2, let W=sum_(j>=1)a_j T^j, V=a_0+W, R=sum_(j=N)^(2N)r_j T^j. Then B(v_N-v0)<=W and B(r)<=R uniformly on [0,T]. The code bounds the exact formal continuum coefficients; it does not calculate their convolution shapes, generate a sampled trajectory, or assert convergence of an infinite Taylor series.

## Strict continuation and transfer of signed gap

For initial perturbation B(u0-v0)<=epsilon, set delta=2(epsilon+TR)>0. Duhamel for the exact error e=u-v_N defines a contraction on the closed C([0,T],B) ball of radius delta if
  epsilon+TR+2h(2V delta+delta^2)<delta,
  2h(2V+2delta)<1.
Indeed integrate the derivative heat bound; the residual has no derivative loss. Banach fixed point produces the mild solution on the slab with the stated error; standard local H2 strong uniqueness/regularity identifies it with NS for smooth solenoidal initial data. This can alternatively be read as a strict first-crossing estimate on existing smooth prefixes, followed by H2 continuation. The epsilon=0 exact initial case is not an error reset; nonzero initial errors are explicitly included. No next-slab certificate or global statement.

Let B0=W+delta bound B(u-v0). Sharp high-pass at cutoff 1 is contractive in B. For strain error F, ||F||inf<=B0/4, ||F||_2*<=2B0, ||grad F||_2*<=8B0 since r/(1+r)^2<=1/4 and r^2/(1+r)^2<=1. Tracefree determinant derivative gives |4 d det(X)/dtheta|<= (4/sqrt(6))|F||X|^2<=2|F||X|^2. Integrate along X=S(v0)+theta F using normalized spatial integral. Initial production is exactly zero. Therefore
  P_high(u)<= B0/2 * [(21M)^2+42M B0+4B0^2/3],
  2nu Q_high(u)>=2nu(5M-8B0)^2 if 8B0<5M.
Here Q_high=||grad S_high||_2*^2, P_high=-4 int det(S_high) dx/(2pi)^3. If upper production is strictly below lower dissipation then G_1(t)<0 for every t in the slab, not just at samples. This is self-production minus viscosity of the high-pass velocity, NOT the derivative of its enstrophy; cross-scale transfer is not omitted from the original PDE, and the full defect includes the entire quadratic convolution.

## Actual arithmetic regression and limits

Five (nu,M) cases (1,1),(1/4,1),(1/100,1),(1,4),(1,16), orders 0,2,4,6,8, two initial error caps 0 and M/10^6; fixed matched h=1/(128M). All 50/50 strict inequalities admitted in local Python Fraction checks; independent arithmetic implementation uses polynomial pair convolution, Horner and expanded scalar forms. 9 tamper and 5 oversize-window checks rejected. 8 modes and 512 triples checked. For nu=M=1, T=1/16384; exact-reference delta bound at order 2,4,6,8 respectively 1.82805e-5, 2.30723e-9, 3.03818e-13, 4.20003e-17. Production-upper/dissipation-lower ratio at order 8 approximately .357994. These are comparison bounds, not measured physical errors or a numerical trajectory. All 50 rows concern the same explicitly restricted localized Taylor–Green family and five parameters; no broad-data coverage or independent continuum audit. Actual full R3 trajectory NOT_COMPUTED, native new decision NOT_RUN, universal regularity UNKNOWN. Next obligation: implement actual continuous coefficient convolution enclosures and carry nonzero end error into a new slab after reviewed integration/registration through existing CORE. Do not equate this local result with global regularity.