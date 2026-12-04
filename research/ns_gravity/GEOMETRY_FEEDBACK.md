# NS-GRAV-11 — signed collective geometric gain

Continuation of the existing NS-GRAV research branch. No new physics or additional PDE terms are assumed. The following is an analytical conditional continuation estimate for the unforced incompressible periodic 3D Navier–Stokes equations, not an unconditional regularity theorem or a novelty claim. Use smooth solutions on [0,T), nu>0, T finite, and the periodic torus of side 2pi. Norms below use unnormalized Lebesgue measure.

## 1. Exact counterexamples

For u=A(sin(kz),sin(kx),sin(ky)), positive A, integer k>=1, div u=0, omega=Ak(cos(ky),cos(kz),cos(kx)). Pointwise stretching P=omega·S omega=3 A^3 k^3 cos(kx)cos(ky)cos(kz). Both x=(0,0,0) and x=(pi/k,0,0) attain the maximum vorticity amplitude sqrt(3)Ak, with opposite production ±3 A^3 k^3. The local viscous term nu omega·Delta omega is -3 nu A^2 k^4 at both. Every Fourier mode lies on the same shell, so S_near=(1-f(kR))S, f(z)=3(sin z-z cos z)/z^3, f(0)=1. Since f is an average of cosines and kR>0, f<1, proving opposite signs for the local strain contribution as well. This is smooth initial data, not an assertion of global existence for this family.

For the exact solution u=A exp(-nu k^2 t)(cos(kz),sin(kz),0), convection is identically zero, curl u=-k u, and the heat equation holds. Directional stretching omega·S omega is identically zero, including the near and far terms separately, by the same Fourier-shell argument. Yet there are pairs with maximal positive geometric gain g=1/2. At x=0 take y=(pi/(2k),0,pi/(2k)). By rotating the horizontal displacement with the direction at x, the same pair gain and distance r=pi/(sqrt(2)k) occur at every x. This is an exact globally regular solution, not a numerical observation.

## 2. Sharp pair geometry

At nonzero vorticity define xi=omega/|omega|. Let n=xi(x), m=xi(y), e=(y-x)/|y-x|. Define g=-(n·e)(n·(m cross e)). Then |g|<=|n cross m|/2, sharp. To verify by pure polynomial arithmetic for arbitrary n,w,r let m=n cross w, N=n·n, M=m·m, R=r·r, a=n·r, b=m·r, c=(n cross m)·r. The identity is

N (N M R^2 - 4 a^2 b^2) = M(N R-2a^2)^2 + 4 a^2 c^2.

For nonzero n the RHS is a sum of squares. Normalize n and r to unit length to obtain the claimed inequality. If n=0 the polynomial inequality is trivial. Equality is achieved by n=e_z, w=e_y, r=e_x+e_z. Independent SymPy expansion and 1000 exact integer controls passed. This elementary geometry relates to the established Constantin–Fefferman direction-of-vorticity approach, not a claim of priority.

## 3. A signed criterion, not an absolute sum

For a fixed 0<R0<pi, let S_far be the ball average of S with radius R0 and S_near=S-S_far. The Biot–Savart near splitting gives
xi(x)·S_near(x)xi(x) = (3/(4pi)) integral_{|r|<R0} g(x,x+r)|omega(x+r)|/|r|^3 dr.
This follows from the local singular kernel: ball averaging cancels harmonic contributions from outside the ball, while isotropic Hessian terms in the Newtonian potential make zero directional contraction. Equivalently use the spherical multiplier f above. At nonzero omega(x) the integral is locally absolutely convergent for smooth data because the numerator vanishes to first order near r=0. Set the expression to zero at zero target vorticity; zero source vorticity contributes zero.

Define I(x)=integral_{|r|<R0}|omega(x+r)|/|r|^(5/2) dr,
H(x)=[integral_{|r|<R0} g(x,x+r)|omega(x+r)|/|r|^3 dr]_+/I(x), set to zero at I=0 or omega(x)=0. Here [a]_+=max(a,0). H preserves cancellations before taking the positive part. Define weighted effective K(t)=||H |omega|^2||_(3/2)/||omega||_3^2, zero when omega=0. This is a dimensioned diagnostic, not a universal material constant. Smooth omega gives finite weighted norm: for x with omega(x) nonzero, |g|<=min(1/2,L|r|/|omega(x)|) using the sharp angle inequality and the Lipschitz constant L of omega; splitting at |r|~|omega(x)|/L gives sup |g|/sqrt(|r|)<=C sqrt(L/|omega(x)|). Multiplication by |omega|^2 removes the apparent singularity at zero.

Let Z=||omega||_2^2/2. The enstrophy identity and Holder give
Z' + nu||grad omega||_2^2 <= 2||S_far||_infty Z + (3/(4pi)) ||H |omega|^2||_(3/2) ||I||_3.
By the standard Hardy–Littlewood–Sobolev fractional integration inequality ||I||_3<=C_R ||omega||_2 (extend periodically to adjacent cells and apply Euclidean I_{1/2}; 1/3=1/2-(1/2)/3). Interpolation and the mean-zero torus Sobolev inequality (curl has zero spatial mean) give ||omega||_3^2<=||omega||_2||omega||_6<=C_S||omega||_2||grad omega||_2. Absorb constants in C. Young gives

Z' + (nu/2)||grad omega||_2^2 <= [2||S_far||_infty+(2C^2/nu)K(t)^2 Z]Z.

The far term is time-integrable: ||S_far||_infty<=||S||_2/sqrt(V_R), V_R=4pi R0^3/3; energy identity E'=-2nu||S||_2^2 gives integral_0^T||S_far||_infty dt<=sqrt(T E(0)/(2nu V_R)). Thus if integral_0^T K(t)^2 Z(t) dt<infinity, Gronwall bounds Z and the standard H1 continuation theorem extends the smooth solution past T. This is a sufficient conditional criterion; the missing estimate is deriving integrability of K^2 Z from the actual equation, without assuming it. For possible blow-up at T the integral must diverge. Constants are not optimized.

## 4. NEMESIS: why discarding cancellation fails

Replace H by the positive-pair bound G(x)=sup_{0<|r|<R0}[g(x,x+r)]_+/sqrt(|r|), and define Kplus with the same weighting. Then H<=G. In the exact helical solution above, H=K=0 everywhere. But if pi/(sqrt(2)k)<R0, at every point G^2>=k/(2sqrt(2)pi). Because |omega| is spatially constant, Kplus^2 has the same lower bound. E(t)=E0 exp(-2nu k^2 t), Z=k^2 E(t). Therefore

integral_0^T Kplus^2 Z dt >= k E0/(4sqrt(2)pi nu) (1-exp(-2nu k^2 T)).

At fixed E0,nu,R0,T this becomes arbitrarily large as integer k grows, even though every solution here is globally smooth and has zero actual stretching. This disproves a uniform bound for that positive-pair surrogate solely from energy, not finiteness for each datum or global regularity. It motivates signed cancellation rather than taking absolute values too early.

## 5. Reproduce and scope

python3 research/ns_gravity/audit_geometry_feedback.py
python3 drnas.py --file research/ns_gravity/geometry_feedback_portfolio.json --seconds 180

The local independent SymPy audit actually ran on 2026-11-29 and passed the polynomial identity, sharp witness, 1000 integer controls, equal-maxima counterexample, viscous signs, exact helical PDE solution and zero stretching. The proof of the conditional estimate is written above; it is not a computer-verified PDE certificate. The unified CORE inputs use existing symbolic_research, registered reasoning and NS Fourier routes, but their runtime and NHC have not yet run locally. No separate solver, no new NHC claim type.

Prior work: Constantin & Fefferman, Direction of Vorticity and the Problem of Global Regularity for The Navier–Stokes Equations (1993); Buaria, Pumir & Bodenschatz, Self-attenuation of extreme events in Navier–Stokes turbulence, Nat Commun 11, 5852 (2020), doi:10.1038/s41467-020-19530-1. A review of related signed geometric criteria is required before any novelty claim.

Next: try to control the signed collective gain K through the evolution of vorticity orientation, taking account of the pressure/strain feedback and viscosity. Test the conditional criterion against known singularity constructions or candidates; never assume universal self-attenuation.
