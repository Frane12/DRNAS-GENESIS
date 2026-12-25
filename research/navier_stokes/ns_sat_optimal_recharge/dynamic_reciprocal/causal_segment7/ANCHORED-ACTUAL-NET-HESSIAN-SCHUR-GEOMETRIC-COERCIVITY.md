# Exact normalized net Hessian G−Q/2 and new full-gradient geometric coercivity cone
25 Dec 2026. **Actual original full-h K0 viscosity: positive six-dimensional net Hessian on an explicit equal-speed bent-chord geometry family and its open generic 3D neighborhood.** This is a genuine favorable source sector of the existing master, not the coarse cO−CP bound, not a local universal sign or global theorem. Preserve 3/4 D3, previous source ownership and every prior signed term.

## 1. Exact full coupled block in relative/common gradients
K=kappa I+3nn^T, kappa=1/4, shell weight chi_j rho^-3. Actual U,V, r=|U|,s=|V|,w=(r+s)/2,d=U−V,v=Kd, h(u)=|u|u. For nonzero speeds N_U=U/r,N_V=V/s. Let a,b be one common-X derivative of endpoints, B=a−b,m=(a+b)/2. P_h=(Dh_U+Dh_V)/2,C_h=Dh_U−Dh_V,S=sym(KP_h), D=K C_h (this D matrix is not material derivative). S≥wK/2>0 for w>0. Original exact full Hessian and existing matching Q:
G=2B^T S B+2B^T D m+Gamma,
Gamma=(D²h_U[a,a]−D²h_V[b,b])·v,
Q=2(B+S^-1 Dm/2)^T S(B+S^-1 Dm/2).
Thus H=G−Q/2=B^T S B+B^T Dm+Gamma−m^T D^T S^-1 Dm/4.
Directional D²h contraction matrix
E_N(v)=N v^T+v N^T+(N·v)(I−NN^T)
gives E_U=E_{N_U}(v),E_V=E_{N_V}(v), Delta=E_U−E_V,Sigma=E_U+E_V. Then
Gamma=m^T Delta m+B^T Sigma m+(1/4)B^T Delta B,
so the exact symmetric six-by-six Hessian in (B,m) is
**H=(B,m)^T H6(B,m), H6=[[A,C],[C^T,M_b]],**
A=S+Delta/4, C=(D+Sigma)/2, M_b=Delta−D^T S^-1 D/4.
(Subscript b distinguishes matrix M_b from running enstrophy record.) Normalize all three blocks by w; they depend solely on actual U/w,V/w,n, not amplitude scale. If w=0 then d=0 and undivided original loss zero; at isolated speed zero use a.e. differentiation/regularized whole form, no assertion normalized E_N at undefined N.

The earlier sufficient inequality H≥cO−CP (own and partner cost) lower-bounds diagonal blocks, takes absolute cross estimates, and uses Young on the coupled B,m terms. It loses:
(i) actual directional Delta contribution both to A and M_b, including positive curvature from opposing transverse endpoint directions;
(ii) exact sum Sigma with D in the cross block, possibly reinforcing or canceling depending geometry;
(iii) the actual correlated relative/common gradient orientations B,m and the exact matrix loss D^TS^-1D; and
(iv) complete eigenvalues and Schur complement, replacing them by worst individual operator constants. None of these is lost in H6. Positive A alone or a positive partner ratio does not imply H6 positive.

## 2. Sharp exact geometric spectral criterion
A symmetric 6x6 matrix H6 is PSD iff A PSD, ker A⊂ker C^T and M_b−C^T A^+ C PSD, where A^+ Moore-Penrose inverse. Proof: for ker vector y, linear cross in arbitrary scaling of y forces C^T y=0; on image complete square; converse immediate. For A>0 this reduces to ordinary Schur:
H=(B+A^-1 C m)^T A(B+A^-1 C m)+m^T (M_b−C^T A^-1 C)m.
Hence a positive definite Schur gives positive true H for *all* gradients with no additional physical square debit, because H is already exact G−Q/2. If Schur indefinite, this exact formula still provides actual gradient-dependent favorable set via its signed two terms (not assumed everywhere). If A indefinite, take actual six-dimensional spectral decomposition and retain its signed sum; no universal sign inferred. The Schur is geometric endpoint criterion, not new assumed gradient bound. For generic current n,U,V with w>0 both speeds>0, normalized matrices continuous; strict positive definiteness gives open geometric sector stable under small changes of all vectors. This is stronger than old separate velocity curvature lower bounds.

## 3. Explicit new all-gradient family, exact rational demonstration
By rotational covariance take n=e1, k=kappa+3=13/4. Let U=w(c,t,0),V=w(c,−t,0), c²+t²=1,c,t≥0, x=t². Thus equal speed, chord transverse to radial n, d=2wt e2. This is not a reduction of 3D gradient variables: B,m arbitrary in R³. Direct endpoint calculations:
S/w=diag(k(2−x),kappa(1+x),kappa),
D/w=2ct [[0,k,0],[kappa,0,0],[0,0,0]],
Delta/w=4kappa diag(x²,x(3−x),x),
Sigma/w has only symmetric xy entries 4kappa c³t.
Therefore normalized blocks divided by kappa w:
A_d=diag(26−13x+x²,1+4x−x²,1+x),
M_d=diag(x(4x²+5x−1)/(1+x), x(11−7x+4x²)/(2−x),4x),
C_d has C_xy=ct(15−2x), C_yx=ct(3−2x), all others zero.
A_d positive throughout x∈[0,1]. Schur diagonal normalized entries:
m_x Schur=x[-x³+30x²+13x−10]/[(1+x)(1+4x−x²)],
m_y Schur=x[13x³−207x²+470x−164]/[(2−x)(26−13x+x²)],
m_z Schur=4x.
The two cubic derivatives −3x²+60x+13 and 39x²−414x+470 are positive on [0,1]; the second derivative of latter cubic <0 there, hence its first derivative min at x=1 is95. At x=9/20 both cubics strictly positive (1.833875 and 6.767125, exact rational values). Consequently full H6 is strictly positive uniformly for x∈[9/20,1] after normalization; compactness gives uniform positive min eigen, continuity an open neighborhood allowing unequal speeds, nonplanar general endpoints/gradients and perturbations of n. No absolute amplitude restriction.

Concrete x=1/2:
A/w=diag(79/16,11/16,3/8), M_b/w=diag(5/24,17/24,1/2), C_xy/w=7/4,C_yx/w=1/4.
Schur/w=diag(31/264,167/1896,1/2)>0 exactly.
In the (B_x,m_y) block determinant=167/384 and trace271/48; min eigen ≥det/trace=167/2168>1/14. For (B_y,m_x) determinant31/384 trace43/48, min≥31/344>1/14. Remaining two diagonal entries≥3/8. Hence **H≥(w/14)(|B|²+|m|²)** for every common derivative at this actual family point.

This is strictly outside earlier sufficient old strong velocity Hessian cone: at x=1/2, favorable endpoint curvature lower μ_U=μ_V=|v|(3/sqrt2−sqrt(5/2))/2, |v|=w/(2sqrt2); RHS old criterion 4 μ_U μ_V/(μ_U+μ_V)=2μ= (3−sqrt5)w/4≈.191w. L eigenmax = (1/2)lambda_max(D^T S^-1D)=13w/12, greater than this; old Schur-type sufficient velocity criterion fails. Also beta=|d|/w=sqrt2, not small-relative strong-gradient sector. This proof includes all gradients even those with no partner antialignment. Example equal speeds makes old P=O, so P≤O/4400000 fails unless gradients zero. It is an actual new sufficient exact cone, not claiming exclusive mask nonempty on every trajectory (other old amplitude/radius masks may apply and are excluded by ownership).

## 4. Actual allocation and exact limits
On previously untouched full-h original mixed source coefficient theta_j (exclude all older micro, weak, velocity cone, relative-cap/cross, high-w, adaptive R_nu/R_far, low-chord, local gradient and clipped allocations), select theta_j times actual normalized strict Schur geometry cone. On this selection original G=Q/2+H with actual H≥0 and, on compact interior, H≥c_g w(B²+m²) uniformly. Therefore retain exactly matching half original Q AND this true positive net H; or drop only nonnegative H for upper bound. No Qstar from an older allocation selected, no duplicate pressure/geometry credit, no D3. Same source prefactor nu c/3 and shell measure retained. Selection only partitions source terms, not differentiating stock. If using a moving spectral indicator in new stock, its full material derivative/diffusion interfaces would have to be kept as in earlier defect audit. No assumption cone persists or is eventually reentered; signed H outside remains actual open source. Prior adverse exact R³ m=0 witness G<0 demonstrates why even large relative gradients do not guarantee this sign globally. Other residual pressure/geometry terms unchanged. No global regularity claim.


## 5. Explicit uniform normalized 3D neighborhood (conservative, not optimized)
Over reference x in [9/20,1], A/w≥I/4. The two Schur cubic numerators exceed 1.8 and 6.7, their denominators at most 8 and 52, and x≥9/20, kappa=1/4, so Schur/w≥I/100; z entry at least 9/20. ||C/w||≤15/8 since ct≤1/2, hence ||A^-1 C||≤15/2. With z=B+A^-1 C m,
|B|²+|m|²≤2|z|²+[2(15/2)²+1]|m|²≤2|z|²+114|m|².
Thus H6/w≥I/12000 uniformly on whole reference family.

Use normalized vectors U/w,V/w and unit n; compare actual triple to a rotated reference triple by maximum Euclidean distance epsilon≤1/2. Normalized actual speeds are within epsilon of reference 1; normalized directions differ by at most 4epsilon. ||K−K_ref||≤6epsilon, ||v/w−v_ref/w_ref||≤(12+13/2)epsilon=18.5epsilon, because ||d/w||≤2. Since ||v/w||≤13/2 and E_N is linear in v with direction tensor, direct triangle bound ||Delta E_U/w|| and ||Delta E_V/w||≤5(13/2)·4epsilon+3·18.5epsilon<186epsilon (Delta here difference from reference, not endpoint difference symbol in blocks). Consequently endpoint-difference and endpoint-sum normalized matrices each vary by ≤372epsilon. Dh globally Lipschitz with conservative constant5, average norm P_h/w≤2, difference C_h/w≤4. Therefore ||Delta(S/w)||≤6·2 epsilon+(13/4)·5epsilon=28.25epsilon, ||Delta(D/w)||≤6·4epsilon+(13/4)·10epsilon=56.5epsilon. Normalized S inverse has norm ≤8, its difference ≤8²·28.25epsilon=1808epsilon. D/w norm≤13. Quadratic normalized D^T S^-1 D/w varies by at most (2·13·8·56.5+13²·1808)epsilon=317304epsilon. Thus normalized A variation ≤121.25epsilon, C ≤214.25epsilon, M_b ≤79698epsilon, full symmetric block norm variation ≤100000epsilon. Taking epsilon≤1/2400000000 yields **
H6/w≥I/24000** on an explicit entire common normalized neighborhood, with arbitrary positive scale w, arbitrary gradient variables and all unit n. This tiny radius is conservative analytic, not a numerically fit threshold. It verifies genuine generic 3D open sector even with nonplanar geometry, no need to enforce reflection symmetry in dynamics. Use only actual exclusive remaining source coefficient.
