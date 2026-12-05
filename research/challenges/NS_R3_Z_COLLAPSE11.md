# NS R3 Z-COLLAPSE11 — pressure quadrupole and exact isolated-swirl self-attenuation

Research-only sequel to #281 (dedicated CI 47563303682 success). Actual classical incompressible unforced NS on R3, nu>0, smooth finite-energy H^s prefix with sufficient derivatives, pressure normalized by the usual decaying Poisson solution. The explicit test data below are smooth compactly supported solenoidal velocities, so local classical well-posedness applies. No symmetry assumption for the universal problem, no claim of novelty/global regularity. Main, native registry, proof memory, scheduler unchanged.

## 1. Exact pressure quadrupole, sign and cutoff accounting

Put A=grad u, S=(A+A^T)/2, w=|curl u|, q=tr(A^2)=|S|^2-w^2/2. Then -Delta p=q=partial_i partial_j(u_i u_j). The isotropic/contact term of Hess p is -q I/3. For any spatial point x and unit vector e define
    J_e(r)=(1/(4pi)) int_S2 (3(e·n)^2-1) q(x+r n) dOmega(n).
The trace-free directional pressure Hessian has the exact representation
    e^T Hess(p)e = -q(x)/3 + int_0^infty J_e(r) dr/r.
This follows from the distributional Hessian of 1/(4pi |r|). At a smooth point, constant and linear Taylor terms vanish by angular symmetry, so J_e(r)=O(r^2) at zero. Since q is in L1 on an H1 slice, the outer integral converges absolutely beyond any positive radius. This formula selects the spherical harmonic of degree two, not the radial mean or every anisotropy indiscriminately. No pointwise sign follows from the formula.

Let chi be a fixed smooth radial cutoff in the scaled radius, 0<=chi<=1, chi=1 for s<=1 and chi=0 for s>=2. Split the trace-free directional part into N_e=int chi(r/R) J_e(r) dr/r and F_e=int (1-chi(r/R)) J_e(r) dr/r. The far part is a spatial integration kernel (1-chi) (3(e·n)^2-1)/(4pi r^3) acting on q. Integrating by parts twice onto this smooth far kernel gives |F_e|<=C_chi E0 R^-5 uniformly in x,e, since its second derivatives are bounded by C_chi R^-5 and int |u|^2<=2E0. The constant here absorbs cutoff derivatives; this is not the sharp split of D^4 Newton kernel in #281 and the same numerical constant cannot simply be reused. All cutoff-derivative terms are retained. For any hypothetical finite maximal time T set tau=T-t, L=log((T-t0)/tau), and R^5=E0 tau^2 (1+L)^2 (E0>0). Then tau^2 |F_e|<=C_chi/(1+L)^2, integrable in L, uniformly in x,e. Zero energy is trivial.

Writing Var_r(q) for the spherical mean square deviation from its mean, Cauchy-Schwarz and the exact spherical average of (3 cos^2 theta-1)^2=4/5 give
    |J_e(r)|<=2/sqrt(5) sqrt(Var_r(q)),
    |N_e|<=2/sqrt(5) int_0^(2R) sqrt(Var_r(q)) dr/r.
A sufficient bound can instead use the signed negative part of J_e in the direction relevant to bridge reactivation. Both are conditions on the full q, not on vorticity alone. No uniform critical-time bound for this near integral is established.

## 2. Local directional depletion condition

At a point where the middle strain eigenvalue lambda2 is simple with unit eigenvector e2, the material derivative obtained from the full strain equation is
    D_t lambda2 = nu e2^T Delta S e2 - lambda2^2
                 + |S|^2/3 + w^2/12 - (omega·e2)^2/4
                 - N_e2 - F_e2.
In particular at lambda2=0, if omega aligns with e2 and w^2>2|S|^2, the local isotropic production term is strictly negative. If
    w^2/6 - |S|^2/3 >= nu e2^T Delta S e2
                        + int chi(r/R) [-J_e2(r)]_+ dr/r + |F_e2|,
the material derivative there is nonpositive. This is only a sufficient pointwise sign criterion for simple eigenvalues, not a global maximum principle: the projected Laplacian is not necessarily the Laplacian of lambda2, eigenvalue collisions require care, and alignment and the stated margin are not universal. The local isotropic term can also create positive strain when vorticity is not aligned. These identities refine what must be controlled, rather than assuming pressure anisotropy always has one sign.

## 3. Exact compact pure-swirl class and central second time derivative

Consider u0(x)=a f(|x|)(-y,x,0), a>0, f smooth radial, identically 1 on r<=h for any h>0 and identically 0 outside some finite radius. This is smooth, compactly supported and divergence-free, for any such radial envelope, without a monotonicity assumption. At all nonzero radii, with t=cos(theta)=z/r,
    q(r,t)=-2 a^2 f(r)^2 -2 a^2 r f(r) f'(r)(1-t^2).
At the origin q(0)=-2 a^2, S=0, omega=2a e_z. Exact angular averages are <3t^2-1>=0 and <(3t^2-1)(1-t^2)>=-4/15. Hence
    J_z(r)=(8/15) a^2 r f(r) f'(r),
    int_0^infty J_z dr/r=-(4/15)a^2.
The boundary term uses only f(0)=1 and f(infty)=0, irrespective of how quickly or nonmonotonically the envelope transitions. Rotational symmetry of q makes the Hessian diagonal at the origin with H_xx=H_yy, and its trace equals 2a^2. Therefore the exact full pressure Hessian at the origin is
    H=diag(4/5,4/5,2/5) a^2.
All spatial derivatives of S vanish inside the flat solid rotation core at t=0. The strain equation there gives
    partial_t S(0,0)=diag(1,1,-2) a^2/5.
This is the actual initial derivative from the local smooth NS solution, not an externally specified pressure. The initially triple-zero strain has two emerging positive eigenvalues, including lambda2=a^2 t/5+o(t) as time t decreases to zero from above. Hence m>0 locally for small positive times; collapse/loss of all initial strain does not make the strain bridge invariant.

The entire initial vorticity is constant on the core, with initial S=0 there. Thus the full vorticity equation gives partial_t omega=0 identically on the core at time zero. Differentiate it once in time at the origin: all transport terms vanish (u0(0)=0, grad omega0=0 there), and Delta partial_t omega=0 because partial_t omega vanishes on an open ball. The result is
    partial_tt omega(0,0)=partial_t S(0,0) omega0(0)
                         = -(4/5)a^3 e_z.
Consequently
    |omega(0,t)|=2a-(2/5)a^3 t^2+o(t^2).
The origin remains a material point by inversion symmetry and uniqueness (u remains odd). For each such datum, central vorticity strictly decreases for sufficiently small positive times. No uniform duration or monotonicity for later times is established. This is exact local self-attenuation in a nontrivial infinite-dimensional class of radial envelopes, together with a negative control against identifying middle strain reactivation with growth of the same local vortex. It does not imply all vortices evolve like this one. In particular it says nothing about a global maximum located elsewhere.

For the scaled family f(r)=f_*(r/h), a=b nu/h^2 with b>0 fixed, E0 is a positive constant times a^2 h^5= b^2 nu^2 h. Thus arbitrarily small core size and total energy are compatible with pressure Hessian of order nu^2/h^4. A critical-scale near quadrupole need not vanish just because the physical core shrinks. These are valid initial slices, not a singular trajectory.

## 4. General initial pure-swirl cancellation

More generally u0=a F(x^2+y^2,z)(-y,x,0) for arbitrary smooth compactly supported F on the physical half-plane (or sufficiently decaying smooth fields) has zero divergence and omega^T S omega=0 pointwise at time zero. In cylindrical coordinates the pure azimuthal velocity produces meridional vorticity and S has only off-diagonal azimuthal-meridional entries, so the contraction vanishes. The exact global enstrophy identity then gives
    Z'(0)=-2nu ||grad omega(0)||_2^2<=0.
This is not a claim that pure swirl is an invariant class of NS: radial/axial velocity is generally generated immediately, as Section 3 demonstrates. Neither a fixed axis nor a pure-swirl decomposition of arbitrary initial data is justified for universal regularity.

## 5. Reproducibility and next obligation

Actual local SymPy replay of the full gradient trace, exact angular coefficients, pressure Hessian, strain derivative, central second vorticity derivative coefficient and general pure-swirl cancellation passed. Legendre projection tested for degrees 0..6. The analytic integrations and use of the PDE determine the statement; the replay checks algebra, not time integration or independent continuum review. No native CORE run for this adapter. Dedicated CI requested, independent continuum review PENDING, universal regularity UNKNOWN. Literature context: Buaria and Pumir, J. Fluid Mech., role of pressure in intense velocity gradient dynamics, arXiv:2308.03902; their numerical conditional statistics are not a universal proof. Next obligation: control the signed near quadrupole and local anisotropic deformation/eigenframe contributions in the SAME general solution, or develop a global signed enstrophy estimate not requiring pointwise closure, then connect to the conditional axial budget #279–280. Do not equate exact early-time attenuation of isolated pure swirl with global regularity.