# True three-dimensional activation of a missing velocity direction
2027-01-01, 02:00 physical audit. One unforced incompressible finite-energy fluid on R³, ν>0. Smooth prefixes. Connect f86b8aa3 and 4801ec99 with active radius de7c6348. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. Rank classification is objective, not a component label
Define M=½∫u⊗u and Q=½∫AAᵀ, A=∇u. They are PSD and have the same kernel: eᵀMe=0 iff e·u=0 a.e.; eᵀQe=0 iff ∇(e·u)=0, which implies e·u=0 by L². A nonzero solenoidal finite-energy field on R³ cannot have rank one: u=e f implies e·∇f=0; a nonzero f constant along entire lines is not L². Thus possible ranks of a nonzero smooth R³ velocity field are 2 or 3. This does NOT classify regularity; rank is a physical structural property. Rank 2 means all velocities lie in a fixed plane at that instant; it does not mean independence of the third spatial coordinate.

## 2. Remove apparent activation caused only by rotating the plane
Suppose rank M(a)=2, n spans its null space, v_1,v_2 the two orthogonal plane directions. At a, n·u identically zero, so convection and diffusion of that component vanish and the exact full NS acceleration gives
 n·u_t(a)=−∂_n p(a).
Pressure is the sole instantaneous source in the missing global direction. Let U_perp=span{v_1·u(a),v_2·u(a)} in L² and P_0 its exact orthogonal projection. For a fixed n,
 ½||n·u(a+h)||₂²=h²||∂_n p||₂²/2+o(h²).
However, permit the optimal plane itself to rotate, n(h)=n+h b+o(h), b⊥n. Since the zero eigenvalue of M is simple, the minimizing direction has this expansion (the nonzero eigenspace can itself be degenerate). Expanding the quadratic form gives the stronger objective identity:
 λ_min(M(a+h))=(h²/2) inf_{b⊥n}||∂_n p−b·u||₂²+o(h²)
               =(h²/2)||(I−P_0)∂_n p||₂²+o(h²).
Proof: differentiable spectral projector for isolated zero eigenvalue, trial n+h b normalized gives upper estimate for each b, actual minimizing eigenvector has bounded first derivative and produces the matching minimum. Pure plane rotation is precisely the possibility ∂_n p=b·u; a residual >0 forces rank 3 immediately. No future plane choice can hide that.

For Q the analogous exact result is
 λ_min(Q(a+h))=(h²/2) inf_{b⊥n}||∇∂_n p−∇(b·u)||₂²+o(h²).
Viscosity still present in other directions but has no direct missing-component source at a. Vanishing residual is necessary, not sufficient, for a rank-two trajectory to stay rank two. If rank-two over an interval with differentiable n(t), its exact required equation is ∂_{n(t)}p=n'(t)·u, since D_t(n·u)=0; higher time compatibility remains. If the plane is fixed, this requires ∂_n p=0, hence p=0 for canonical L² pressure on R³. It is not justified to assume zero pressure or classify all such paths. A genuinely 2D translation-invariant nonzero field, independent of a spatial direction globally, is not finite-energy on R³; do not conflate an infinite periodic/2D control with this rank-two class.

## 3. Legal rank-two initial data with immediate rank-three pressure creation, even zero helicity
Choose real smooth compactly supported ψ₀(x,y) with det Hess_{xy} ψ₀ not identically zero, and nonzero smooth compactly supported even f(z). Set
 u=(f(z)∂_yψ₀, −f(z)∂_xψ₀, 0).
Take ψ₀=(x²+y²)/2 on a ball and smoothly cut it off. This is globally compact smooth finite-energy solenoidal rank 2, depending on all 3 spatial coordinates and with pointwise u·curl u=0 (horizontal components share f). q=tr A²=−2f(z)² det Hess_{xy}ψ₀ is not zero. The unique canonical pressure is even in z, and ∂_z p odd and nonzero: otherwise p is independent of z, and p∈L² by Riesz-transform stress relation implies p=0, contradiction. Both horizontal velocities are even in z, so ∂_z p is orthogonal to them exactly; the gradient versions are also orthogonal after summing coordinate derivatives (x,y derivatives have opposite parity, z derivatives opposite parity too). Hence
 λ_min(M(a+h))=h²||∂_z p||₂²/2+o(h²)>0,
 λ_min(Q(a+h))=h²||∇∂_z p||₂²/2+o(h²)>0
for sufficiently small h>0. This is genuine creation of an independent third direction by full pressure in a single unforced R³ solution; not rigid rotation, forcing or choice of coordinates. Initial helicity zero does not prevent this physical mechanism. No global existence conclusion for this class follows from the local activation.

## 4. Link to actual concentration radius, including multiple active maxima
C_r(t,z)=(r/ν²)∫w AAᵀ, w=φ((x−z)/r)>0, tr C_r=F. On any nonzero snapshot the positive weight ensures ker C_r=ker Q. At a rank-two time a and fixed r,z, the smallest eigenvalue expands
 λ_min(C_r(a+h,z))=(r/ν²)h² inf_{b⊥n}∫w |∇(∂_n p−b·u)|²+o(h²).
If x-dependent weights move on a smooth prefix, the same expansion holds with their limiting weight, since the null initial direction kills the zeroth order term. At active radius r(t), centers z(t) may switch; for any sequence h→0, active centers lie in compact set and subsequences converge to an active center at a. Uniform weighted perturbation on compact radii/centers follows from H¹ differentiability and bounded weights. If ∇∂_n p is not in the span of the two gradients globally, each limiting positive-weight residual is nonzero (finite-dimensional span closed), continuous in r,z, and has strictly positive minimum over the compact active set. Therefore λ_min(C_{r(a+h)}(a+h,z))≥c h² for *every* active center z and short positive h, including a change of active maximum. Its trace stays ε² by definition; the new principal share must be supplied by a redistribution of the other directions. The parity example in §3 satisfies this strict condition.

This is why the active-radius scalar alone loses relevant physics. Always keep full gradient covariance with three principal shares and all signed off-diagonal couplings; pressure can activate a missing degree of freedom, while global kinetic pressure trace remains zero. Pure direction rotation is separable by the geometric residual; it is not a new scalar energy. The exact active envelope and cumulative viscosity clock from de7c6348 are unchanged. The strict positive viscous cost on branch A remains a genuine same-ledger statement; initial rank-two activation does not imply it can or cannot renew indefinitely.

## Status
DOKAZANO: objective rank 1 exclusion, exact rotation-adjusted third-direction activation formula for M and Q, legal compact R³ rank-two zero-helicity witness, strict activation at all active concentration centers. UVJETNO: rank-two persistence must satisfy exact pressure/rotation relation throughout actual time, no proof it can universally persist; no class-level regularity claim. OTVORENO: cumulative shared source and reorientation on full actual histories, and all A/B paths. No use of ¾D₃.
