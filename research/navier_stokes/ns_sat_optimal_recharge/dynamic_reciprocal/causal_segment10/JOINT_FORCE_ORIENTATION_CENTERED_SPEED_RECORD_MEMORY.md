# Joint force orientation, centered velocity covariance and actual record memory
28 Dec 2026. **Exact signed coupling on smooth R³ NS prefixes.** No new field evolution, no disturbance of NEMESIS. A read-only reduction of already accepted sampled periodic data is separate. **GLOBAL REGULARITY — OPEN**, 3/4 D3 untouched.

## 1. Orthogonal shape coordinates of the same fluid
Use U=||u||²,Z=||∇u||²,A=||Lu||², L=−Δ, N=−Π((u·∇)u), u_t=N−νLu, <N,u>=0. For U>0 and f=||N||>0 let
e=u/√U, n=N/f, c=Z/U, C=Lu−cu, V=||C||²=A−Z²/U,
ℓ=<n,Lu>=<n,C>, R=f−νℓ=−<n_t,u>, C_perp=C−ℓn.
Thus e,n orthonormal, C_perp⊥u,n, and
u_t=R n−ν C_perp−ν c u,
√U e_t=R n−ν C_perp,
Z′=2ℓR−2ν(A−ℓ²).
In particular on Z′>0 necessarily ℓ>0,R>0. All expressions can be computed without dividing by ℓ, V or a covariance. If N=0, use P_h=0,Z′=−2νA,u_t=−νLu, and the original full-force entropy equations; n′ equations only on open f>0 intervals, never assume a uniform lower bound f or U. No reset of the continuous entropy, record or memory across zeros.

Let h=h0(M/Z0)^.25, S_h=∫(s−h)_+³/3, J_h=∫(s−h)_+², s=|u|. q_h=(s−h)_+²u/s, λ=<q_h,u>/U≥0, q_perp=q_h−λu. From full Leray <N,q_h>=P_h (the full raw advective term integrates to zero against this radial test). Define
η=<n,q_perp>, d=q_perp−η n, Q=||q_perp||².
Then η=P_h/f, ||d||²=Q−η², d⊥u,n. As in full3DNS audit, Q=U Var_{s²dx/U}((s−h)_+²/s). The actual cubic viscosity and shape evolution obey exactly
D_h/ν=λ Z+ℓη+<C_perp,d>,
S_h′+h′J_h+νλ Z=Rη−ν<C_perp,d>.
They are the same original partial viscosity and cubic pressure, not an additional energy.
The full Gram determinant gives
|D_h/ν−λZ−ℓη|²≤(V−ℓ²)(Q−η²).
This includes both degenerate boundaries without division. A large orientation action ℓR alone does not impose the sign or size of ηR; their second vector is the actual centered velocity-shape test.

## 2. Exact shared temporal dynamics of ℓ and η
Since <n′,u>=−R and <n′,n>=0, write n′=−(R/U)u+z, z⊥u,n. Then
ℓ′=−cR+<z,C_perp>+<n,L u_t>,
η′=<z,d>+<n,(H_h−λ I)u_t>+h′<n,∂h q_h>,
where H_h=D_u q_h is the actual Hessian, ∂h q_h=−2(s−h)_+u/s. The λ′u term cancels exactly against n. In particular centering makes the necessary component −(R/U)u of force rotation vanish directly from η′, while it remains in ℓ′ as −cR; its influence on η is through the centered Hessian covariance and transverse tilt. This is a genuine coupling obstruction, not assumed decorrelation.
The derivative of the force itself is the exact full NS N_t=−Πdiv(u_t⊗u+u⊗u_t), with actual u_t. The term <n,L u_t> can be written <∇n,∇u_t> on a smooth prefix; no H4 bound assumed for future. For arbitrary real coefficients a,b, the shared transverse tilt satisfies
|a[ℓ′+cR−<n,L u_t>]+b[η′−<n,(H_h−λI)u_t>−h′<n,∂h q_h>]|²
≤||z||²[a²(V−ℓ²)+2ab<C_perp,d>+b²(Q−η²)].
This is the actual 2×2 Gram law of the two projections of the SAME transverse force rotation; it has no universal strictly positive lower eigenvalue. The full time dynamics has to control the common cross, not absolute maxima of each. H_h−λI may be indefinite (radial and tangent eigenvalues differ); no sign is asserted. Keep the unnormalized full Leray derivative from 19f60a5 at f=0, rather than inventing an angular jump.

## 3. Record memory in the SAME joint law
M=max_{s≤t}Z(s), X=M/Z0, w=1/(1+log X). Let m=(log M)′≥0 a.e. and χ=1 on the active increasing true record, zero otherwise; m=χ Z′/Z a.e. on completed smooth prefixes. B=w S_h+(h/4)J_h≥0 and α=2χ B/Z≥0. This uses actual running-max derivative; no interpolation of sampled M, no derivatives of χ taken. Then with S=S_h
(wS)′= wR(η−αℓ) − νw[λZ+<C_perp,d>−α(A−ℓ²)].
Also the genuine critical pressure-minus-memory surplus is
w P_h−w B m =w R(η−αℓ)+νw[ℓη+α(A−ℓ²)].
The first equality is equivalent to the original wS′, moving h and memory law by substitution of exact Z′. D_h remains the original physical cost in the second equality; never interpret the first weighted entropy decline as proof of physical D_h finiteness. Off record α=0. On positive records R>0, but the memory-centered alignment η−αℓ=<n,q_perp−α C> still has unknown sign. At other times R may change sign; no universal ordering assumed.
This form isolates exactly the common physical object to attack: force orientation relative to the speed covariance and enstrophy direction with actual active record weight, plus the paired viscosity cross. A finite cumulative estimate on the remaining HH pressure-minus-memory is not provided by a pointwise alignment identity or by the old Z^-2 tangent clock. The previously proven necessary harmonic lower bound remains; no extra reserve used.

## 4. Read-only existing field reduction, not a certificate
Use previously archived 545cf18847669e7fc9c08cefbf7901451cd852ce NEMESIS_ACCEPTED_DOUBLING_ANGULAR_CUBIC_SAMPLES.json and its already computed q_u, nu_q, P_native_q, S_h,J_h,w,Z,A,f,ℓ for the selective h0=2 diagnostics. For each of 12 selected tangent fields, use native q/force pairing P and original cubic viscosity from −nu_q; compute η=P/f, λ=q_u/U, <C_perp,d>=−nu_q/ν−λ Z−ℓη. For the diagnostic conditional on actual increasing record M=Z, use α=2B/Z. The two sides of the reconstructed weighted entropy rate agree within 9.10e−13 absolute across all lanes, numerical roundoff scale. In the four primary samples:
|t|η|αℓ|η−αℓ|wR(η−αℓ)|remaining viscous shape rate|conditional weighted entropy rate|
|---:|---:|---:|---:|---:|---:|---:|
|0|.06202851|.24294232|−.18091381|−30.99849|−.00003064|−30.99852|
|.03|3.21925400|14.41946961|−11.20021561|−1605.37585|−.00004416|−1605.37589|
|.06045|1.22701576|16.56926752|−15.34225176|−1611.76554|−.00004071|−1611.76558|
|.06079715863|1.19023499|16.55843817|−15.36820318|−1609.07782|−.00004043|−1609.07786|
Raw η is positive, while memory-centered alignment is negative in all 12 diagnostic samples. This is explicitly a conditional **record-weighted** effect in one numerical periodic history, not actual full entropy monotonicity (unweighted S_h first rises), not uniform on arbitrary records, and not a continuous-time certification. Off-record η remains positive in these same algebraic samples; do not conclude that actual off-record states have these signs. All sampled data already existed, no new calculation of future fluid state, no system interruption.
The sample reduction independently checks only the algebraic recombination, not the new unsampled transverse tilt derivative or its cumulative integral. The original signed pressure quadrature errors, projected native/full difference, and actual strict first-record scope remain unchanged. Global regularity open.
