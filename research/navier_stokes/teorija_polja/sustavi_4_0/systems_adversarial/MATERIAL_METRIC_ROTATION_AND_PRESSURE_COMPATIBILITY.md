# Material metric and three-axis rotation: pressure-relative acceleration versus transported circulation
2027-01-01. Exact full unforced incompressible R³ NS on smooth prefixes. Follows 1ba2a5ff. Physical material geometry across the three axes; no independent energy cost. GLOBAL REGULARITY OPEN.

## 1. Simultaneous deformation and rotation (DOKAZANO)
At one actual fluid particle let J be flow derivative from initial material labels, J'=AJ, J''=KJ, K=−H+ν∆A, det J=1. Use A=∇u, S=sym A, O=skew A and H=∇²p, all same fluid.
Define material metric C=JᵀJ, material relative-velocity matrix L=JᵀJ', and skew W=L−Lᵀ (three independent signed components). Then
 C'=L+Lᵀ, L=(C'+W)/2,
 W'=Jᵀ(K−Kᵀ)J=νJᵀ(∆A−∆Aᵀ)J=2νJᵀ∆O J.      (R1)
This is exact: the J'^T J' terms cancel from W′, as does full symmetric pressure Hessian. It does NOT mean pressure cannot indirectly rotate the Eulerian vortex or material polar frame. It means pressure has no DIRECT term in the material pulled-back circulation form. All three axes remain coupled through J and actual diffusion. With skew matrix [v]_×x=v×x, A−Aᵀ=[ω]_×, and Jᵀ[ω]_×J=det J[J^{-1}ω]_×. Thus axl(W)=J^{-1}ω, and R1 is precisely the viscous Cauchy invariant from 1ba2a5ff, not an added independent loss.

Full metric evolution:
 C''=2J'^T J'+2Jᵀ(−H+ν∆S)J
     = (1/2)(C'−W) C^{-1}(C'+W)−2JᵀHJ+2νJᵀ∆S J.           (R2)
The identity J'^TJ'=LᵀC^{-1}L retains the three cross-axis quadratic interactions; matrix order matters. C symmetric SPD, W skew. This describes six metric and three material rotation entries simultaneously. No singular eigenvector basis, all eigenvalue collisions legal on a smooth prefix.
Volumetric constraints:
 det C=1, tr(C^{-1}C')=0,
 tr(C^{-1}C'')=tr(C^{-1}C'C^{-1}C'),
 tr(C^{-1}JᵀHJ)=tr H=−tr A²=−tr[(C^{-1}L)^2], 
 tr(C^{-1}Jᵀ∆S J)=0.
The material trace of pressure is exactly the required volume compatibility, and its remaining tensor affects shape. These identities do not bound eigenvalues of C individually (reciprocal stretches allowed). No pressure trace discarded.

## 2. Polar rotation and geometric coupling (DOKAZANO)
Write J=R U, U=C^{1/2} SPD, R proper orthogonal, Ω_R=RᵀR' skew. Then
 L=U Ω_R U+ U U',
 W=2U Ω_R U+[U,U'],
 Ω_R=(1/2)U^{-1}(W−[U,U'])U^{-1}.                    (R3)
Noncommuting change of the three stretch axes contributes to actual polar rotation even if W is preserved (Euler) or its direct pressure torque is zero. This is the precise analogue of a deforming three-axis material frame, not a rigid body. For any measured metric C(t) staying SPD, U'(t) is obtained from the Sylvester equation U U'+U'U=C', with unique symmetric U' even at repeated eigenvalues. R′=R Ω_R, so C and W histories with initial R reconstruct actual orientation as well, without choosing discontinuous eigenvectors. W itself is set by actual viscous neighbor diffusion through R1. Near possible loss of invertibility, U^{-1} may become large despite det U=1; do not infer stable singular-time reconstruction from the smooth-prefix formulas.

## 3. Independent numerical replay from existing full 3D traces (NUMERIČKI)
Use already measured N48 irregular flow (seven material labels, 21 samples t=0:.01:.2, ν=.02) in local_three_axis_excitation/trace_volterra_coefficients.json. Compute C,C',W directly from J and A; integrate signed R1 and separately all three R2 sources (2J'^TJ', pressure, viscosity) in material coordinates with Simpson quadrature, without resetting labels. 
Pointwise max algebra residual over 147 rows:
J'^TJ' vs LᵀC^-1 L (factor 2) 1.17e−14;
axl(W) vs J^-1ω 2.74e−11;
full pressure trace compatibility 3.94e−13;
det J defect 5.67e−12.
Actual time integral reconstruction of W max Frobenius error 4.359e−4; C max Frobenius error 4.396e−5. .02 quadrature W 4.359e−4, C 4.378e−5. This uses finite Galerkin history with true full padded pressure; no continuum certificate.
Center actual C(.2) =
 [[1.174595,.318701,.203517],[.318701,1.142202,−.190472],[.203517,−.190472,.898857]].
Signed pressure contribution to C beyond initial and linear-in-time material metric:
 [[−.140825,−.032728,.023557],[−.032728,−.153793,.008631],[.023557,.008631,−.072985]].
Actual skew material circulation axial vector at center changes
 (−.723971,−1.632577,−4.679588)→(−.652726,−1.567215,−4.529551);
 predicted viscous-only signed change (+.071225,+.065219,+.149996), with same canonical pressure absent DIRECTLY from R1.
This verifies simultaneous deformation/rotation and the different physical roles of full pressure and viscosity. The pressure matrix need not have this sign in another case; the temporal total combines signed cross-axis matrix contributions, not scalar absolute values.

Reproducible exact numerical audit in local_three_axis_excitation/material_metric_rotation_audit.js using same measured trace, results material_metric_rotation_results.json. No new simulation asserted. ¾D₃ untouched.

## 4. NEXT / global physical gap
The same fluid can alter shape under full pressure while material circulation's direct change is viscous. This offers two mutually constrained geometric histories (C,W), not a universal bound: need restrict repeated stretching/rotation and full pressure-deviatoric coupling in one actual evolution, including handoffs and changing peaks. In particular no pointwise or finite-time determinant conservation alone excludes unbounded anisotropy as T approaches. Attack physical compatibility of C,W with neighboring pressure and diffusion, and compare the external periodic similarity candidate without assuming its validity or invalidity.