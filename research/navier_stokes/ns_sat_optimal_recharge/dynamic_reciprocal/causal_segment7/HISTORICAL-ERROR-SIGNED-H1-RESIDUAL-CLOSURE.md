# Historical NS residual closure without a checkpoint reset: signed H1 stability and full Bernstein residual
Original axial periodic 3D NS witness, ν=.001, raw-pressure f event. 25 December 2026. **Rigorous a posteriori continuation inequality and implementable residual representation; actual full historic residual has not yet been evaluated. No four-decimal continuum certificate.** R_rem open; physical 3/4 D3 untouched. Perturbation error dissipation in the proof is a separate mathematical difference energy, not extra physical dissipation or an allocation in R_rem.

## 1. Exact signed perturbation equations
Use Fourier-periodic domain 2π normalized measure, real solenoidal approximate center v(t) continuous piecewise C¹ (or explicit jump accounting), and true smooth u on its existing interval. Full projected residual r=v_t+P(v·∇v)−νΔv, computed BEFORE any spectral restriction. Let e=u−v, E=||e||₂, X=||∇e||₂, Y=||Δe||₂. The error solves
e_t+P(v·∇e+e·∇v+e·∇e)−νΔe=−r.
Both transport terms v·∇e and e·∇e vanish from L² energy, as do pressure and orthogonal projection. The exact signed energy is
(1/2)(E²)' +νX²=−∫eᵀ S_v e−∫ e·r.
Define α(t)=sup_x (−λ_min(S_v(x,t)))≥0, B(t)=sup_x |∇²v|_F, R_j(t)=||∇^j r||₂ (j=0,1).
E′≤α E+R₀. Use the actual strain, not velocity sup or assumed contractivity.

Differentiate the error once in space and test against ∂_j e. Write matrix G_e=(∂_j e_i), G_v=(∂_j v_i), symmetric S_v. Both undifferentiated transports vanish again. The two linear differentiated contractions are exactly
−∫ S_v:(G_eᵀG_e+G_eG_eᵀ).
The skew parts of G_v cancel before estimation; the tensors in parentheses are positive semidefinite. Therefore this sum is ≤2α X². The remaining linear Hessian contraction is −∫∂_j e_i e_k∂_{jk}v_i, ≤B E X. The self cubic is −∫ G_e : (G_e²) [with indices explicitly −∑_{ijk}∂_j e_i ∂_j e_k ∂_k e_i], bounded by ∫|G_e|³. Pressure and Leray still cancel at this derivative level. No loss of a fixed sign or double perturbation diffusion.

## 2. Explicit periodic Sobolev constant and SMALL error absorption, avoiding high moment growth rates
For each component g of G_e (mean zero), normalized Hausdorff–Young at p=3 gives ||g||₃≤||ĝ||_{ℓ^{3/2}}. Weighted Hölder gives
||ĝ||_{3/2}≤(∑ |k|^{4/3}|ĝ_k|²)^{1/2} (∑_{k≠0}|k|⁻⁴)^{1/6}.
Interpolate the first sum between ||g||₂ and ||∇g||₂: |||D|^{2/3}g||₂≤||g||₂^{1/3}||∇g||₂^{2/3}. Extension to matrix G_e via Minkowski in L^{3/2} then Hölder across components yields
∫|G_e|³≤(∑_{k≠0}|k|⁻⁴)^{1/2} X Y².
For max norm shell n, # k=24n²+2, |k|≥n, and ∑n⁻²≤2, ∑n⁻⁴≤4/3 (elementary integral bounds). Thus lattice constant squared ≤48+8/3<64, and the cubic ≤8 X Y². This gives
**(1/2)(X²)' +(ν−8X)Y² ≤2α X²+B E X+R₁ X.**
When X≤ν/16, at least ν/2 of ERROR damping remains. Therefore X′≤2α X+B E+R₁ under that bootstrap, including X=0 interpreted through regularization. This is derived from the exact full signed perturbation equations, not an assumption of decreasing perturbations. Small X is to be demonstrated by actual carried error. Here ν=.001 implies practical bootstrap threshold X<.0000625.

On slab [t_i,t_i+h] with verified nonnegative upper envelope constants α_i,B_i,R₀i,R₁i, use actual previous bound E_i,X_i:
E_{i+1}bar=(E_i+hR₀i) exp(α_i h),
X_{i+1}bar=(X_i+h(B_i E_{i+1}bar+R₁i)) exp(2α_i h).
If X_{i+1}bar<ν/16, the bound holds on the whole slab by first-exit bootstrap, and one may proceed to the next slab using these actual values. Use rational outward exp or interval arithmetic. If any slab fails, refine approximation/actual residual, refine signed linear estimate, or honestly fail certification; do not zero inherited errors. At change of approximation center add exact jump norm to each E,X (and material positions), or choose continuous interpolant. This gives smooth continuation to a finite numerical horizon if the bound passes all slabs: on classical lifespan u=v+e has bounded H¹ and usual local strong continuation applies. It says nothing about arbitrary time or global regularity, and H¹ control alone does not bound f endpoint acceleration or f″.

A verified earlier analytic norm ||e||_{σ,ℓ1} yields E≤||e||_{σ,ℓ1}, X≤σ⁻¹||e||_{σ,ℓ1} since x exp(−σx)≤1/σ and |k|₂≤|k|₁. Thus actual initial local original axial proof to t=.00003125 (CORE independent audit; σ≥.09947209117, ||e||≤1.585538349e−7) provides E<1.586e−7, X<1.60e−6, both below the bootstrap threshold, without resetting to a numerical checkpoint. Actual residual slabs thereafter have not yet been certified. This is different from earlier expansion degree-8 proof; no transfer between different initial fields.

## 3. Full polynomial residual via Bernstein, no discarded generated modes or separate absolute bounds
For each time slab τ=(t−t_i)/h and finite Fourier center v=∑_{j=0}^p V_j B_{j,p}(τ), choose exact dyadic or rational projected Fourier coefficients V_j, preserving reality, solenoidality and interval-enclosed rounding. Then derivative coefficients are p(V_{j+1}−V_j)/h. For any bilinear convolution,
B_{i,p}B_{j,q} = [binom(p,i)binom(q,j)/binom(p+q,i+j)] B_{i+j,p+q}.
Degree elevate all derivative and Laplacian terms to degree 2p before forming the actual SIGNED residual coefficients. Elevation from p to n uses ∑_i V_i binom(p,i)binom(n−p,k−i)/binom(n,k). At each k,time-coefficient form full
r_j(t)= (v_t elevated)_j + (P(v·∇v))_j −ν(Δv elevated)_j.
Include every generated mode up to the summed supports; missing approximate high modes are residual terms, not an omitted spectral tail. Each coefficient of convolution can be computed exactly via rational convolution or certified integer/interval FFT, not ordinary float FFT declared exact. All roundoff of chosen approximation and all evaluation residual uncertainty must enter the coefficient intervals. Because Bernstein basis is nonnegative and sums to 1:
sup_slab ||r||₂ ≤ max_j ||r_j||₂,
sup_slab ||∇r||₂ ≤ max_j ||∇r_j||₂.
This retains coefficientwise cancellation between linear and nonlinear terms across the entire slab. Analogous upper bounds on α and B from actual coefficient moments or rigorous spatial grid plus Lipschitz bounds on S_v (Weyl eigenvalue estimate). Piecewise cubic Hermite and degree5/7 jet interpolation can use actual endpoints from same history; exact v coefficients need not be the exact NS solution. Only residual quality and inherited error matter, not nominal integrator order. No declaration of RK4 accuracy from dt/2 agreement. 
Companion verifies 2561 exact rational Bernstein identities, elevation, derivative, lattice shell counts. This validates algebra, not the historical residual values.

## 4. Target observable versus global error, and exact adjoint identity
For the actual augmented state z=(e,η_X,η_Y), linearize full NS and material ODE about v, approximate trajectories. Let L(t) be the actual projected tangent operator including coupled pair cross terms, r_aug full PDE+particle ODE residual; z′=L z−r_aug+N(z), N the exact quadratic/nonlinear remainder. In a sufficiently smooth space where pressure observables and evaluation are defined, integrate adjoint ψ′=−L*ψ with ψ(T)=D f(v(T),X̃,Ỹ). Then exact duality
f(u(T),X,Y)−f(v(T),X̃,Ỹ)
= <ψ(0),z(0)> −∫<ψ,r_aug> +∫<ψ,N(z)> + R_f(z(T)),
where R_f is exact endpoint Taylor remainder. Pressure variation must be solved by actual differentiated Poisson, endpoint evaluations include displacement, and all approximate adjoint residuals (including modes outside its cutoff) enter when using a numerical ψ. This representation preserves signed contributions rather than forcing norms to follow worst alignment. It is not a bound until true error tube, adjoint residual, endpoint regularity and R_f are controlled. Finite-dimensional adjoint without tail is not a continuum certificate.

H¹ error can be combined with a rigorously inherited high regularity tube or parabolic smoothing for pointwise velocity, pressure and trajectory errors, using interpolated H^s norms. Specifically H¹ by itself cannot certify |f″|≤297 or endpoint errors 10⁻⁵; do not erroneously apply point-evaluation to H¹ in 3D. Required high derivatives, pressure and true particle history still need a genuine tube, never reset.

## 5. Current status / explicit blocker
Actual N192 dyadic coefficient audit 51841372671 success: .5615 M₀..M₅ ≤[34.86880,197.60540,2061.82899,36433.72086,926034.44806,29576382.20021]. Crude constant-center restart residual bound ≈7004.56 and hypothetical tiny local slab only ~3.57e−13 at δ=1e−8; absolute curvature majorant ~2.77e16 (not measured curvature, no evidence actual f″ exceeds 297). Native fields available .5615,.6,.65,.66825, not actual .58/.59 full states; dense replay ongoing. Full real signed jets 51841379950 ongoing. The actual residual history from exact t=0 to this event has not been evaluated, and no global regularity or four-decimal certification is established. Keep frozen original forecast and all new ones unchanged. Reserve 3/4 D3 physical intact.
