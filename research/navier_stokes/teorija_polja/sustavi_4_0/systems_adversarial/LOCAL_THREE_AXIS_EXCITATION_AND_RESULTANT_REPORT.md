# NEMESIS: local 3D excitation and signed resultant, actual moving peak versus original material particle
2027-01-01. User asked for geometric factors of all three components, realistic local impulse/linear/nonperiodic excitation and related scientific analogies. This is a finite periodic numerical test, NOT a proof of global regularity or of behavior on R³.

## 1. Physical measurement, not a scalar surrogate
At every sampled point on the same actual flow, record three Cartesian components of each vector and the local orthogonal frame (two tangent directions, actual vortex axis). The full physical resultants are
 D_t u = −∇p + ν∆u,
 D_tω = Sω + ν∆ω,
 (D_t−ν∆)(Sω) = −H_p ω − 2νΣ(∂k S)∂kω.
For vectors v_a in any of these balances the resultant is the signed VECTOR SUM, with squared length Σ||v_a||²+2Σ_{a<b}v_a·v_b, never the sum of magnitudes. Rotation to a different orthonormal measurement basis does not alter this sum; evolving frame derivatives do need frame terms. Along a labeled particle α controls radial stretch while the two components of b=(I−ξξᵀ)Sξ control turning together with viscosity. At a spatial vortex peak the five nonnegative orientation/curvature losses are exactly the sum from 451fc651. In the numerical table the local frame uses e3=ω/|ω| and deterministic orthonormal e1,e2. Individual signs of e1,e2 depend on frame conventions, while plane vector and axial component do not.

## 2. Numerical setup
Neforsirani Fourier Galerkin full 3D velocity on [0,2π]^3, ν=.02, dealiased component cutoff K=(N−1)//3, RK4, initially solenoidal by curl of smooth vector potentials. Gaussian-like anisotropic localized pulse is a smooth spatial impulse analogue (not a distributional Dirac input, no external time impulse). The near-affine linear field is constructed from −r×Ar/3 with trace A=0, smooth localization; sharp compact cutoff version initially underresolved is retained as pilot FAIL/REFINE. Its analytic-periodic sin-coordinate approximation has the chosen local linear strain as leading Taylor term, no linearized PDE. The irregular case overlaps three unequal separated localized 3D wave-free packets, neither axisymmetric nor periodically forced in time; periodic computational box is still used, not a claim of literal spatially nonperiodic simulation. All cases take exact nonlinear evolution with the actual canonical pressure from all retained-product frequencies on a padded grid PN≥4K+1. Common reference N96 potential Fourier coefficients and initial amplitude scaling per case ensure N32/N48/N64 use the same reference input projected to their respective spaces; amplitude about 5 in initial vorticity max. Reference discretization itself is finite. Numerical maximum on padded grid refined by Fourier-gradient BFGS, not certified global maximum. Five samples t=0,.05,.1,.15,.2. Actual material particle initialized at the first refined peak, then evolved with RK4 same stage drifts; simultaneously solve dJ/dt=A(X,t)J, J(0)=I, and report three singular values. No resetting particle at new peak. No dimensional reduction.

## 3. Results (NUMERIČKI)
All values below from N48, dt=.0025, common reference data. In parentheses the actual initial tagged particle at final time:
|case|peak t=0|.05|.10|.15|.20 (particle)|peak log rate at .20|
|---|---:|---:|---:|---:|---:|---:|
|pulse|5.013307|4.945194|4.849328|4.729533|4.589862 (4.589862)|−.645912|
|irregular|5.008790|4.932448|5.021667|5.155068|5.270694 (4.571520)|+.404117|
|linear_smooth|5.003846|5.473621|6.013661|6.587346|7.166000 (7.166000)|+1.601743|

The irregular field gives the particularly useful distinction: tagged particle declines throughout while the measured field maximum crosses to another neighborhood between t=.05 and .10, later growing. Peak-to-particle distances at sampled times are approximately 0,.08181,1.01563,1.00543,.99357, relative to their actual coordinates modulo box. This is a measured handoff, not an imposed reversal. In symmetrically centered examples pulse and linear_smooth, peak and material particle coincide at sample times. Therefore migration neither required nor excluded for every class.

Final axial α and five actual viscous rates:
|case|α|plane tracefree distortion|plane rotation|axial bending|axial magnitude curvature|transverse magnitude curvature|net|
|---|---:|---:|---:|---:|---:|---:|---:|
|pulse|−.46175|≈0|≈0|≈0|.04165|.14251|−.64591|
|irregular|+.65236|.00334|.00723|.00048|.04064|.19655|+.40412|
|linear_smooth|+2.07412|≈0|≈0|≈0|.04189|.43049|+1.60174|
This explains numerically that zero orientation loss does not force the magnitude peak to grow: the symmetric pulse has negative α, and amplitude curvature also damps. Conversely the near-affine symmetric core can grow substantially despite genuine amplitude curvature. Do not assign any of these signs universally.

Final combined higher response L(Sω) in local frame (e1,e2,ξ):
pulse (−1.82446,−.98530,−9.51378);
irregular (+2.48560,+2.89267,−9.54559);
linear_smooth (+6.16706,+3.81697,+6.05142).
In irregular, the true peak presently grows but its axial higher force is negative while the transverse channels are positive. This alone is not the material second derivative of the moving peak; frame and migration matter. All three raw Cartesian pressure, mixed viscosity, stretching, viscous and full resultants plus actual Galerkin material derivatives are saved in results.json.

Same labeled particle's three material stretch singular values at .20:
pulse (1.091726,.991214,.924100);
irregular (1.215767,1.071673,.767515);
linear_smooth (1.770416,.891368,.633676).
The determinant defect over five sample times ≤1.67e−11, yet the three axes undergo substantially different stretches. Volume conservation does not bound individual stretches.

## 4. Controls
N32→N48 maximum sampled peak differences pulse .00017735, irregular .00038221, linear_smooth .032594. N48 dt/2 differences ≤1.83e−10 in peak samples. N48→N64 linear_smooth maximum peak difference .00066612 and f difference .00068756. Maximum relative higher response residual vs actual Galerkin derivative: pulse N32 .0008452→N48 .00007092; irregular .0044882→.00026552; linear_smooth .0922012→.0029714→N64 .00033878. This is finite spatial and temporal control, not a rigorous continuum certificate. Material initial particle tracking done N48 (spatial and time convergence of peak control as above; particle trajectory refinement itself not separately completed). Old compact local-affine pilot is deliberately retained: N32/N48 differ strongly (end 4.6373 vs 3.6401, max F response relative errors .573/.079), hence FAIL for convergence. Never substitute smooth approximation as though it verified this distinct field.

## 5. Strongest physically faithful analogies from adjacent disciplines and primary research
- Rotational rigid-body / Frenet frame / quaternion kinematics: Gibbon, Holm, Kerr, Roulstone, https://arxiv.org/abs/nlin/0512034; and Gibbon's alignment work https://arxiv.org/abs/chao-dyn/9709003 use the axial rate α and turning χ=ξ×Sξ (χ=ξ×b here) plus full pressure Hessian for Euler and discuss NS. Our axial-transverse variables have clear classical precedents; no novelty priority claim. Full viscosity and moving peak must be retained for this project.
- Continuum solid mechanics and Lagrangian geometry: Haller's variational coherent structures https://georgehaller.com/reprints/variLCS.pdf. The actual deformation gradient J evolves J'=AJ, Cauchy–Green JᵀJ has principal stretch squares, det J=1 for incompressible flow. This is the natural three-axis analogue to tracking a deforming solid ellipsoid, and is now actually measured in the NEMESIS run rather than inferred from a snapshot of S.
- Signal/control theory and nonnormal transient response: Trefethen et al. https://doi.org/10.1126/science.261.5121.578. Even decaying individual linear modes can transiently grow in combination. Exact NS tangent equation around a chosen actual flow is h_t+u·∇h+h·∇u+∇π=ν∆h, div h=0. For a finite difference the additional (h·∇)h belongs on the left. Thus a Dirac/impulse response is meaningful for the tangent system with time-dependent evolution operator, not a universal linear convolution or superposition of three finite nonlinear experiments; no external forcing here. Use as a tested physical analogy only.
- Geometric direction criteria for the actual viscous PDE: Constantin–Fefferman, https://iumj.org/article/3627/. Their conditional regularity depends on coherence of directions in high-vorticity regions. Our experiments show why a single particle is not generally enough to measure the whole evolving field. The analytical bridge to an unconditional claim is still missing.
- Mechanical resultant vectors and pressure-work/flow analogies: true vector contraction and sign, e.g. pressure force and transport must use the same velocities and moments; hydraulic analogy does not replace full elliptic pressure or infer incompressible behavior from gas law.

## 6. Reproduction
Directory local_three_axis_excitation contains run.py (fixed same reference input, peak and full force comparisons), lagrangian.py (same plus actual tracer/J), pilot.py (old grid-normalized controls retained), results.json (raw 15 runs). Example Python invocation: OPENBLAS_NUM_THREADS=1 python lagrangian.py --N 48 --dt .0025 --T .2 --case irregular --out irregular.json.
User's new attachment DRNAS_Kauzalni_nazivnik_3DNS(1).pdf received and retained for follow-up. Its causal σ(t)=∫X²/(Λν³), b=exp(−σ−σ²) multiplies all three components, but gluing a flat numerator at a potential T does not imply stable reconstruction u=a/b. This is compatible with the measured actual geometry and separate deformation information; do not identify representation with regularity. Full independent attachment audit pending.

GLOBAL REGULARITY OPEN. Actual peak migration and three-axis signed evolution measured; no universal sign or proof of singularity. ¾D₃ untouched.