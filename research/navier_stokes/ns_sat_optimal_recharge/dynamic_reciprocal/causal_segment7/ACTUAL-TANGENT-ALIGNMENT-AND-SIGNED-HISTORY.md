# Actual sustained error alignment and exact local degree4 center

## 1. Actual tangent perturbation, pressure, and viscosity

Unforced periodic T³, normalized volume mean. Base shear v=A exp(-νt)sin(y)e₁ is an actual exact full NS solution with constant pressure. For A,B,C,ν>0, the solenoidal tangent field
  w₂=B exp(-νt) cos z,
  w₁=-(C+ABt) exp(-2νt) cos y cos z, w₃=0
satisfies exact projected linearized NS. Indeed v·∇w=0, w·∇v=AB exp(-2νt)cos y cos z e₁ (itself divergence-free); the Laplacian eigenvalues are 1 for w₂,2 for w₁; derivative of the factor C+ABt matches this actual source. Pressure tangent zero, no forced modes/aliasing.

The negative-strain feeding density is pointwise -wᵀS(v)w=AB(C+ABt)exp(-4νt)cos² y cos² z, nonnegative at every point throughout this same history. Viscosity is simultaneously genuinely dissipative:
  K=||w||₂²/2=(C+ABt)² exp(-4νt)/8+B² exp(-2νt)/4,
  K′=exp(-4νt) F(t),
  F(t)=AB(C+ABt)/4 -ν(C+ABt)²/2 -νB² exp(2νt)/2.
Both terms in dissipation retained. F″=-ν(AB)²-2ν³B²exp(2νt)<0. Therefore strictly positive endpoint lower bounds imply strict growth throughout the interval, without sampled-time inference. At t=0 production/viscosity ratio is AB C/[2ν(C²+B²)], unbounded as ν→0 or A→∞ (families of initial data/parameters, not fixed-data infinite trajectory). The pointwise negative alignment does not imply immediate damping. Equally it does not prove indefinite growth: F→−∞, and if F(0)>0 the strict concavity gives a unique later positive root; tangent w ultimately decays exponentially. No general universal waiting time inferred.

## 2. Quantitative actual fully nonlinear finite perturbation

Not merely a tangent: choose A=B=C=1,ν=1/100,ε=1/100. The exact mean-zero 2D3C full NS solution u=(f(y,z,t),εexp(-νt)cos z,0) has pressure constant, with scalar passive advection-diffusion f_t+εexp(-νt)cos z f_y=ν(f_yy+f_zz), f(0)=sin y−εcos y cos z. It is smooth globally by linear parabolic theory; throughout [0,1] compare same initial base history, no reset.

Write f=v₁+εw₁+η. Then η starts zero and obeys the same passive equation with source -ε²exp(-νt)cos z ∂y w₁. The elementary energy inequality drops only favorable ν gradient term and uses ||cos²z sin y||₂≤1/2. For t≤1:
  ||η||₂, ||∂yη||₂ ≤ (3/4)ε²,
  ||∂zη||₂ ≤ (3/4)ε²+(3/4)ε³.
The second bound uses derivative of cos²z (=-sin2z) norm of product with sin y=1/2, plus advective commutator εexp(-νt)sin z η_y. Thus ||∇η||₂/ε ≤1.51 ε. (This numerical cap is strictly conservative: sqrt of sum of squared component caps <1.07ε; using their sum 1.5075ε also works.)

Normalized actual perturbation W=(u-v)/ε=w+(η/ε)e₁. Exact nonlinear signed error energy identity applies: transport by u cancels; pressure cancels; only -WᵀS(v)W and ν gradient loss. Since W₂=w₂ exactly, deviation from tangent strain feed ≤(3/8)ε using Cauchy and ||cos y cos z||₂=1/2. Viscous deviation ≤ν[4(1.51ε)+(1.51ε)²], because ||∇w||₂<2. At ε=.01 sum <.005 by rational arithmetic. F(0)=6/25, F(1)>F(0); exp(-4νt)≥24/25. Thus actual normalized perturbation kinetic energy derivative strictly >9/40 through ENTIRE interval [0,1]. Positive viscosity, actual nonlinear PDE, same two histories. Not generic instability, no claim of singularity or infinite refeeding. Tangent alignment pointwise is explicit; actual finite W has rigorous signed integrated feed, not pointwise everywhere assertion. No relation to physical D₃ reserve expenditure. Both are periodic 2D3C examples; local small genuine three-dimensional perturbations retain strict finite interval growth by smooth finite-time stability, but this note does not claim an explicit R³ example.

## 3. Native adversarial finite catalogue, no continuum UNSAT

Actual tangent family grid A=1,2,4, B,C=1/2,1,2, ν=1/1000,1/100,1/10,1, T=1/4,1,2. Convex endpoint bounds use exact exp rational Taylor plus geometric remainder. All rows independently recompute initial signed trigonometric spatial averages and terminal bound; CORE original clauses verified against exact row predicates. The native run verifies a finite catalogue, not nonlinear real algebraic UNSAT or infinite history.

## 4. Higher degree actual all-mode local center

Independent signed Fourier center v(t)=Σ_{j=0}⁴ a_j t^j for the exact prior strongest seed, ν=1/46750. Coefficients from complete Fourier quadratic convolution:
  a_{j+1}=[P N_j−ν(-Δ)a_j]/(j+1).
No mode clipping. Full residual R=v_t−ν∆v−PN(v,v) has coefficients j<4 exactly zero, coefficients n4..8 fully included; R₄=−5a₅ exactly. Archived exact data `degree4_residual_norms_verified.json` and `degree4_center_polynomials_verified.json`. The latter computes P=<Av,N(v,v)> using raw N because A v is solenoidal; same P as projected, no loss, D=ν||Av||². P degree12,D degree8, derivatives exact. Local error and derivative enclosures from these polynomials still need actual bootstrap and residual correction; no new event claim here.

Action provenance:
- https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51818924834 (rational exact norms and native CORE)
- https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51819036189 (full signed center P,D polynomials).
