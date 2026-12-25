# Axial raw-pressure event: full-history residual dual identity, conditional error target, current barrier

This is an exact a posteriori representation, **not an event certificate**. Periodic original axial datum, ν=.001. Frozen prediction and R_rem unchanged, ¾D₃ untouched. Existing paired field trajectories and dense controls are numerical data, not a continuum reset.

## Actual data and sufficient target
The independently supplied dense original axial half N192 values at t=.58825,.588375,.5885 are +.01390089881685,−.00032881122749,−.01455724349959; quarter agrees within 2.2e−11 and N224 values +.01389785029,−.00033189325,−.01456035934. These are numerical centers only. Existing interpolation proof needs genuine historical endpoint errors ≤.001 and uniform |f″|≤297. Existing exact axial partial bounds (17,11,24,33) for f(U,V,A_U,A_V) give |δf|≤85δ+e_eval in their declared box when component errors each ≤δ; δ=1e−5,e_eval≤.00015 suffice. Near a simple zero, factorization f=P F0 from previous archive maintains event equivalence only if P stays nonzero. No approximate factorization changes frozen target.

## Exact coupled terminal observable adjoint (fixed computed reference)
Let v be a smooth solenoidal reference and r=v_t+P(v·∇v)−νΔv its signed full residual including all exterior modes. On intervals with fixed smooth approximate reference let e=u−v; reference pair y_i satisfies y_i′=v(y_i)+η_i, with actual position error d_i=x_i−y_i. Then exactly
e_t=L_v e−P(e·∇e)−r,
L_v e=νΔe−P(v·∇e+e·∇v),
d_i′=e(y_i)+∇v(y_i)d_i−η_i+G_i,
G_i=[e(x_i)−e(y_i)]+[v(x_i)−v(y_i)−∇v(y_i)d_i].
In particular |G_i|≤||∇e||∞|d_i|+½||D²v||∞|d_i|². No monotone/contractive assumption. Pressure is never omitted: f includes endpoint velocities and pressure accelerations A_i=−∇p(v)(y_i) on actual Poisson pressure.

At terminal T define derivative of the full signed common observable F at reference (v(T),y_i(T)), including the derivative of Poisson pressure. For exact solenoidal e and reference v,
p(v+e)−p(v)=2B(v,e)+B(e,e),
B(v,e)=(-Δ)^{-1}∂i∂j(v_i e_j) (usual periodic zero mean, symmetrized equivalent by relabeling). Derivative of pressure gradient is −2∇B(v,e), derivative with respect to location includes actual pressure Hessian and velocity gradient. Let C_e,D_i be those full terminal linear functional derivatives, with δf=C_e e(T)+ΣD_i·d_i(T)+R_F, where R_F is the exact integral second-order remainder along (v+θe,y+θd), θ∈[0,1]. This remainder contains the actual quadratic pressure error, not merely a linear predictor.

Propagate backwards dual equations (distributional terminal, smooth positive backward time):
−ψ_t=L_v^* ψ+Σ δ_{y_i} z_i, divergence-free projected; −z_i′=(∇v(y_i))^T z_i; ψ(T)=C_e^*, z_i(T)=D_i.
For smooth data (or smooth mollification of terminal functionals, then pass limit along smooth true history), integration gives the exact identity
δf=⟨ψ(0),e(0)⟩+Σ z_i(0)·d_i(0)
 −∫₀ᵀ⟨ψ,r⟩dt−Σ∫₀ᵀ z_i·η_i dt
 −∫₀ᵀ⟨ψ,P(e·∇e)⟩dt+Σ∫₀ᵀ z_i·G_i dt+R_F.
At every recenter t_j add −⟨ψ(t_j),Δv_j⟩−Σz_i(t_j)·Δy_{ij}; Δv_j and Δy_ij represent actual reference jumps. For piecewise smooth path propagate dual variables continuously through fixed reference changes, and use the exact jump terms (no reset). This is same-history signed residual evaluation, not an assumption of stable perturbations. For nonlinear term, integration by parts gives −⟨ψ,P(e·∇e)⟩=⟨∇Pψ,e⊗e⟩. On nonsingular dual windows its absolute bound ≤8||∇Pψ||₂ X² by prior H1 L4 theorem. Near terminal, this L2 derivative kernel can be nonintegrable (a point terminal delta derivative heat norm scales ~s^-5/4); do not silently integrate it. With actual validated pointwise e bound W, alternative |⟨Pψ,e·∇e⟩|≤||Pψ||₂ W X is potentially integrable for point-observation heat singularity s^-3/4, but actual variable-coefficient dual and nonlinear norms must be enclosed. Neither integrability nor small value is assumed for this numerical trajectory. Pair remainder and R_F similarly require genuine local pointwise errors.

If initial error zero and verified upper bounds on signed full dual residual, signed jumps, reference particle defect, nonlinear defect integral and terminal R_F sum to .001, actual raw-pressure endpoint error budget is met. This expression can reduce overestimation by cancellation across spatial scales and time, but the dual kernels, pointwise and nonlinear remainder still require validation. It is not a new unconditional closure.

## Current actual barrier and experiment
Best existing pure dynamic promotion H1 carry from exact original t=0 reached .0560 with X≤1.5272962844e−5 and E≤3.057102409e−6. Forced variant .0563; exterior-only enrichment .0587, X≤2.1429775376e−5. All are far before the dense .58825 event. Even at these certified H1 times, pointwise event jet bounds have not yet been validated. H1 in 3D does not by itself control point evaluation. The full no-drop packed reference stops .01 at actual 47,965,246-byte scalar packing cap; no computational failure is physical. One adaptive degree3,4,5 batch 51854015854 carries the same exact t=0 state and history; results pending at archive. No local checkpoint equality proves event. No predicted zero, required M or endpoint f errors claimed certified.
