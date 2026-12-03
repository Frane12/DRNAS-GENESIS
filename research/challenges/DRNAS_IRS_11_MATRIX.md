# IRS-11: two-band spectral comparison matrix

Same unforced mean-zero incompressible Navier–Stokes on the normalized 2π torus, ν=1. All spatial L2 integrals are volume normalized. U is the real solenoidal polynomial reference from IRS-10. The full perturbation v satisfies v_t-Δv=B(U,v)+B(v,U)+B(v,v)+R, with B(a,b)=-Π(a·∇b) and full residual R.

Fix a cube cutoff M=1 or 2. P_L retains all nonzero k with |k|∞≤M; P_H=I-P_L. Define x=||∇v_L||₂, y=||∇v_H||₂, λ=(M+1)². Then ||v_L||₂≤x, ||v_H||₂≤y/√λ, ||Δv_H||₂²≥λy². No high modes are removed in the proof.

## Linear operator
Within each band the skew advection cancellation and IRS-08 H1 differentiation argument apply to the solenoidal projected field. The diagonal growth bounds are G_L=2||S(U)||op,∞+||D²U||F,∞, G_H=2||S(U)||op,∞+||D²U||F,∞/(M+1). Bound them by the signed-wave and real/imaginary phase sums of (|r|+|r|²) and (|r|+|r|²/(M+1)) times the coefficient norm. For an off-diagonal Fourier shift p→k=p+r, divergence-free conditions and the norm-one Leray projection give the H1-weighted block bound |U_r|min(2|k|²/|p|,|k|(1+|r|/|p|)). This follows either from divergence form of the two products, or direct triangle estimate of (U_r·p)v_p+(v_p·r)U_r. A fixed shift is injective on p, so its l2 operator norm is bounded by the maximum crossing block; triangle over shifts and phases gives C_LH and C_HL. Every crossing is included because one side is finite. These are conservative operator norm bounds, not the exact signed operator or its eigenvalues.

## Nonlinear operator
For each low output k, |B(v,v)_k|≤|k|∑|v_p||v_(k-p)|≤|k|||v||₂². Hence ||∇P_L B(v,v)||₂≤C(x²+y²/λ), C²=∑_L|k|⁴. On x<qL and y<qH, bound this by C qL x+C qH y/λ.
For the high band, self-interaction is bounded in its H1 energy equation by B_M y ||Δv_H||₂² with B_M²≥∑_H|k|⁻⁴; compute the finite cube through 8 and the rigorous integral tail from IRS-09. Thus qH must obey B_M qH<1.
The cross interactions with v_L as the reference in the high equation cost at most D x y² in the H1 energy equation, by the same diagonal strain estimate. Cauchy–Schwarz over low modes and real/imaginary phases gives D≤√(2 #L)(1+2M/(M+1)) as an upper bound on the coefficient in that estimate. The low-low forcing projected high satisfies ||∇P_H B(v_L,v_L)||₂≤4M A_M x², since its support lies in |k|∞≤2M, ||v_L||∞≤A_M x and ||B(v_L,v_L)||₂≤||v_L||∞ x. Write H=4M A_M.
Consequently the component norms, with the usual norm regularization at zero, satisfy the cooperative comparison
(x',y')ᵀ ≤ A(x,y)ᵀ + (F_L,F_H)ᵀ
on that rectangle, where
A00=G_L-1+C qL, A01=C_LH+C qH/λ,
A10=C_HL+H qL, A11=G_H+D qL-(1-B_M qH)λ,
and F_i=||∇P_i R||₂. All off-diagonals are nonnegative. This does not assert that nonlinear self-advection cancels in H1.

## Interval proof and interfaces
Use local polynomial coefficients to bound each nonnegative G and C uniformly on 0≤s≤dt, with positive powers evaluated at dt. Integrate per-power Parseval upper bounds for the two residual masses m. The constant Metzler majorant A uses the selected rectangular caps. Let Aplus replace negative diagonal elements with zero. Then exp(A s) is entrywise nonnegative and bounded by exp(Aplus dt) for 0≤s≤dt. A strict rectangle closure is certified by exp(Aplus dt)(x_initial+m)<(qL,qH) componentwise. For the endpoint, use exp(A dt)x_initial+exp(Aplus dt)m, also intersected with the peak. Compute exp(A dt)=exp(-σdt)exp((A+σI)dt), σ=max(0,-A00,-A11). Nonnegative matrix exponentials are outward-rational upper bounds: scale until max row sum ≤1, sum through degree 12, add the norm-geometric remainder to every entry, then square. The shift, dissipative term and positive high reserve are explicit. This uses a pointwise constant matrix majorant; it does not assume that time-dependent matrices commute.
At every renewal compute the exact difference between outgoing polynomial state and incoming rounded/truncated reference. Charge its separate H1 norms δL,δH to the two endpoint bounds. Never reset either bound. At an optional infinite heat tail, combine them by sqrt(x²+y²) and use the previous rigorous M=0 scalar criterion including the full residual. Require all intervals and the tail for a global certificate. A failed rectangle, budget exhaustion or stage limit remains UNKNOWN, not evidence of blowup.

The NHC verifier rebuilds the reference and each matrix, checks the chosen caps and recomputes the full interval enclosure and band jumps, without running the candidate selection. Finite sample tests exercise the shift bounds and reject tampered matrix and interface entries; this is computational replay, not external mathematical peer review. The original unscaled stress case and two separate amplitude controls are executed through the existing public controller. The default autonomous scheduler is unchanged until the opt-in method is tested. No new standalone solver.
