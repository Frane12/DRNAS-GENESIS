# GAMMA-SUPPORT26 — initial observable-jet spectral completeness and dynamic tail budget
13.12.2026. Follow-up to PROP25, preserving the parallel PHYSICS25 pressure/omitted-mode audit (main 103630051b1dc2c1ee768ded7e2583cca98731c2). General R³ regularity OPEN.

## Exact support rule for quadratic observables
On mean-zero T³, assume a real solenoidal trigonometric-polynomial initial datum with support |k|_infty<=L, integer L>=1. Let u^(r)(0) denote the full projected NS time jet (linear diffusion and Leray projection preserve Fourier support, bilinear convolution adds wavevectors). Each expanded term of u^(r) is a rooted tree with at most r+1 initial-data leaves; diffusion is a unary vertex. For the nth derivative of a quadratic Fourier-diagonal observable E_P=<u,Pu>/2, every term is a pairing of two such trees with at most n+2 total leaves and total leaf wavevector zero. Every internal wavevector equals a sum of the wavevectors of its subtree, and minus the sum of those of its complement. Hence its infinity norm is <=L min(s,l-s)<=L floor((n+2)/2), where l<=n+2 is the total number of leaves and s the number below that vertex. Thus a symmetric, nonaliased cubic Galerkin cutoff M>=L floor((n+2)/2) retains every nonzero contributing term to E_P^(j)(0), j<=n. This holds for fixed Fourier-diagonal weights B and F, and by differentiating F=q B also for q^(j)(0) if B(0)>0. It is a sufficient bound on the scalar initial jets, not the complete state jets, not necessarily minimal, not a time-evolution or truncation-error certificate. Zero mode is preserved in the mean-zero system. Dimensionally L,M are integer mode indices for fixed periodic box; for physical wavevectors rescale by the box factor.

## Executed exact rational test
Same TURN24/PROP25 candidate, viscosity 307194167423129/40651259904000000, L=2, fixed K=2. Six exact convolution evaluations: cubes M=2,3,4,5,6 and untruncated initial jets to order four. Independent of time integration; solenoidality and real odd-imaginary Fourier symmetry checked for all jets. Exact equality tested for B,F,q separately (not decimal comparisons).
| cutoff M | q''(0) | q'''(0) | q''''(0) | highest consecutive exact order of q |
|---:|---:|---:|---:|---:|
|2|-.0599284231434|-.208822928255|.936967553449|1|
|3|1.37133188002|-.333781687980|-21.5186465115|1|
|4|1.51847308945|-.425635235175|-19.3329444311|3|
|5|1.51847308945|-.425635235175|-19.6105678572|3|
|6|1.51847308945|-.425635235175|-19.6815613551|4|
|untruncated|1.51847308945|-.425635235175|-19.6815613551|reference|
All predicted exact equalities for all three observables passed. Full state jet support counts 12,56,204,492,960; scalar completeness does not require the entire state jet support. q'(0)=2.9964220399331157e-7 for all. This is the same selected initial field, not independent families or a new native Core run.

## Physical tail equation and missing closure
Let P_M be a fixed symmetric Fourier projection, v=P_M u, w=(I-P_M)u, Q_M=I-P_M; N(a,b)=-P_Leray[(a·∇)b]. On smooth NS prefixes:
v_t=νΔv+P_M[N(v,v)+N(v,w)+N(w,v)+N(w,w)],
w_t=νΔw+Q_M[N(v,v)+N(v,w)+N(w,v)+N(w,w)].
Energy skew symmetry gives (1/2)d||w||²/dt=<w,N(v,v)>-∫ w^T S_v w -ν||∇w||². If k_min is the smallest omitted physical wavenumber, then for y=||w||>0,
y' <= ||Q_M N(v,v)||+(||S_v||_∞,op-ν k_min²)y,
with the norm inequality interpreted by upper right derivative at y=0. This is a dynamic upper bound for the actual tail, not a closed low-mode approximation; v is the actual retained component and its equation includes feedback. The production term has units of velocity norm/time, strain and ν k_min² are rates. Pressure is included in Leray; local geometry still needs its nonlocal Hessian, as PHYSICS25 demonstrates. No universal sign for the strain term. The q'' sign reversal of PROP25 is an explicit reason that the generated tail and feedback must be tracked together. Next: construct enriched reference retaining generated modes and validate a full H¹ (or stronger) residual/error over time, including viscosity and pressure, before forecasting turn times or repeated renewals. Low-mode energy convergence alone cannot do this. No resolution-uniform time bound or proof of general R³ regularity.

## Reproduction
Run python support26.py in evidence/CORE-GAMMA-SUPPORT26; uses existing sibling PROP25, TURN24 and INTERVAL23 code. Executed locally, standard library. Script blob ca767bec0e2a4bbcd32c2aec4c1167b42a2eef94; SHA256 5d04ad4cbc6aa57b0a5d7f0dbc75e02fa45cbcd8ea1ce2cb8f73137cae2fce00. Exact output support26_results.json SHA256 41a156c9e93320fcca364c7eb67a7a357f8a8bf4a831fd0eed02314af64a2cfe. Full output local; regenerate from script. No cumulative PDF modification, no admission or schedule change. No claim of bibliographic novelty.
