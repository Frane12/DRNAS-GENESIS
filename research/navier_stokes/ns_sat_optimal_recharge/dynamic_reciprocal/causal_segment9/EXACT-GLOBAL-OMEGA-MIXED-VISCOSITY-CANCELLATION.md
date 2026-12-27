# Exact global unweighted mixed-viscosity cancellation in P′ and T_alpha

For smooth divergence-free u on periodic torus, or R3 under justified integration by parts/decay, omega=curl u, S=sym grad u. Define J_omega=sum_{d,i,j} ∫ omega_i (partial_d S_ij) partial_d omega_j.
By symmetry of S:
J_omega=(1/2)sum_{d,i,j}∫ partial_d S_ij partial_d(omega_i omega_j)
       =−(1/2)∫ Delta S : (omega tensor omega).
Since Delta u=−curl omega, Delta S=−sym grad curl omega. Thus
J_omega=(1/2)∫ omega_i omega_j partial_j(curl omega)_i
       =−(1/2)∫ curl omega·(omega·grad)omega,
using div omega=0.
The vector identity (omega·grad)omega=grad(|omega|²/2)−omega×curl omega yields exactly zero after integration: curl omega is solenoidal and orthogonal to the cross product pointwise.
Therefore J_omega=0 identically for the full unweighted global contraction. No symmetry of solution required, no approximating small viscosity, no sign assumption. This validates the exact zero at P4 origin and explains actual native numerical residuals near 2e−17 in extreme snapshots; floating values themselves remain numerical.
P′=||S omega||²−∫omega H_p omega−2ν∫partial omega S partial omega (the original −4νJ_omega exactly cancels globally). Thus T_alpha=P′−νA′−4Y²/Z can remove that mixed source exactly. This does NOT remove q-centered or v-centered J contractions, localized/weighted masks or other source terms: integration by parts there creates additional transport/weight terms and cross products no longer yield zero. No new dissipation budget, no global regularity closure.

Boundary justification on a smooth finite prefix on R³: take u∈H^4 (or higher) at the evaluated time. Then omega∈H^3, hence omega and ∇omega∈L∞∩L²; S,∇S,ΔS and curl omega,∇curl omega in L², all contractions above absolutely integrable (L∞ times two L²). Insert standard cutoff χ_R(x)=χ(x/R), |∇χ_R|≤C/R; all boundary terms are products of one bounded field and two L² factors or |omega|² times L² derivatives, integrable. Their cutoff errors tend zero, by dominated convergence/tail or C/R. In the last divergence term ∫ χ_R curl omega·∇(|omega|²/2), integration by parts leaves −∫∇χ_R·curl omega |omega|²/2→0, since curl omega∈L² and |omega|²∈L². This requires only smooth-prefix norms for identity, not uniform future H^4.
