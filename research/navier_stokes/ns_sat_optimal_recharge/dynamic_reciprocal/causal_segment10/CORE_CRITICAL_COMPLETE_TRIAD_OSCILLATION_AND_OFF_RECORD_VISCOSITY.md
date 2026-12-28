# CORE: complete-cyclic triad oscillation gate and genuine off-record signed obstruction

28 Dec 2026. **Exact partial sector**, plus an **actual smooth R³ local counterexample to unconditional nonpositive residual**. Neither is a global continuation proof. No new J_E/A expenditure, no D3 expenditure. The net ledger below is the alternative in HIGH_RECEIVER_CRITICAL_JOINT_VISCOSITY_EXTREME_TAIL.md, not an additional ledger.

## Setup and full cyclic identity

Notation: U=||u||², Z=||∇u||², A=||Lu||², B=||∇Lu||², L=−Δ; m=A/Z,b=B/A,c=Z/U. N=−Π div(u⊗u) is the fully Leray-projected force. Ψ=log_+(UA/(Z^(5/3) Z0^(1/3))), Ω={Ψ>0}, w=(1+Ψ)^−1. For λ=|k|² put d(λ)=λ²/A−5λ/(3Z). Exact net rate
F=(log(UA/Z^(5/3)))'=2∫d(λ)[Re(Nhat·conj uhat)−νλ|uhat|²]dk−2νc.
Retain existing paid low nonlinear receiver channel λ≤Λ_lo and joint extreme receiver channel λ>Λ_net, with their original definitions. The surviving combination includes all middle receiving nonlinear/viscous terms, low receiving signed viscous terms and −2νc.

Use unitary Fourier transform, C_F=(2π)^−3/2, real divergence-free u. On k+p+q=0 define
T_k=Re[−i C_F{(û(p)·q)(û(q)·û(k))+(û(q)·p)(û(p)·û(k))}/2],
T_p,T_q by cyclic permutations. Each receiver pressure projector disappears only in its exact contraction against the divergence-free receiver: Π_−k û(k)=û(k). This is not a pressure truncation. For each triad T_k+T_p+T_q=0: holding donor p fixed, the two ordered terms have (û(p)·q)+(û(p)·k)=−û(p)·p=0, with identical dot-product factors. Likewise other donors. Thus on any permutation-invariant set of full triads D:
2∫∫_D d(|k|²)T_k dk dp = (2/3)∫∫_D Σ_i d(λ_i)T_i dk dp,
and Σ_i d_i T_i=Σ_i(d_i−d_min)T_i, with d_min=min_i d_i. No assumption of the sign of any T_i. Triads straddling a receiver cutoff do not permit this subtraction for the middle receiver alone; they stay in the surviving ledger, with exact original receiver ownership.

## Additional disjoint, absolutely paid middle triads

For each integer j set S=2^j Z0² and designate complete triads with:
- all three receivers in the existing middle band Λ_lo<λ_i≤Λ_net;
- S≤min λ_i<2S and max λ_i−min λ_i≤S;
- osc(d_i):=max d_i−min d_i≤ Z0 S^(1/4)/(w√Z).

These time-dependent restrictions are symmetric and disjoint in j (minimum determines owner); all three legs now lie in S≤λ≤3S. No resetting/normalization of the field. Define e_j=∫_{S≤λ≤3S} λ|û|². The trilinear integral of absolute values over these triads satisfies
∫∫ Σ_i|T_i| ≤ C S^(1/2) ||û_shell||₁ ||û_shell||₂²
≤ C S^(1/2) S^(3/4) (e_j/S)^(3/2)
= C S^(−1/4)e_j^(3/2).
First inequality follows by Cauchy in convolution and |k|,|p|,|q|≤√(3S), and replacing restrictions by larger support only after taking the absolute integrand. Second uses shell volume O(S^(3/2)) and e_j≥S||û_shell||₂². Hence the full cyclic contribution G_j of designated triads obeys
w|G_j|≤ C w osc_bound S^(−1/4)e_j^(3/2)
≤ C Z0 e_j^(3/2)/√Z≤ C Z0 e_j.
At each λ>0 the bands S≤λ≤3S overlap at most twice. Sum: ∑ e_j≤2Z, so ∫_0^t 1_Ω w∑|G_j|dt≤C Z0 ∫_0^t Z dt≤C Z0 U0/(2ν). This is uniform up to arbitrary finite maximal smooth time and valid along all record and off-record episodes, including accumulation; no U lower bound or assumed locality. It removes an actual extra set of complete middle triads. No need to differentiate a mask because this is instantaneous trilinear source ownership, not differentiated storage.

A simpler sufficient relative-width gate is max λ_i−min λ_i≤ε S where
ε≤min(1,Z0√Z/[w S^(3/4)(6S/m+5/3)]).
Indeed |d(λ_i)−d(λ_l)|=|λ_i−λ_l|| (λ_i+λ_l)/A−5/(3Z) |≤ ε(S/Z)(6S/m+5/3). The exact oscillation gate is sharper near d'=0 (λ=5m/6). Constants and gate are scale-covariant under NS rescaling (Z and Z0 scale by spatial factor, S scales by spatial factor squared). This result charges **no viscosity**: retain the original signed viscous terms exactly once in the surviving ledger, including the negative completed-square extreme receiver reaction. Do not separately subtract −2νj when using the net ledger.

Not paid: complete middle triads outside this oscillation gate, cross-boundary triads with middle receivers, and their coupled true low/middle viscosity and −2νc. Near-diagonal cancellation alone is not uniform across a growing middle band.

## Adversarial off-record obstruction to any universal nonpositive residual

Construct a genuine R³ Schwartz real solenoidal field: take real nonnegative C∞ compact Fourier bumps of radius ε around ±a, ±b with a=(1/100,0,0), b=(0,1,0) and polarize each with Π_k e3. Use conjugate-symmetric amplitudes scaled so the low pair carries exactly 1/100 enstrophy and high pair exactly 99/100. Then Z=1, and as ε→0,
m→(1/100)(1/10000)+(99/100)=0.990001,
b=B/A→[(1/100)(1/10000)²+99/100]/0.990001,
U→(1/100)/(1/10000)+99/100=100.99, c→1/100.99.
Here b in the moment formula denotes B/A, not the vector center. All limits are direct ratios of positive moment integrals on shrinking compact supports; no infinite-energy periodic localization argument. Initial field is nonzero and finite energy, and generates a true local smooth R³ NS solution for each fixed ν>0.

Choose ε small enough that sums of any two supports miss all four original supports (there are no exact relations a_i+a_l=a_n among these four centers); hence Re(Nhat·conj û)=0 pointwise at t=0. This is stronger than cancellation of total cubic energy. Initial Ω is active, since Ψ=log(UA/Z²)>0. Also all occupied λ<5m/3≤Λ_net; hence high receiving joint term at origin vanishes. The just-paid low nonlinear and complete-triad sources also vanish at origin. The exact *entire remaining* net critical source is therefore
F(0)=2ν(5m/3−b−c).
For the limiting rational moments the bracket is strictly greater than 0.64, so F(0)>1.28ν for sufficiently small ε. Z′(0)=−2νA<0. Positivity persists for a short true smooth NS interval by continuity: all nonlinear contraction contributions tend uniformly to zero in absolute integral over any receiver or triad subset, and the high tail goes to zero since it starts with support strictly below 5m/3. The global moment/activation factors are continuous and strictly positive. Thus even with no initial nonlinear receiver transfer at all, differential diffusion can increase the net normalized quantity on an off-record episode. This is **not** growth of physical Z or A, nor is it evidence of singularity. It refutes unconditional nonpositivity of the surviving combination, even after all cyclic grouping. A data-dependent uniform cumulative upper bound is NOT refuted by this local witness.

A phase-blind argument for individual triad sign cannot follow simply from spectral stocks: replacing u by −u keeps every U,Z,A,B moment and every received viscous contribution, and flips each cubic transfer T_i; both signs are admissible smooth initial data. This observation does not establish a repeated opposite sign along one fixed evolving NS datum.

## Actual outstanding target

The original critical identity J'=1_Ω wF remains unchanged. Outside the paid complete-triad oscillation gate, the coupled signed source must be bounded by an honest fixed-datum temporal law or by a deficit sufficient for bounded J. The positive off-record witness explains why discarding nonrecord segments or labeling normalized viscous terms all negative is unjustified. The additional gate has finite total cost across record doublings with no epoch count. No upper estimate on the remaining source or divergent cumulative deficit has yet been obtained; neither this local actual witness nor scalar moment models construct a singular solution. GLOBAL REGULARITY — OPEN.
