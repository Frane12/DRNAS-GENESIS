# One energy account: adaptive physical scales and absolute net transfer action

25 December 2026. **A uniform cumulative bound on the actual net nonlinear energy transfer through all adaptive fine bands, including each fixed orthogonal helical/angular subdivision, over arbitrary reactivations.** Exact physical energy partition, cutoff transfers, pressure and shared viscosity retained. This does not yet bound the critically weighted pressure–compression–viscosity residual R_new or prove global regularity. Retain the preceding EXTREME-PEAK-ACTION-COMPRESSION-COST.md and the single master 3/4 D3 reserve.

## 1. One physical kinetic energy, not infinitely many budgets

Work on one smooth, solenoidal, unforced NS solution on R³, ν>0, with sufficient initial Sobolev regularity for the previously established smoothing estimates. Use unitary Fourier transform, E=||u||₂²/2, Z=||ω||₂²=||∇u||₂², E'=-νZ. Zero initial Z for finite-energy data entails u=0, so assume Z0>0. Define M=max_{s≤t}Z(s), Q=M/Z0, L=log Q. The previous full-equation local mild-smoothing estimate gives G0(t)=||u(t)||∞≤C(u0,ν) Q(t) on each smooth strip, **not** a uniform-in-record velocity bound.

Fix R0>0 and let R=R0/Q, R_j=2^{-j}R (j≥0). Let s_j=R_j²|k|² and w_j=s_j/(1+s_j). These are positive increasing-frequency, nested, smooth Fourier weights, not a spectral truncation. Define b_-1=1-w_0, b_j=w_j-w_{j+1} for j≥0. All b≥0 and b_-1+∑b_j=1 pointwise, including k=0. Thus the original energy and viscous cost partition **exactly once**:
E_j=1/2∫ b_j |û|², Z_j=∫ b_j |k|²|û|²,
E=∑E_j, Z=∑Z_j.
The low complement is kept in its entirety. Each fine b_j may additionally be split into mutually orthogonal fixed angular and helicity projectors, forming a complete partition of the solenoidal subspace; their energies and viscous costs sum to the preceding expressions.

Let N=P_L(u×ω)=-P_L((u·∇)u) denote the full projected nonlinearity. Its pairing with u is identically zero by incompressibility. For every scalar band, or orthogonal helical/angular subspace A of that band, the exact identity is
E_{j,A}'=T_{j,A}-ν Z_{j,A}+B_{j,A},
T_{j,A}=Re⟨b_j A u,A N⟩,
B_{j,A}=1/2∫ (∂_t b_j)|A û|².
For the low complement use A=identity. Pressure gradients vanish under each solenoidal spectral pairing: no omitted coupling, since N is formed from the entire original u and all nonlinear Fourier interactions before projection. Transport, rotation and deformation are not independent energies. Their complete trilinear net transfer T is used. At every finite truncation include the final tail as its own band, preserving the partition exactly. In the infinite partition,
∑T=Re⟨u,N⟩=0, ∑B=0, ∑ν Z_j=νZ.
Consequently E(t)+ν∫Z=E0 with no extra physical energy for the diagnostic below.

## 2. Exact two-point interpretation of the same ledger

For the nested tails w_j (not the disjoint bands b_j), let G_R(y)=exp(-|y|/R)/(4π R² |y|), the normalized positive Helmholtz resolvent kernel on R³. Its Fourier convolution multiplier is (1+R²|k|²)^-1. Let d=u(X+y/2)-u(X-y/2), m=(u(X+y/2)+u(X-y/2))/2, q=d·y/|y|. Then the nested energy
K_j=1/2∫w_j|û|²=1/4∫∫G_{R_j}(y)|d|² dXdy.
From the exact full pair material equation D₂ d=-δ∇p+νΔ_X d, D₂=∂t+m·∇X+d·∇y, both advections have zero divergence in the relevant coordinate, and d is solenoidal in X. At each fixed y, ∫d·δ∇p dX=0. Multiply the physical pair equation by d and integrate, keeping the G derivative:
K_j'=Π_j-ν Z_j^tail+B_j^tail,
Π_j=1/4∫∫ ∇G_{R_j}·d |d|²
    =1/4∫∫ G'_{R_j} q |d|²
    =Re⟨w_j u,N⟩,
Z_j^tail=1/2∫∫G_{R_j}|∇_X d|²=∫w_j|k|²|û|².
B_j^tail=1/4∫∫ ∂_tG_{R_j}|d|²=1/2∫ (∂_t w_j)|û|².
Thus pressure cancellation here is **unweighted physical relative kinetic energy** only. The corresponding J-weighted pair pressure in the critical stock does not cancel by this argument. All radial drift is present in G' q, and all movement of the adaptive scales is present in ∂_tG. Local shell balances are obtained by differences of these exact identities. Near y=0 the kernel and derivatives are locally integrable against increments; at infinity exponential decay permits integration by parts. The Fourier derivation also gives the identity without formal physical-space boundary terms.

## 3. Closed absolute-time action of net transfer, uniform through infinitely many fine bands

The exact elementary inequalities 0≤b_j≤w_j≤1 and w_j²≤s_j imply
||b_j u||₂≤R_j √Z, ||w_j u||₂≤R_j √Z.
In the full solenoidal equation ||N||₂≤||u×ω||₂≤G0√Z. These are taken only after constructing the complete signed nonlinear pairings; no individual triad is bounded and then spuriously counted as energy. Consequently
∑_A |T_{j,A}| ≤ (∑_A||b_j A u||₂²)^1/2 (∑_A||A N||₂²)^1/2
                ≤ R_j G0 Z.
The same estimate holds for Π_j or its partition into fixed mutually orthogonal subspaces. No dependence on their number. Summing the fine j and integrating the actual single trajectory gives the **proved** bound
∑_{j≥0,A} ∫₀ᵀ |T_{j,A}| dt ≤ 2 R0 C(u0,ν) E0/ν.
Also ∑_{j≥0}∫|Π_j| dt satisfies the same bound as an ALTERNATIVE overlapping diagnostic, not additional physical transfer to add to the first. T_low=−∑_{j≥0,A}T_{j,A} exactly; its total absolute-time action is bounded by the same upper bound. This controls not just the signed net endpoints of whole record blocks, but the accumulated temporal positive and negative NET injection of every adapted fine band over arbitrarily many overlapping, stronger, shorter episodes. It is not a bound of the absolute sum of individual triads before signed cancellation. The low complement is not being asserted to obey the same bound after arbitrary internal subdivisions.

Equivalently in pair space, ∫_X |d|³≤2G0 ρ² Z and ∫ |∇G_R|ρ² dy=8R (integrate e^{-ρ/R}(ρ³/R+ρ²)/R²). This yields |Π_j|≤4R_j G0 Z, an independent physical-space check up to a harmless factor. No imposed sign of q or positive pressure is used. The Fourier proof is sharper. In particular the fine-scale kinetic-energy budget is controlled at radius Q^-1, wider than the already closed critical current-force microscopic radius Q^-2 and even the Q^-3/2 pressure-only radius. This is a closure of the **kinetic transfer diagnostic**, not an extension of the critical-source estimate to those radii.

## 4. Exact moving-scale debit, optional weighted diagnostic, original energy unchanged

Because R_j'=−L'R_j a.e. and L'≥0, ∂_t w_j=−2 L' w_j(1−w_j). This is only an accounting transfer from the nested fine tail to its complement. For each nested tail,
−B_j^tail=L'∫w_j(1−w_j)|û|²≥0.
By ∑w_j≤∑s_j=(4/3)R²|k|²,
∑_j K_j(t)≤(2/3)R² Z≤(2/3)R0²Z0 e^{-L},
∑_j ∫₀ᵀ |B_j^tail|≤(4/3)R0²Z0∫ e^{-L}dL≤(4/3)R0²Z0.
Taking differences to form the exact partition b_j gives ∑_{j≥−1,A}∫|B_{j,A}|≤(8/3)R0²Z0 and the signed sum remains zero. Here there is no assumption of monotone physical energy in each band and no artificial brake.
For the overlapping tails only, the optional diagnostic weighted viscous cost is bounded by the previously proved P0=∫||Δu||₂²/M²:
ν∑∫ Z_j^tail≤(4/3) νR0²Z0² P0.
This is a different multiplicity-weighted observable of the same physical viscosity, NOT a new dissipation budget or a new debit in the master inequality. The disjoint b_j physical cost sums to ν∫Z and uses no multiplicity. Finite truncations have identical estimates, so monotone convergence for nonnegative absolute-action sums and exact partition limits are legitimate. Moving frequency and time cutoffs were not discarded.

## 5. What remains

This is an actual uniform estimate for the nonlinear kinetic transfer action on all dynamically adapted fine bands and its total coarse complement, derived solely from the full equations and the previously proved finite-energy/smoothing clocks. It coexists with the exact microscopic compression-velocity peak budget and radial angular reallocation. No existing D3 reserve is used even once here; the original master net-stock inequality is unchanged. The open part remains the critically weighted coupled pressure, relative-speed, mixed-viscous and compression cost at intermediate/high frequencies, not missing energy from the original kinetic ledger. A bound on net kinetic energy transfer does not automatically bound J-weighted pressure or higher derivative/critical peak production; the kinetic and critical weights are different. In particular the NS scaling u_λ(x,t)=λu(λx,λ²t) at the same ν scales E by λ^-1 but ||u||₃³ is invariant. This is a scaling check, not a singularity example or a counterexample for a fixed datum. The final uniform prefix bound of R_new is still open; no new open lemma is asserted solved.

Companion JS checks 512 rational partition, cutoff, viscous conservation and solenoidal pressure examples. They are algebra regression tests, not continuum regularity certificates. All uniform estimates above have the explicit analytic derivation.
