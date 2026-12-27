# Global signed fractional response clock and first-brake deadline
Scope: unforced incompressible smooth finite-energy NS on R^3, ν>0, on any smooth prefix. Smooth initial data with finite relevant Sobolev norms; for positive-time start use the attained regular field. No statement of global existence is assumed. Let E=||u||²/2, Z=||curl u||², H=Z'/2=P-D, D=ν||Δu||², M(t)=max_{[0,t]}Z>0. Λ=(-Δ)^{1/2}, b=Leray(u×ω). Full u_t+νΛ²u=b. Leray includes the pressure projection; no deletion of generated modes.

## 1. Conditional, rigorous time to a negative H
If H≥0 on [s,t], Z(r)≥Z(s)>0 and E(t)=E(s)-ν∫_s^t Z(r)dr≤E(s)-νZ(s)(t-s). For a smooth continuation with H≥0, E and Z cannot be zero and positive respectively at the same instant. Hence a smooth trajectory existing through T_s=s+E(s)/(νZ(s)) must attain H<0 strictly before T_s. If the smooth maximal lifespan ends earlier, this argument does NOT preclude it. No universal finite time to permanent monotonic decrease is inferred. This is the exact energy-deadline conditional, not a regularity proof.

## 2. A new weighted joint fractional tangent/heat clock
The previously established weighted palinstrophy clock ∫ D/M²≤C_0(E_0,Z_0,ν), and the previous full convolution estimate ||Λ^{1/2}b||²≤C Z D/ν (see PALINSTROPHY-RECHARGE-COST and fractional spectral action) imply
    ∫ M^{-3}||Λ^{1/2}b||² ≤ (C/ν)∫ D/M² ≤ C_1.
For completeness, write |b̂(k)|≤C∫ |û(p)| |k-p| |û(k-p)|dp; using Cauchy-Schwarz with kernel 1/(|p||k-p|) gives
    |k||b̂(k)|² ≤ C∫ |p|²|û(p)|² |k-p|⁴|û(k-p)|² dp
because ∫dp/(|p|²|k-p|²)=C/|k| in dimension 3; integrate in k. Leray is an orthogonal contraction; all Fourier interactions are included.

Instead of separately estimating temporal activity and viscosity, take the exact full square:
    ||Λ^{1/2}u_t||² + ν²||Λ^{5/2}u||² + ν d/dt ||Λ^{3/2}u||² = ||Λ^{1/2}b||².
The middle cross term is the actual signed derivative of the positive storage X=||Λ^{3/2}u||². Let g=M^{-3}. M is nondecreasing and locally absolutely continuous on smooth prefixes. Integration by parts yields
    ∫_0^t g( ||Λ^{1/2}u_t||²+ν²||Λ^{5/2}u||² )
      +νg(t)X(t)+ν∫_0^t (-g')X
    =νg(0)X(0)+∫_0^t g||Λ^{1/2}b||² ≤ C_2.
This is one single exact ledger, not two independent uses of kinetic-energy heat. The last nonnegative term is a normalization debit, not additional physical dissipation. No charge is taken from the remaining V=B^0 joint gradient reserve in the main causal proof.

## 3. Full signed helical-chain consequence
Let σ=±, u_σ=P_σu, b_σ=P_σb, with orthogonal divergence-free helical projectors, T_σ(k)=Re(conj(û_σ)·b̂_σ), e_σ=|û_σ|²/2. Modewise e'_σ=T_σ−2ν|k|²e_σ. Sum energy/helicity triads signed before inequalities as in GLOBAL-SIGNED-REDISTRIBUTION-LOG-STORAGE.md. For the new higher moment,
    ∫ M^{-3} ∑σ∫ |k|³ |T_σ(k)| dk dt
      ≤(∫M^{-3}||Λ^{5/2}u||²)^{1/2}(∫M^{-3}||Λ^{1/2}b||²)^{1/2}
      ≤ C_3.
Here absolute value is taken only after all incoming nonlinear channels to the receiving mode have been summed; no claim about total variation of individual trijads before cancellations. Disjoint shell and moving shell partitions inherit this one bound, not a separate allowance per shell. For any positive measurable adaptive radius R(t), the integrated tail net enstrophy feeding satisfies
    ∫ M^{-3} R(t)∑σ∫_{|k|>R(t)} |k|²|T_σ| ≤ C_3.
On the far-HF region this gives additional radial suppression; it is not the critical J_r action.

## 4. Nonmonotone repeated recharge: exact summed temporal cost
For disjoint intervals [a_i,b_i], freeze any orthogonal Fourier/helical projector Π_i on each interval (need not be the same across intervals). From the fundamental theorem of calculus and Cauchy-Schwarz,
    ||Λ^{1/2}Π_i(u(b_i)-u(a_i))||² /
      ((b_i-a_i) M(b_i)^3) ≤ ∫_{a_i}^{b_i} M^{-3}||Λ^{1/2}Π_i u_t||².
Summing gives ≤ C_2 for arbitrarily many intervals; simultaneous channels may sum only over orthogonal projectors. If projections are moved within an interval their boundary derivatives must be explicitly added, so freeze here. This measures evolution of the actual phase, polarization and amplitude jointly. It is not a new independent physical heat budget. It does not impose a minimum difference for a renewed extreme configuration and does not by itself control infinitely fast recurrence.

## 5. Verified full-field evidence and limitation
Existing archive run 51649829510: 21 accepted snapshots (3 N192 compact; 18 N224 from matched primary/half). Max normalized signed E residual 1.031e-16, signed helicity residual 3.108e-16, full projected helical-channel sum relative L² 6.804e-16. On N224 t=.06765→.074175, max positive tail flux 299.598667→289.374583, most negative tail flux −81.393578→−133.444901, log-square signed transfer 3464.492577→3429.015263 while H 31297.332264→37727.389608. This verifies simultaneous opposite transfers in resolved stored fields, not complete causal compensation or a physical shutdown. Three MAC archive lanes failed input-root assertion; no conclusions drawn from them. They are retried separately from pinned actual native artifacts, not by regenerating trajectories.

**Open:** converting the finite radial-weighted tangent/heat clock into the O(1+L²) upper bound for the complete extreme record action J_r. The generic pressure/strain source still requires an estimate which preserves the sign-coupling. A finite higher weighted derivative integral alone does not close that step; no declaration of global regularity.