# Exact material Reynolds stress, pressure jerk and signed pressure-output exchange

Status: exact identities on every smooth finite-energy interval on R³ (sufficient Sobolev regularity for the indicated pairings), NOT a regularity proof. No future bound, no new J_E/A, no expenditure of 3/4 D3. The quadratic pressure storage is a diagnostic; its viscosity term is not assigned again to the master ledger.

## 1. Full actual stress and adaptive Hessian

Let T=u·∇, L=-Δ, D=∂t+T−νΔ, R=u⊗u. Repeated Cartesian indices are summed. From the unforced incompressible NS equations,
```
D R_ij = −u_i ∂_j p − u_j ∂_i p − 2ν Σ_l ∂_l u_i ∂_l u_j.
−Δp = ∂_i∂_j R_ij = tr((∇u)^2).
H_ab = M_abij R_ij,   M_abij=∂_a∂_b L^−1 ∂_i∂_j.
M_abij(k)=k_a k_b k_i k_j/|k|²  (k≠0).
```
M is real symmetric positive semidefinite on tensor Fourier components. Fix an even smooth real cutoff 0≤χ≤1, equal 1 near 0 and compactly supported. Set P_l=χ(k/K(t)), P_h=1−P_l, M_j=P_j M, p_j=P_jp, H_j=M_jR. K positive locally AC. At a.e. time,
```
D H_j = M_j D R + [T,M_j]R + (∂t M_j)R.
```
The sign and full frequency support of the commutator are explicit in unitary convention:
```
widehat([T,M_j]R)(k)
 = i (2π)^(-3/2) ∫ [û(ℓ)·(k−ℓ)] [M_j(k−ℓ)−M_j(k)] Rhat(k−ℓ) dℓ.
∂t M_l(k)=−K'/K (k/K·∇χ(k/K)) M(k),  ∂t M_h=−∂t M_l.
```
No omitted modes or assumption of locality. The two adaptive terms cancel on addition; the two transport commutators add to the full one, not zero.

## 2. Actual inherited and regenerated stress

ω_o solves Dω_o=0 from the actual ω0; ω_r=ω−ω_o, Dω_r=Sω=q, ω_r(0)=0. Let B=curl L^−1 and u_a=Bω_a (a=o,r); reconstructed velocities are solenoidal even if ω_o is not. Then u=u_o+u_r, and exactly
```
D u_o=[T,B]ω_o,   D u_r=Bq+[T,B]ω_r.
D(u_a⊗u_b)=(D u_a)⊗u_b+u_a⊗(D u_b)−2ν Σ_l ∂_l u_a⊗∂_l u_b.
```
The high-output regenerated-self Hessian is M_h(u_r⊗u_r); apply §1 with that stress and this exact source. Mixed oo/or/ro/rr and low/high outputs sum to the full physical Hessian and full material evolution. No restart of ω_o and no heat-only substitute. This formula identifies the regenerated forcing Bq, inherited transport commutator and all cross-gradient terms. It does NOT control their time integral.

## 3. Pattern of an exact joint pressure cancellation

Define P_j storage E_j=(1/2)⟨R,M_jR⟩=(1/2)∫ χ_j(k/K)|k|²|p̂|² dk≥0. Cutoffs need not be orthogonal: the weights, not squared filters, define storage. T is skew adjoint for div u=0, M_j selfadjoint and commutes with Δ. Thus
```
E_j' = (1/2)⟨R,[T,M_j]R⟩
      −ν ∫ χ_j |k|⁴|p̂|² dk
      −2ν ∫ H_j : Σ_l ∂_l u⊗∂_l u dx
      −2 ∫ H_j : (u⊗∇p) dx
      +(1/2)⟨R,(∂t M_j)R⟩.
```
Since H_j=∇²p_j and ∫u·∇|∇p_j|²=0,
```
P_h=−2∫ (u·∇)∇p_h · ∇p_l dx,
P_l=−2∫ (u·∇)∇p_l · ∇p_h dx = −P_h.
```
Exact cancellation of the pressure-force exchange between the same two outputs on the same history, irrespective of how often the cutoff moves. In particular full pressure-gradient storage E_p=1/2||∇p||² satisfies
```
E_p' = (1/2)⟨R,[T,M]R⟩ − ν||Δp||² − 2ν∫ H:Σ_l∂_l u⊗∂_l u.
```
No assumption that either the mixed viscous term or the commutator is favorable. The signed transfer may be sizeable; its total integral is not bounded merely because its sum over both outputs vanishes. The previously proved low-output bound ||H_l||∞≤C K⁵ U additionally gives
|P_h|≤2√U ||∇p_h||₂ ||H_l||∞ by integration by parts. This is a transfer estimate, not the master closure.

## 4. Actual vorticity contraction: all temporal jerk terms

For h_j=−ω·H_jω, the full product rule yields
```
D h_j = −ω·(D H_j)ω −2q·H_jω
        +2ν Σ_l ∂_lω·H_j∂_lω
        +4ν Σ_l ∂_lω·(∂_lH_j)ω.
```
It includes geometric stretching, transport commutator, adaptive output derivative and both diffusion cross terms. To recover the physical normalized matched source differentiate its complete tensor weight W=(b−C0)ω⊗ω/(Z Be), not simply H. If the matched source is −⟨W,M_j R⟩, its signed derivative equals the negative of
```
⟨D W,M_jR⟩ + ⟨W,M_j D R⟩ + ⟨W,[T,M_j]R⟩
 + ⟨W,(∂t M_j)R⟩ − 2ν⟨∇W,∇H_j⟩.
```
This follows by integrating D(W:H_j) (div u=0) and is valid with the actual changing density and normalization. `[T,M_j]` is selfadjoint; its contraction may equivalently be moved to W, but never removed. Full signed derivative includes the time derivatives of Be,Z,C0,b; the equation above is not a bound.

## 5. Scope

The exact pressure-force exchange in §3 removes an artificial double debit between low/high outputs. It does not bound the high-output nonlinear commutator or the matched weight's compression/covariance production, nor the high-output regenerated jerk in §4. The pressure-gradient storage is not automatically controlled by the original energy and is not an independent extra dissipation reserve. The low-output gate K⁵≤a(Z/U)² from the existing independently audited result remains unchanged for linear pressure; when differentiating it K′ and the exact boundary terms above are mandatory. No division at ν=0 is used here. Every identity is on the same actual finite smooth time interval, so this is not a proof of a uniform bound approaching T*. Global regularity OPEN.
