# Exact inherited/refilled curvature reduction on the active alpha mask

**PROVED:** an integrable signed upper reduction of the actual centered higher-viscous source on every positive-enstrophy-production time, not merely a growing record. **OPEN:** the genuine refilled-refilled source, the full remaining signed covariance law, and the transfer to the original alpha integral. This is not a regularity proof.

## 1. Conventions, active clock and fixed initial heat component

On each smooth prefix of a fixed unforced R³ NS trajectory, use raw U=||u||²₂, Z=||ω||²₂, A=||∇ω||²₂, P=∫ω·Sω, Y=P−νA. Then U′=−2νZ and Z′=2Y. For an explicit finite Sobolev constant C_P, |P|≤C_P Z^(3/4) A^(3/4). Also Z²≤UA by Fourier Cauchy. On Y>0:
[
 A<C_P^4ν^{-4} Z^3,qquad
 Z>z_*:=ν^4/(C_P^4 U_0).
]
Thus all active alpha times χ>b≥1 are included, with no assumption that Z is a record. In particular ∫_{Y>0}√Z dt≤√(T U0/(2ν)).

Fix ε>0 in ρ=|ω|²/Z, r=ρ+ε, b=log(1+ρ/ε), B=∫ρb, v=log r, W=b−B. Define
[
 V_h=2ν^2 Z^{-1}int W|
abla^2ω|^2,quad
 H_{log}=int r|
abla^2v|^2 .
]
This is the actual term appearing in the signed covariance-Fisher law, which contains −ν²H_log. On a smooth prefix we assume initial data of sufficient Sobolev order (e.g. the admissible rapidly decaying CMI data). Otherwise use an actual earlier smooth time τ with finite higher Sobolev norms, retain the previous compact-prefix contribution and all state, not a reset. All constants below depend on fixed initial data, ε,ν and finite T only.

Let P_* be either the identity or one fixed self-adjoint orthogonal Fourier projector commuting with Δ (e.g. the sharp high-band owner). Write
[
 w_o=e^{-νtL}P_*ω_0,quad
 w_r=P_*ω-w_o=int_0^t e^{-ν(t-s)L}P_*[Sω-u·∇ω](s),ds,
 quad H_o=
abla^2w_o,quad H_r=
abla^2w_r .
]
The complete projected centered term is exactly
[
 2ν^2Z^{-1}int W|P_* 
abla^2ω|^2
 =2ν^2Z^{-1}int W(|H_o|^2+2H_o:H_r+|H_r|^2).
]
No assumption of orthogonality of H_o,H_r, and neither of these components is a new physical dissipation. For P_*=I this decomposition includes the entire original V_h with no spatial/frequency transition. If P_* is high, its own low/cross and moving-cutoff interfaces remain in the original full balance; this result does not delete them. No adaptive cutoff derivative is absent because P_* here is fixed.

Let F be a finite fixed upper bound on the heat component norms ||H_o||₄, ||H_o||₂, ||H_o||∞, ||∇Δw_o||∞, ||Δ²w_o||₂, ||Δ²w_o||∞ uniformly on [0,T]. Such a bound follows from Fourier Sobolev and heat contraction in sufficiently high H^m, not a bound of future NS derivatives. On Y>0,
||w_r||₂≤√Z+√Z0≤C_0√Z, C_0=1+√(Z0/z_*).

## 2. Centering and basic inequalities

For x≥0 log(1+x)≤√x by differentiating √x−log(1+x). Hence ||b||₂≤ε^-1/2 even on infinite volume. No use of ∫ε over R³. Jensen with probability ρ dx and Gagliardo–Nirenberg:
[
 0≤B≤log(1+ε^{-1}int ρ^2)
 ≤log(1+C ε^{-1}(A/Z)^{3/2})
 ≤log(1+C ε^{-1} C_P^6ν^{-6} Z^3)
]
on Y>0. The constants absorb fixed choices of density units. Thus both (1+B)/√Z and (1+B)/Z are bounded on Z≥z_* without bounding Z.

The exact gradient chain rule gives ∫r|∇v|²≤4A/Z. This is used as a pointwise estimate, not spending another dissipation term.

## 3. Exact signed old/new overlap and its payment

Index conventions: i,j spatial, a vector. Integrating by parts twice on all of R³ (first on smooth fast-decaying approximants, then Sobolev limit), using W_j=v_j, W_ij=v_ij:
[
 sum_{aij}int W(partial_{ij}w_{o,a})(partial_{ij}w_{r,a})
 =sum_aint w_{r,a}{W Δ²w_{o,a}
 +2sum_i v_ipartial_iΔw_{o,a}
 +sum_{ij}v_{ij}partial_{ij}w_{o,a}}.
]
In particular the constant −B overlap is retained with its true sign, not dropped. It contributes −B⟨Δ²w_o,w_r⟩ to the first term. With the prefactor 4ν²/Z from the cross, the three upper bounds on Y>0 are:

* Zero order: Cν²(ε^-1/2+B)/√Z, from Cauchy and fixed ||Δ²w_o||∞, ||Δ²w_o||₂. This is uniformly finite.
* Gradient: Cν² ε^-1/2 √A/Z≤C(ν,ε,u0)√Z. Indeed ||w_r||₂≤C0√Z, ||∇v||₂≤2ε^-1/2√(A/Z), and ||∇Δw_o||∞≤F.
* Hessian: (4ν²/Z) ||H_o||∞ ||w_r||₂ ε^-1/2 H_log^(1/2)≤ θ ν² H_log+C(θ,ν,ε,u0)/Z, for any θ>0 by Young. The last cost is bounded on Y>0.

The inherited diagonal is absolutely bounded by 2ν²/Z(ε^-1/2||H_o||₄²+B||H_o||₂²). In particular all these estimates cover arbitrary overlapping reactivations of the same Y>0 mask and no mask derivative occurs: they bound the actual integrand at each time, not a masked storage derivative. For any measurable J⊂{Y>0} and t<T*, there is finite C_fixed(T,θ) with
[
 int_0^t 1_J [2ν² Z^{-1}int W|P_*
abla²ω|²-θν² H_{log}],ds
 le C_{m fixed}+int_0^t1_J,2ν² Z^{-1}int W|H_r|²,ds.
]
The last source remains signed and can have either sign.

**Ownership.** If the full P_*=I decomposition is used, it replaces the previous low/high-cross payment in the same V_h, retaining (1−θ) of the original negative Hess-log square, 0<θ<1. They are alternative upper estimates for the same term and must not be added as independent costs or paid squares. If instead retaining a separate low/cross split and applying this only to a disjoint fixed high owner, the sum of fractions used for all cross estimates must be <1. Previous low/cross estimates permit arbitrarily small positive Young allocations (with increased finite constants), so explicit reallocation is possible on their proved domains. The present P_*=I alternative needs no such prior allocation. No debit of J_E/A, ¾D3 or a newly invented physical dissipation.

## 4. Exact scope and unresolved dynamics

The remaining refilled squared source contains actual full Duhamel interactions:
[
 |H_r(x,t)|²=int_0^tint_0^t H(s,t,x):H(s',t,x),ds,ds',
quad H(s,t)=
abla² e^{-ν(t-s)L}P_*[Sω-u·∇ω](s).
]
The two-time signed overlaps must still be retained; their contribution cannot be treated as independent wave packets or assumed summable because isolated inherited heat impulses decay. Even though W is centered, W(signed) is not positive, and neither an upper estimate from initial energy alone nor a sign for this Duhamel-refill expression follows.

The estimate is unweighted in original physical time **for this specific centered normalized source V_h**, not for the original signed alpha I_b. Any α weight or time-change must be inserted with its true normalization and derivatives; the above ∫dt result may be multiplied by a bounded nonnegative weight but cannot remove an unbounded weight. Off Y>0, no uniform lower bound for Z is established here, so this reduction must not be applied there without further account. On α-active sets χ>b≥1 the hypotheses are automatic. The covariance-Fisher identity still has other true signed sources and boundary/storage terms, and transfer from their control into I_b remains OPEN. This result nonetheless removes all curvature inherited from the initial linear evolution and its interference with subsequent Duhamel refill from the adverse source, up to finite known cost and the explicitly allocated original Fisher fraction. The whole remaining nonlinear regeneration in V_h is genuinely new within the same NS history, not a relabelled initial spectrum.

