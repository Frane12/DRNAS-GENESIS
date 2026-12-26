# Reciprocal diagonal-pair cancellation and its genuine positive-feedback obstruction
24 December 2026. **Exact R³ sector bound and independent algebraic/initial-field tests; global closure remains open.** Keep every earlier paid sector and all 84 rational cases unchanged. This note groups genuine remaining opposite-direction quartic couplings BEFORE estimates. It also explicitly refutes the stronger but unjustified claim that the complete reciprocal source must cancel or be nonpositive at each birth.

## 1. Reciprocal helical identity with the actual two parent rates
Use the existing conventions E=||u||²/2, Z=||ω||², H=P-D=Z'/2, M,L, and positive high observation birth kernel K_t(r,Λ). For a diagonal c with a+b=−c, p+q=c, denote unchanged outer helical eigenvalues α,β, inner eigenvalues ξ,ζ, and generated eigenvalue γ=σ|c|, the same signed value for modes c and −c. Put
    X=U_a×U_b, Y=U_p×U_q,
    G=X·Π_c^σ Y=Y·Π_{−c}^σ X,
since (Π_c^σ)^T=Π_{−c}^σ for the bilinear Fourier dot product. Thus both directions have the SAME geometric product including pressure projection, not two independent absolute norms. Let
    F1=(α−γ)(β−γ), F2=(ξ−γ)(ζ−γ),
    Λ1=α²+β²+γ², Λ2=ξ²+ζ²+γ², K_i=K_t(r,Λ_i).
The previous two exact antisymmetries (parent Vandermonde and inner pair Lamb difference) give, with one common positive ordering factor,
    Q_1= (α−β)(ξ−ζ) G K_1 F1 ,
    Q_2= (α−β)(ξ−ζ) G K_2 F2 .
For example multiplying the direct outer Vandermonde (α−β)(β−γ)(γ−α) by the inner (ζ−ξ) gives (α−β)(ξ−ζ)F1, fixing the sign. Interchanging the pairs replaces F1 by F2 with the same overall sign; the receiving mode is reversed. Summing over the full fourfold domain, its measure-preserving pair-swap involution permits (Q1+Q2)/2 instead of Q1. All assignments and permutations must be kept; thus no arbitrary pairing of unrelated time snapshots.

For residual allocation masks m_i∈[0,1] of the *same* remaining high-birth sector in the two directions (including high-input filter if present), the exact signed paired term is
    (α−β)(ξ−ζ)G [m1 K1 F1+m2 K2 F2].
Set m=min(m1,m2). The common part is m[K1(F1+F2)+(K2−K1)F2]. Keep the unpaired terms (m1−m)K1F1+(m2−m)K2F2, with their actual signs. They are the genuine allocation boundary terms, not implicitly discarded or identified with pressure. Any exact cancellation claimed below applies to the reciprocal common portion only. At no point remove generated modes or alter the full NS tangent.

## 2. A new exact reciprocal compensation region
Select the geometric/algebraic birth conditions
    |Λ1−Λ2| ≤ A_*(1+L(r))²,
    |F1+F2| ≤ A_*(1+L(r))²
for a fixed constant A_*>0, with both parent rate scales comparable (equivalently select that fixed comparability condition too). This is an explicit region of four eigenvalues and the common diagonal, not an assumed smallness of an integral or an unknown derivative. It includes fully high, strongly noncollinear, individually large opposite-helicity gaps. On the common-active mask m, let R be the largest base radius; parent rates are ~R². Use the already proved smooth causal kernel estimate
    |∂Λ K_t(r,Λ)| ≤ C Λ^−1 min(M(r)^−2,Cν^−4/Λ).
In particular this incorporates the derivative of the low-observation rate partition (not an omitted cutoff term). Then
    |K1(F1+F2)+(K2−K1)F2|
         ≤ C A_*(1+L)² min(M^−2,Cν^−4/R²)
because |F2|≤C R². This cancellation is between reciprocal interactions; no requirement that either be negative alone. Equal rates and opposite F's cancel exactly, even at arbitrarily high radius. As a kinematically admissible example, take |a|=4, |b|=9, |c|=6 (strict triangle inequality), p=−a,q=−b and signed assignments α=4,β=−9,ξ=−4,ζ=9,γ=6. Then Λ1=Λ2=133, F1=30,F2=−30. These radii can all be multiplied by any factor without losing the exact equality. This example specifies admissible helical channels, not a claim that any prescribed nonlinear trajectory has that exact support at all times.

Gap product |α−β||ξ−ζ|≤C R². At least two base modes have comparable magnitude R; the four-mode convolution bound C R^−1 Z² follows from two high L² and two R-ball L¹ factors as in the earlier joint-gap proof. Therefore the reciprocal common part birth action is at most
    C A_*(1+L)² Z² ∑_R R min(M^−2,Cν^−4/R²)
    ≤ C A_*ν^−2 (1+L)² Z²/M
    ≤ C A_*ν^−2(1+L)² Z.
Integrating by ν∫Z≤E0:
    |Q_reciprocal_compensating(t)|≤C A_* E0 ν^−3(1+L(t))².
No shell-count factor. The full reciprocal pairing is exact even when the new selection fails, but this estimate applies ONLY to this explicit common-compensating region. Earlier allocations are unmodified; take m as their remaining common weight and use the exact boundary terms above in the residual, rather than silently paying them or reassigning an earlier debit. No physical dissipation spent twice.

## 3. Obstruction: generic same-rate reciprocal terms can reinforce, rather than cancel
Take the real periodic helical base modes at a=(3,0,0), b=(0,4,0) and their negatives. The two signed eigenvalues are α=3,β=−4. The opposite Fourier modes have the same eigenvalues by reality. At the diagonal (3,4,0) the two reciprocal pairs have the identical rates and ξ=α,ζ=β for the corresponding opposite pair. For γ=5 the F values are both 18; for γ=−5 both 8. The common geometry for conjugate pairs is a nonnegative squared modulus after the Leray/helical projection. Thus in this channel the two genuine reciprocal terms can be strictly POSITIVE, even when rates agree perfectly. They are not necessarily cancellations. This is a geometric reason why the generic active sector cannot be closed just by reversing all inner and outer pairs.

An independent exact full Fourier tangent witness (normalized 2π-periodic volume) strengthens the local obstruction. Define U_σ(k)=(iσ k_y,−iσ k_x,|k|) for the planar wavevectors. Base amplitudes 1 at a,b with σ=+,− respectively; conjugates at negatives. Add helical + mode k=(3,4,0) with real amplitude −1/100 and its conjugate; add the genuinely nonplanar k=(0,0,2) velocity (2,2i,0)/1000 and conjugate. These are divergence free, full 3D initial data (not truncated dynamics). Choose ν=10^−8. The exact Gaussian rational evaluator includes EVERY generated nonlinear Fourier mode (24 nonzero in N, all N' contributions included). It gives:
    E = 50.005008
    Z = 1348.250064
    P = 120.96
    D = 0.00019306250256
    H = 120.95980693749744 > 0
    P'_N = 5594221387575009/17200625000 > 0
    H' = 2797110692580764188314145776969/8600312500000000000000000 > 0.
The base 4-mode field (before additions) has P=0 but P'_N=8128512/25>0; this is pure immediate quartic generation through opposite-helicity noncollinear pairs, no pressure or generated mode removed. The perturbed full 3D witness has initial advancing enstrophy and positive full derivative, with the same mechanism present. The code computes full tangent by N=P(u×ω), w=N−νAu, P'= <Aw,N>+<Au,N'[u]w>, D'=2ν<Au,Aw>. It tests a real initial field, not a simulated long-time instability. Local smooth solutions of finite smooth periodic initial data satisfy these exact initial derivatives.

These strict local signs can also be realized on R³, not by using periodic energy as finite-space energy: replace every signed Fourier coefficient by ε^−3 φ((k−k_j)/ε) Π_k U_j, with φ nonnegative, real even, smooth compact support near 0 and not zero; conjugate packets enforce reality. For each fixed ε this is Schwartz and solenoidal. As ε→0, ε³ times each homogeneous quadratic/cubic/quartic integral converges to the corresponding periodic finite-mode expression times its positive common scalar convolution-envelope integral (degree-dependent). Only exact lattice resonances survive for sufficiently small ε; away from intermediate zero the multipliers are continuous. At intermediate zero the divergence-form N carries the receiving frequency, its Leray projection is uniformly bounded, and the zero contribution converges to zero by dominated convergence. The integrands are bounded after rescaling finitely many compact packet supports; all outer A multipliers are bounded on those supports. Hence P and P'_N retain strict positive signs for small ε; choose sufficiently small positive ν at that fixed ε to retain H>0 and H'>0 by continuity of the polynomial tangent in ν. This is a local sign obstruction, not uniform-in-data energy scaling, not a continuum singularity construction, and not a proof of positive signed cumulative action. In particular it does not refute the possible existence of a later compensating mechanism. No claim that every term of this full witness is in the remaining mask for every chosen threshold; the explicit reciprocal channel itself is noncollinear and can have arbitrarily large physical gaps under frequency scaling.

## 4. Audit / actual unresolved part
128 further exact Gaussian-rational checks of reciprocal coefficient equality and transpose projection pass, with nonzero direct pair values. Included exact full-field tangent evaluator and its rational output (periodic test). Previous 84 cases are untouched. No new time evolution is claimed.

The actual remaining common-active region allows large F1+F2 and/or large rate differences, as well as unpaired allocation pieces not already controlled. The explicit witness shows there is no general instantaneous cancellation of all reciprocal feeding. The new sector closes a definite signed region across arbitrarily large frequencies using the same single energy clock. It does NOT prove that positive generic reciprocal feeding is cumulatively compensated along a trajectory, which is the mathematical obligation still needed for O(1+L²) and global regularity. Do not treat the algebraic pairing as a new solved lemma for that generic remainder.
