# All-branch summable coarse-zone production bridge at shrinking physical scales
2027-01-01. Unforced full smooth finite-energy R³ incompressible NS, ν>0. Follows 1348c4c9 and 7c3d0aa4 (signed local Betchov representation), reorganization audit de7c6348. The result uses one actual trajectory and only existing energy; ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Uniform record bound for the spatial difference, A and B
Let Z=||∇u||₂²/2, E=||u||₂²/2, A₂=||∆u||₂². R_j=2^j R_0, I_j=[t_j,t_{j+1}] completed first hits, m_j=∫_{I_j}Z, with all returns. On I_j, Z≤2R_j; no lower Z≥R_j assumed. P=∫ωᵀSω and ordinary Z'=P−νA₂. By Hölder and Sobolev (or audited Miller inequality),
 |P|≤C Z^(3/4) A₂^(3/4)≤(ν/2)A₂+Cν^(−3)Z³.
Integrate with actual endpoint Z(t_{j+1})−Z(t_j)=R_j:
 R_j+(ν/2)∫_{I_j}A₂≤Cν^(−3)∫_{I_j}Z³≤4Cν^(−3)R_j² m_j,
so ∫A₂≤Cν^(−4)R_j²m_j. This uses full signed endpoints and does not add a new cost to the kinetic equality.

Set A=∇u, B=A²−(tr A²/2)I. Previous exact local relation:
 P_ω−C=(4/3)div(Bu), P_ω=ωᵀSω, C=−4det S=4λ₂(−λ₁λ₃).
Pointwise |B|≤(1+sqrt(3)/2)|A|². Spatial Hölder 6,12/5,12/5 and interpolation:
 ∫|Bu|≤C ||u||₆||A||_{12/5}²≤C Z^(5/4) A₂^(1/4).
Use temporal Hölder 4/3,4:
 ∫_{I_j}Z^(5/4) A₂^(1/4)
 ≤(∫Z^(5/3))^(3/4)(∫A₂)^(1/4)
 ≤C R_j^(1/2)m_j^(3/4) R_j^(1/2)m_j^(1/4)/ν
 = C R_j m_j/ν.
Thus for EVERY actual time-dependent spatial mask χ_j with 0≤χ≤1 and bounded spatial gradient (smooth on prefix; no constraint on its time derivative for this identity),
  (1/R_j)∫_{I_j}|∫χ_j(P_ω−C)|dt
       ≤C (m_j/ν) sup_{t∈I_j}||∇χ_j||∞.          (1)
The sign of the interior local mismatch is unrestricted; here the bound is absolute only after performing the exact signed spatial difference. Both A and B and all returns covered. The same estimate applies to sum of any fixed finite family (e.g. four) with corresponding sum of spatial Lipschitz bounds, including moving centers. Global χ=1 gives exact zero at every time.

## 2. A shrinking observation scale exists on any hypothetical infinite record history
Ordinary kinetic identity ∑m_j≤E(0)/(2ν). On infinite trajectory let M_j=∑_{i≥j}m_i and M_1>0, fix any physical d_*>0. Define d_j=d_* sqrt(M_j/M_1), decreasing to zero. Then
 ∑ m_j/d_j=(sqrt(M_1)/d_*)∑(M_j−M_{j+1})/sqrt(M_j)
          ≤(2sqrt(M_1)/d_*)∑(sqrt(M_j)−sqrt(M_{j+1}))≤2 M_1/d_*.
For masks with ||∇χ_j||∞≤C/d_j, (1) is absolutely summable on all records. This is an existence estimate for analysis of a fixed path; it does not claim future tail M_j is available as a causal predictor. If only a uniform fixed mask scale d_* is used, the same result follows immediately; in A one may choose the explicit d_j=Λ_j ν²/R_j with Λ_j=(1+j)^β, β>1, since m_j≤Mν³/R_j. No assumption on rare expensive records in B.

The audited radius lemma gives r_j²≤Cν m_j/R_j for j≥1. Consequently on both branches the tail-adaptive observation radius satisfies
  d_j/r_j≥(d_*/sqrt(Cν M_1)) sqrt(R_j) sqrt(M_j/m_j)≥c sqrt(R_j)→∞.
Thus genuinely shrinking physical masks exist, still very coarse relative to the actual gradient concentration radius, on which the entire spatial representation mismatch cannot be a divergent normalized budget. In A the explicit poly-growing relative mask can be much closer to the natural ℓ_j (still >ℓ_j). This is not a bound of the actual fine-scale handoff at d~r, nor an independent upper of the common signed C.

## 3. Material interpretation; preserve exact recruitment, don't reset fluid
For transported marker m(t,x) and actual activity b(t,x), bounded in [0,1], one can define coarse diagnostic masks by smoothing each with a nonnegative compact mollifier ρ_d. On fixed scale per record, derivatives ||∇m_d||∞,||∇b_d||∞≤C/d. Four χ=(m_d b_d,m_d(1−b_d),(1−m_d)b_d,(1−m_d)(1−b_d)) sum to 1 exactly. A filtered marker is NOT transported exactly; if original D_t m=0,
 D_t m_d=∫∇ρ_d(x−y)·[u(x)−u(y)]m(y)dy.
Keep this real recruitment/commutator and all diffusion boundary terms in a full zone storage derivative. If scale is changed at records, the diagnostic may change but the fluid does not; keep any mask boundary jumps when comparing storage. The estimate (1) concerns signed production integrals, not such jumps, and requires no bound of D_tχ. Sharp material masks without controlled gradients are not covered by (1).

## 4. Physical meaning for the three-direction mechanism
A coarse recipient region cannot obtain divergent record-normalized local vortex stretching solely from the divergence difference P_ω−C; on all histories its cumulative integral agrees with the middle-strain description up to a finite residual (with the stated spatial resolution). If the actual normalized production in a coarse region is divergent, the same signed middle-strain production must also diverge. Total C already equals actual total vortex stretching, and pressure affects C through the full Hessian. This excludes a *representation* loophole, not physical kinetic transport between zones, and does not prove a global upper below θ_M or prevent pressure/rotation from repeatedly renewing the mid-strain geometry on smaller scales. The still-open class is precisely true local near-scale regeneration of C and the evolving alignment, plus genuine transport/recruitment. No additional energetic reserve or independent charge.

DOKAZANO: (1), all-branch absolute summability and vanishing coarser scale, exact filtered marker term. UVJETNO: controls for any actual material mask with the stated scale/gradient. OTVORENO: near-scale dynamics and global regularity. ¾D₃ untouched.
