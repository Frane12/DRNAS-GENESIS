# DRNAS — srednji sektor: spori izlazi dvaju brzih primatelja
31.12.2026. **GLOBAL REGULARITY — OPEN.** Same focused [MID-CROSS](MIDDLE_WINDOW_NONLOCAL_RECEIVER_CROSS_GATE.md) and [RECORD-CLOCK](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md) numerator. This removes one disjoint subset of the remaining middle receiver interactions. It is not a new energy reserve or a new regularity criterion. Protected ¾D₃ untouched.

## 1. Uniform per-output coefficient bound with actual pressure masks
Keep all definitions S_mid, T=S_mid²−H_mid, n, X, d, μ, L,N,H from MID-CROSS. A dyadic shell P_q denotes q≤|ξ|<2q. The **actual** masked pressure H_mid may contain selected ordered donor pairs depending on q. We need the following stronger bound than the earlier whole-window estimate:
    ||P_q T||∞ ≤ C Z q³,   ||P_q S_mid||∞ ≤ C√Z q^(3/2).      (1)
The second follows from the actual strain L² norm. For the raw strain square, Fourier Cauchy–Schwarz bounds the Fourier transform by C||S_mid||₂²≤CZ; multiply by the output shell volume Cq³.

For H_mid use the order-zero pressure-Hessian multiplier applied to the gradient-product form of the exact Poisson law. Let a_m=||∇U_m||₂, where U_m is the actual mid velocity shell; Σ a_m²≤2Z. Split the already retained ordered pairs by dyadic donor edges m≥s. If s≥m/4, there are only finitely many relative dyadic neighbors; the Fourier L∞ bound of each product is C a_m a_s. Sum this using Cauchy–Schwarz and finite overlap, giving CZ. Count the diagonal only once in the ordered partition, and include both orders where distinct. If s<m/4, group the actual allowed smaller donors per q,m and order BEFORE taking magnitudes, as in the earlier masked-pressure proofs. Their union has gradient L² norm ≤√(2Z). Since the high mode has |ξ|≥m and the smaller modes have |ξ|≤m/2, any output in the q shell implies m/4≤q≤3m. Thus only boundedly many m occur, each grouped product ≤C a_m√Z. Their sum ≤CZ. In both cases each output q is bounded uniformly despite arbitrary remaining masks, and multiplication by its shell volume proves (1). No logarithm in M/q is needed.

## 2. A low output can only couple neighboring fast receiver shells
This time split the **remaining actual receiver pairs**, AFTER deleting the low-low, >N touching and low-far blocks in the previous reports. For each unordered pair of receiver shells r≥s, use both orders for distinct partners and count a diagonal once. When a shell crosses one of L,H,N, retain only the actual masks (finite splitting per shell); omit every pair already removed. The following gate works for every remaining pair.

Choose 0<ε≤1/32 and
    Q(r)=min{r/8, c (ε² ν² r⁴/Z)^(1/3)},                 (2)
where c is a fixed sufficiently small absolute constant (Z>0). Extract ONLY output shells q≤Q(r) in this pair's T and commutator coefficients. This choice is instantaneous; there are no time derivatives of any cutoff. If q≤r/8, the output frequency is <r/4 and the larger receiver frequency is ≥r. The other receiver must then be ≥3r/4 in magnitude; hence its shell edge s≥r/4 and there are only finitely many possible dyadic neighbors. In particular these pairs cannot be the removed far-low/high pairs (their actual frequencies have ratio >8). 

Sum (1) geometrically over q≤Q(r), giving
    ||Σ_{q≤Q(r)} P_q T||∞ ≤ C Z Q(r)³,
    ||Σ_{q≤Q(r)} P_q S_mid||∞ ≤ C√Z Q(r)^(3/2).        (3)
These estimates remain true for the actual subset of q shells for an eligible receiver pair. Writing X_r=||ΔP_r n||₂ and similarly for s (or its retained partial masks), we have
    ||n_r||₂ ≤ r^(-2) X_r,   ||∇n_r||₂ ≤ r^(-1) X_r.
With s≥r/4, the absolute contribution of each selected pair, with both orders and original −2ν commutator coefficient, is bounded by
    C [Z Q(r)³/r⁴ + ν√Z Q(r)^(3/2)/r²] X_r X_s
       ≤ C[c³ ε² + c^(3/2) ε] ν² X_r X_s.              (4)
Finite neighbor multiplicity (including finite mask splits) and 2 X_r X_s≤X_r²+X_s² bound the sum by C[c³ ε²+c^(3/2)ε]ν² X². Choose c small enough that this is ≤ ε ν² X² for ε≤1/32. This is a joint absorption for signed strain square, exact remaining pressure and commutator, not separate payments. The whole removed signed block is denoted Q_slow. The estimate applies uniformly at each time; it does not assert absolute integrability of Q_slow/μ without the existing negative curvature.

## 3. Exact remaining geometry and ledger
Let R_focus be the previous upper numerator (full radial −σ_mid², full d-square, full curvature −ν²X²/8 plus at most ν² X_{≥H/32}²/16 already allocated). Define
    R_core = R_focus − Q_slow + ε ν² X²,  ε=1/32.
Then R_focus≤R_core. The remaining curvature is negative everywhere, at least −ν²X²/32, and the d-square remains intact. No protected D₃ reserve has been touched.

Every remaining actual coefficient/receiver triple now obeys the prior masks plus the complementary condition
    q > Q(r) = min{r/8, c (ε²ν²r⁴/Z)^(1/3)}            (5)
with r the larger receiver shell. Equivalently a remote-output pair that survives must have q³>c³ ε²ν²r⁴/Z. In dimensionless fixed-reference scaling, for r below the existing O(Z/ν²) extreme scale, the nontrivial cutoff is of order r^(4/3) Z^(−1/3) with fixed ν. It is not a statement that all survivors are scale-comparable; the admissible relative separation may still grow. E.g. with r∼Z^(3/5), Q(r)∼Z^(7/15) for fixed ν and constants. All remaining signs, near-cross terms, full pressure masks, radial subtraction and actual return histories remain relevant. No assumption that the pressure balances deformation pointwise.

The original full-clock sufficient target is unchanged:
    ∫_{J_R} R_core/μ dt ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on the stipulated divergent logarithmic weight first-front set. Or use the corresponding currently active component excess and book completed components using **R_exact**, not this upper numerator. The inequality is OPEN. Focus is now on the cumulative signed work of (5), not simply narrowing the window again. This report has only derived a legitimate disjoint upper substitution; no numerical run or global regularity result. ¾D₃ netaknuto.
