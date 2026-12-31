# DRNAS — zatvoren krajnji donatorski rep zajedničkog potpisanog rada
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to [PRESSURE-CURVATURE](PRESSURE_DIFFUSION_WEIGHTED_ALL_DONOR_GATE.md). The receiving side of the actual vorticity contraction supplies a new estimate. It pays the entire extreme donor part of the current remaining pressure, of the quadratic strain variance INCLUDING its mixed term, and of the transport commutator. Only intermediate velocity donors and signed returns remain in the common upper barrier. All full receiving fields are retained. There is no physical minimum length claim and no use of protected ¾D₃.

## 1. Same exact storage and single negative-square budget
On one nonzero smooth R³ unforced NS prefix use E=||u||₂²/2, Z=||ω||₂²/2, n=ω/√(2Z), α=Z′/(2Z), λ=||∇n||₂², μ=〈n,Sn〉+νλ, B=μ/Z, J={B>h₀}. Set X=||Δn||₂, d=Δn+λn; λ≤X since ||n||₂=1. Use the same high velocity U=P_{>K}u from DOUBLE-STRETCH. The low and mixed velocity-donor terms are already paid. Disjoint shells U_m have m≤|ξ|<2m, m runs over powers of two, with the original high-pass mask retained. Let n_m use precisely the same masks and X_m=||Δn_m||₂, so Σ X_m²≤X². Exact solenoidality and Bernstein yield
    ||∇U_m||₂ ≤ √(2Z) m^(-2) X_m,
    ||S_m||₂ ≤ C√Z m^(-2) X_m,
    ||S_m||∞ ≤ C√Z m^(-1/2) X_m.                       (1)
For any union of shells, ||∇U_union||₂≤√(2Z) and ||S_union||₂≤C√Z by Fourier orthogonality. Starting from the previous ε=1/8 curvature choice, the remaining expression is
    R_next = Q_left + ||b_h||² − 2ν C_h − (3/8)ν²X² − ν²||d||².
Here Q_left is exactly after the prior THREE disjoint pressure sectors (the two ordinary-energy pieces and the weighted curvature gate). b_h=(S_h−σ_h)n, σ_h=〈n,S_h n〉, C_h=∫S_h:(∇n)^T∇n. All donor-masked terms refer to the same full n.

## 2. Receiving-frequency lemma
For a tensor H whose Fourier support lies in |ξ|≥q, set n_< = P_{<q/2}n, n_≥=n−n_<. The low-low receiver contraction vanishes by convolution support:
    〈n_<,H n_<〉=0.
There is no boundary mass at the sharp edges in L² on R³. Therefore
    |〈n,H n〉|≤2||H||∞ ||n_≥||₂≤8 q^(-2)||H||∞ X.    (2)
This uses the two remaining terms n_≥^T H n and n_<^T H n_≥, with both untruncated receiver norms ≤1. It is an exact support statement and a bound from the EXISTING X; no assumption that the receiver lies below the donor cutoff. It also applies when H is a product with a known support gap.

## 3. Entire remaining pressure extreme tail, including arbitrary unequal partners
Fix M>0 (allowed to vary measurably in time; no derivatives of masks). Call a pressure pair extreme if its maximum donor shell m≥M, even if its other donor is small. Only terms still in Q_left are considered.

Comparable pair s=min(p,r)≥m/2: the already verified gradient-product pressure estimate gives
    |Q_(q;p,r)|≤C Z q³ m^(-2)s^(-2) X_m X_s.
Convolution support q<4m, whose dyadic q³ sum is ≤C m³. Only finitely many comparable neighbors per shell. Summing both orders and m≥M yields a total ≤ C Z X²/M, even after deleting prior paid terms.

Very unequal pair s≤m/4: for fixed (q,m) and one ordered orientation gather all PRECISELY still-unpaid lower shells into V_(q,m)=Σ_s U_s. The set can depend on q,m,t through the old gates. It is a divergence-free union of disjoint Fourier masks and ||∇V||₂≤√(2Z). Bilinearity of the actual pressure symbol ensures its pressure tensor is the signed grouped sum, not a sum of independent magnitudes. Gradient-product Fourier Cauchy-Schwarz, order-zero Hessian multiplier and output shell volume give
    ||H_(q,m)||∞≤C q³||∇U_m||₂||∇V||₂
                 ≤C Z q³ m^(-2) X_m.
The product support is m/2≤|ξ|<5m/2, hence q>m/4, q<3m, and only a fixed number of q. Apply (2):
    |Q_(q,m)| ≤ C Z q m^(-2) X_m X ≤ C Z m^(-1) X_m X.
Sum q and both orders; dyadic Cauchy-Schwarz gives
    Σ_(m≥M) m^(-1) X_m
        ≤ (Σ_(m≥M) m^(-2))^(1/2) X ≤ C X/M.
Thus the two disjoint comparable/unequal cases give
    |Q_left,ext| ≤ C_p Z X²/M.                          (3)
In the unequal case even the sum of absolute SIGNED GROUPS has this bound. We do not claim the sum of absolute individual lower-donor contractions does. This difference is essential: grouping removes infinite unequal-shell multiplicity while retaining the exact original sum. No pressure sign and no time integrability of X assumed.

In particular for M≥C_p Z/(ε_p ν²), (3) is paid by ε_p ν²X². Define Q_mid as the exact previous Q_left restricted to both donor shells <M, preserving every old gate and all q/receivers. No outputs discarded artificially.

## 4. Stronger extension: pay the entire extreme strain variance including mixed terms
Split S_h=S_mid+S_ext with shell edges m<M and m≥M respectively; define σ_i=〈n,S_i n〉 and b_i=(S_i−σ_i)n. We prove
    ||b_h||² ≤ ||b_mid||² + C_b Z X²/M.                 (4)
This is stronger than paying the extreme square alone and leaving the mixed term, and does NOT inflate the middle variance.

First use ||b_i||²=||S_i n||²−σ_i². The raw square difference ||S_h n||²−||S_mid n||² is exactly the sum of all ordered matrix-product pairs with maximum m≥M. There are two parts:
* Comparable s≥m/2. From (1),
    |〈S_m n,S_s n〉|≤||S_m||∞||S_s||∞≤C Z m^(-1)X_m X_s.
Summed over comparable neighbors, both orders, it is ≤ C Z X²/M.
* Very unequal s≤m/4. Fix maximum m and group the entire actual lower strain S_≤m/4 before taking an absolute bound. Its Fourier support is |ξ|<m/2 and its L∞ norm is at most C m^(3/2)√Z by Bernstein on the whole union, not the sum of individual peak norms. The matrix product H=S_m S_≤m/4 has support |ξ|≥m/2. Hence ||H||∞≤C Z m X_m, and (2) with q=m/2 gives
    |〈n,H n〉|≤C Z m^(-1) X_m X.
Sum m≥M and both orientations using the same dyadic Cauchy-Schwarz as §3. Therefore the absolute raw square difference is ≤C Z X²/M. Sharp cutoff edges pose no issue since each donor support is retained.

Second, do not forget the radial subtraction. Because S_m itself has support |ξ|≥m, (2) and (1) imply
    |σ_m|≤ C√Z m^(-5/2) X_m X,
    |σ_ext|≤ C√Z M^(-5/2) X²
by summing m with geometric Cauchy-Schwarz. Meanwhile ||S_mid||∞≤C M^(3/2)√Z (its support is <2M), so |σ_mid|≤same. Thus |2σ_mid σ_ext|≤ C Z X²/M. The exact difference of radial subtractions is −2σ_midσ_ext−σ_ext². Drop only the nonpositive last term for the upper estimate; retain the absolute bound for the actual mixed radial term. Together this proves (4). In particular no artificial independence of the two strain donors and no repeated payment of a variance square.

For M≥C_b Z/(ε_b ν²), (4) pays all extreme raw and radial mixed strain contributions by a single fraction ε_b ν²X². Neither a blanket upper bound |b_h|²≤2(|b_mid|²+|b_ext|²) nor an assumed sign of the cross term is needed.

## 5. Entire extreme commutator
Linearity of C_h in the velocity strain donor and (1) imply
    ||S_ext||∞ ≤ C√Z Σ_(m≥M) m^(-1/2)X_m
                 ≤ C√(Z/M) X;
    |2ν C_ext| ≤ C_c ν√(Z/M) Xλ ≤ C_c ν√(Z/M) X².    (5)
For M≥C_c² Z/(ε_c² ν²), this uses ε_c ν²X² of the same curvature square. C_mid retains the exact sign in the residual, and full n,∇n everywhere.

## 6. One COMMON intermediate donor range
Choose for instance ε_p=ε_b=ε_c=1/16. From the 3/8 curvature fraction left by PRESSURE-CURVATURE, the total allocated here is 3/16, leaving 3/16 untouched in the next expression (and all ν²||d||²). Choose
    M(t) ≥ max{K(t), C_p Z/(ε_p ν²), C_b Z/(ε_b ν²),
                      C_c² Z/(ε_c² ν²)}.
The cutoff can be made dyadic or use the lower shell edges exactly; constants are fixed. Equations (3)–(5) give
    R_next ≤ R_mid
          = Q_mid + ||b_mid||² − 2ν C_mid
                          − (3/16)ν² X² − ν²||d||².
Every unpaid velocity donor now lies in the same intermediate region: actual high-pass above K∝(1+Z/Z_ref)^(3/10), shell edges <M with M chosen at most a fixed multiple of max(K,Z/ν²). This caps the DONOR scale of the signed upper ledger, not the spectrum of the actual fluid. Receivers remain FULL, including frequencies above M. The old three paid pressure regions remain disjoint, the far-tail inequality only removes their complement, and all old low/mixed velocity terms remain paid exactly as before. No time integral of X or d asserted. The upper ledger still includes the full off-front return term:
    W_mid = ∫_J R_mid/μ dt − 3∫_(J\F) α dt,
    L_B ≤ W_mid − 3ρ/2 + C_data(T).
The sufficient target remains W_mid≤3ρ/2+log[(2+ρ)log(2+ρ)]+C_data on a first-front subset of divergent logarithmic weight. It is **OPEN**. A finite band at each finite time is not a fixed compact band when Z→∞. Do not equate this cap with regularity, minimum length, or impossibility of repeated refeeding.

## 7. Audit status and next action
Independent audit of the pressure receiving-tail proposal verifies strict output support, actual signed grouping, finite q multiplicity and Cauchy-Schwarz. Sections 4–5 strengthen it by a second exact use of support to cover all extreme quadratic strain terms, including the radial and nonradial mixed pieces, and the commutator. All three explicitly separated estimates use only their own fraction of the existing negative curvature square. Neither of the negative d-squares nor protected ¾D₃ is spent. The proof uses the smooth full R³ evolution identities, not Galerkin numerical evidence. For CORE, audit ordered pair bookkeeping and the radial term separately; for NEMESIS, check signed pressure grouping and raw/radial strain sums on accepted same-history fields before bounding them, with full receivers and original resolution gates. No claim independent numerical gate passed or final log bound proved. All 28 formal signatures inherit one narrower intermediate donor task, not 28 new proofs.
