# Exact combined amplitude/Hessian divergence near arbitrary regularized zeros

Status: PROVED tensor identity and fixed smooth region O(log ε^-1) upper/absolute signed integral bound. OPEN time-integrated critical feedback and singular cusp/nonuniform higher norms. No new dissipation. This does not rescue the disproved amplitude-only standalone inequality.

At a fixed smooth time let w=ω/√Z (any smooth vector w is allowed in the algebra), append constant component W=(w,√ε), ε>0. Set R=|W|>0, ρ=|w|², r=R²=ρ+ε, v=log r, p=∇R (column vector), B_ij=∂i W·∂j W, D_ij=W·∂ij W, t=tr B=|∇w|². Here B and D symmetric 3×3 matrices, ppᵀ is outer product. ∆W·∇W denotes column with j component ∆W·∂j W. All derivatives physical Cartesian.

Actual log Hessian is H_v=2(B+D−2ppᵀ)/r, since ∂i r=2W·∂iW=2Rp_i. Also H_R=(B+D−ppᵀ)/R, ∇v=2p/R. Consider the precise isolated amplitude/Hessian difference from the original Fisher-covariance identity:
 𝒜=2t²/r−r|H_v|².
Define vector
 V=[(t+2|p|²)I−2B] ∇v.
Then exact pointwise
 𝒜=div V+(2/r)[−2B:D+4ppᵀ:D−2|D|²−(t+2|p|²)trD]
               +4(∆W·∇W)·p/R.
In particular all singular terms depending only on first derivatives of W are a divergence, not independently positive amplitude and negative Hessian estimates.

Derivation: ∇t−2divB=−2(∆W·∇W); ∇|p|²=2H_R p. Thus
 div V=(t+2|p|²)∆v−2B:H_v−2(∆W·∇W)·∇v+4(H_R p)·∇v.
Substitute H_v,H_R, expand. The terms without D are (2/r)[t²−2|B|²+8B:ppᵀ−8|p|⁴]. The terms linear in D are (2/r)[(t+2|p|²)trD−2B:D+4ppᵀ:D]−4(∆W·∇W)·p/R. Expanding 𝒜 gives the same terms without D and its additional terms (2/r)[−4B:D+8ppᵀ:D−2|D|²]. Subtraction yields the displayed identity including all signs. As a scalar one-dimensional cross-check, B=w'^2,D=w w'',p=R', its remainder simplifies to (2/r)[(−B+2p²)D−2D²], agreeing by differentiation of V=(−B+2p²)2p/R.

## Fixed smooth regions and boundary terms

Since |p|≤|∇W|, |D|≤R|Hess W|, |∆W|≤sqrt(3)|Hess W|, the exact nondivergence remainder is bounded in absolute value by
 C( |∇w|² |Hess w|/R + |Hess w|²).
Also |V|≤C |∇w|³/R. For smooth compact spatial mask φ with uniform bounds, integration of divergence gives the actual boundary −∫∇φ·V. In a fixed region where w,∇w,Hess w are uniformly bounded, choose auxiliary compact smooth χ≥0 equal to 1 on support of φ and its gradient, within such a controlled smooth region. Then
 ∫χ |∇w|²/R ≤ Σ_i ∫χ |∇w_i|²/sqrt(w_i²+ε)
 =−Σ_i ∫ asinh(w_i/sqrt ε)[χ ∆w_i+∇χ·∇w_i].
The last equality exact by chain rule and controlled boundary. It is O(1+log(1/ε)) as ε↓0 for fixed compact region with bounded ||w||∞, ||∆w||L1 and ||∇w||L1 on χ support. No assumption of regular nodal levels or positive lower density. Hence
 |∫φ 𝒜|≤C_{w,φ,χ}(1+log(1/ε))
with constants uniform in ε for a family having the stated fixed-region norms uniformly bounded. This is a signed combined spatial estimate, not separate absolute bounds on amplitude and Hessian terms, both of which may diverge more rapidly near simple zeros. It applies to occasional smooth packet/correction regions but is not uniform over potential singular cusp regions or unknown future fields; time integration would need actual control of these norm-dependent constants.

Full local source g=p_st/Z−ν|∇ω|²/Z−kρ equals L_loc−νt, where |L_loc|≤(||S||∞+|k|)ρ. The additional mixed and pure terms in 2g²/r compared to 2ν²t²/r are −4ν t L_loc/r+2 L_loc²/r, bounded by 4ν(||S||∞+|k|)t+2(||S||∞+|k|)²ρ, integrable on a fixed controlled region. Thus the original combined amplitude/Hessian difference retains this O(log) bound there, without excluding nodal sets.

Concrete simple-zero check: for scalar ρ=a x² near zero, the leading positive integral 2ν²a²∫dx/(a x²+ε)=2πν²a^(3/2)/sqrt ε over the full line, and negative Hessian integral −4ν²a²∫(ε−a x²)²/(a x²+ε)³ dx=−2πν²a^(3/2)/sqrt ε exactly cancel. The tensor identity explains why one cannot drop the negative term and claim the positive contribution is uniformly low. The earlier near-cubic cusp ratio >8 remains valid: its unbounded higher derivatives are outside uniform fixed-region hypotheses, and precise compensated dynamics must be evaluated using actual centered 𝒯 and pressure/strain as in the original full identity.

No additional dissipation has been spent. This is exact spatial integration-by-parts of one owned combined block, not a per-record cost or a proof cumulative source is bounded. GLOBAL REGULARITY — OPEN.
