# Solenoidal usable three-direction response and actual gradient-to-solenoidal regeneration
2027-01-01. Same full unforced smooth finite-energy incompressible R³ NS, ν>0. Follows f7fcf481, cd5a9000, ab389e48. GLOBAL REGULARITY OPEN. ¾D₃ untouched. 

## 1. Split physical response into immediately usable and gradient parts
F=Sω, B=ΠF (solenoidal), G=(I−Π)F=∇φ (gradient), Q_s=||B||₂², Q_g=||G||₂². Q=Q_s+Q_g. Actual P=⟨ω,B⟩ exactly and B⊥u by vortex-line integration. G is not an autonomous field or an unavailable *permanent* reserve. It cannot directly contribute to global P; its future coupling matters.

Project full F1 of f7fcf481:
 F_t+u·∇F−ν∆F=−div_row T_F,
 T_F=∇p⊗ω+2ν C, C=A(∇ω)ᵀ.
Since u·∇G=∇(u·G)−AᵀG,
 B_t+Π(u·∇B)−ν∆B=−Π div_row T_F+Π(AᵀG).     (U1)
In L² with all true transport retained,
 ½ Q_s'+ν||∇B||₂²=⟨∇B,T_F⟩+R,
 ½ Q_g'+ν||∇G||₂²=⟨∇G,T_F⟩−R,
 R=⟨B,AᵀG⟩=⟨∇B,G⊗u⟩.
R is exact signed exchange between pressure-invisible-for-P gradient response and usable solenoidal response, induced by actual transport/deformation. It cancels only after summing Q_s,Q_g. No separate energy reserve. A positive R can feed usable B even if its own direct pressure work is negative. The gradient part may be regenerated and subsequently used, so do not simply delete it.

## 2. One doubly compatible flux for usable response
Let P_sg act on Fourier tensor coefficients left by Π(k)=I−kkᵀ/|k|² and right by P_k=kkᵀ/|k|². This is orthogonal projection onto tensors of form a⊗k with a·k=0, exactly the Fourier subspace of gradients of solenoidal vector fields (zero mode omitted). Since B is solenoidal, ∇B=P_sg∇B. Thus
 ½ Q_s'= ||P_sg(T_F+G⊗u)||₂²/(4ν)
         −ν||∇B−P_sg(T_F+G⊗u)/(2ν)||₂².       (U2)
Sum actual full pressure/mixed viscosity/gradient exchange BEFORE projection. It is a stricter compatible space than full row-gradient projection for F. No automatic comparison of two squares with different flux arguments. Uniform drift c in u can be subtracted in G⊗u since gradient G is removed by left Π(k) (equivalently divergence c·∇G gradient). This is a genuine Galilean-invariant mechanism and independent of principal strain eigenvalue labels.

Local form for four actual material/active masks: projected equation U1 includes nonlocal projection, so for local storage E_{s,a}=½∫χ_a|B|², use the actual U1 terms and D_tχ_a, plus diffusion boundary and projection commutators; do NOT assign independent orthogonal projectors by zone. Sum all χ_a to recover exactly U1/U2. For full unprojected F use the earlier exact local tensor flux. The projection is objective but nonlocal.

## 3. Necessary all-branch peaks of the usable response itself
For each first-hit doubling R_j→2R_j with m_j=∫Z, P=⟨ω,B⟩≤sqrt(2Z Q_s). The user-supplement chain rule of ab389e48 applies directly to Q_s:
 Q_s,max ≥c₀ R_j³/m_j², c₀=2(2sqrt2−1)²/9.
More exactly with actual viscous/Cauchy loss using Q_s. Since B⊥u, strengthen using a(t)=sqrt(1−H_c²/(2EX)) and μ_sj= m_j^(−1)∫ Z a dt (X=2Z); 
 Q_s,max ≥(2/9)[(2sqrt2−1)R_j^(3/2)+L_j^ν]²/(m_j² μ_sj²),
 L_j^ν=(3/2)ν∫ sqrt Z D.
No separate ζ charge here: removed gradient energy by using Q_s directly. If μ_sj=0 no completed record. Thus any infinite record trajectory must repeatedly reach diverging ACTUAL usable response, even if total Q grows in gradient sector. This holds A and B including time returns, without A upper.

For fixed Q_s*>0, divide U2 by Q_s+Q_s*, integrate to true peak. Needed normalized signed work ≥(3/2)jlog2+log(m_*/m_j)−C, with further nonnegative viscosity/helicity costs if retained. Far H contribution to the linear pressure part −∫B·H_far ω obeys exactly cd5a9000 B4 with Q_s in place of Q; far absolute log work is finite for its shrinking tail-adaptive distance. This does not discard other effects of remote zones on actual G or exchange R. The remaining renewal must use real near pressure, mixed viscosity and transport conversion R. Neither one-signed R nor finite normalized combined flux upper proved. A negative square is genuine but not independently deductible from another budget.

## 4. Exact sign countertest of gradient-to-solenoidal exchange
Use full nonplanar four-carrier field +u f86b8aa3. Gaussian-integer Fourier calculation, scale Û by 2, F̂ by 4, common denominator L=360 for Leray projection of F modes. Then Q=5, Q_g=809/360, Q_s=991/360. Exact sum for R uses numerator −783360 and denominator 32L²=4147200, hence
 R(+u)=−17/90, R(−u)=+17/90.
Indeed F=Sω is unchanged by velocity reversal, B and G unchanged, A reverses. This proves both signed physical channels on actual permissible full periodic NS initial fields, not just free tensors. A strict sign persists into a short real local solution. Compact R³ cutoff transfer of projected fields needs care (low carrier in F if present), but F mean is zero by div ω and F=(ω·∇)u, and possible envelope zero-frequency corrections vanish in normalized L². Leading nonzero carriers under broad cutoff retain the finite-dimensional projected signs; no global recurrence claim.

DOKAZANO: U1–U2, signed reversible exchange, true usable response peak and far log control. UVJETNO: finite upper of normalized joint compatible flux or its signed difference excludes full finite-time blowup. OTVORENO: near pressure/mixed diffusion/conversion regeneration from one fluid for all data. ¾D₃ untouched.
