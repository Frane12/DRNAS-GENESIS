# Energy-paid weighted palinstrophy clock and additional genuinely closed terms
This supersedes only the inactive mixed-pressure limitation of ACTIVE-MIXED-PRESSURE.md. All other limitations remain. Verified by two independent mathematical derivations, no DNS, fit or extrapolation.

## Exact weighted palinstrophy expenditure
Use full R³ normalization and notation of README.md. For clarity write a_w=M^(−4/3)Z^(−2/3), b_w=M^(−4/3)Z^(1/3), N=M^(−4/3)Z^(7/3)≤Z. Running max M is locally absolutely continuous on smooth intervals, M′≥0; classical stretching P≤C_S Z^(3/4)D^(3/4) and Young give H=Z′≤−νD/2+C_*ν^(−3)Z³ with C_*=27 C_S⁴/32 (optimize C_S Z^(3/4) x³−νx⁴/2 for x=D^(1/4)).
Exact differentiation gives a_w H=3 b_w′+4 M^(−7/3)Z^(1/3)M′≥3 b_w′, hence
(ν/2)∫₀^T a_w D dt ≤ C_*ν^(−3)∫N dt + 3(b_w(0)−b_w(T))
≤ C_* E₀/(2ν⁴)+3/Z₀.
Define C_D=(2/ν)(C_*E₀/(2ν⁴)+3/Z₀), C_E=E₀/(2ν). On any smooth interval before the first Z=0 this is rigorously finite, with no bound assumed on max Z. At Z=0 the finite-energy divergence-free curl-free field is zero, so forward smooth energy identity gives zero subsequently; the integral bound extends by monotone limits. Trivial initial datum handled separately.
In particular the exact exponent identity and time Hölder give
∫ M^(−4/3)Z^(1/12)D^(3/4)dt
=∫(a_w D)^(3/4) N^(1/4)dt ≤ C_D^(3/4) C_E^(1/4).
No restriction H>0 is required for this clock. Important: it is NOT a bound on ∫Ddt, ∫wDdt, or an arbitrary higher D power. It is not the reflected pressure clock that previously remained open in #517.

## All-phase mixed input pressure and mixed turning
Exact fixed Λ sharp INPUT decomposition of q=tr(∇u²) into LL, LH, HH. Let B_L=C Λ^(5/2)√E₀ bound ||∇u_l||∞ and ||S_l||∞. For mixed Hessian H_lh use ||H_lh||₂≤C B_L √Z and ||H_lh||_(9/2)≤C B_L Z^(1/12)D^(5/12) by Riesz and GN on u_h itself. X physical coefficient is a_w 1_{H>0}; ||ω||₄²≤C Z^(1/4)D^(3/4), so its rate ≤ C B_L M^(−4/3) Z^(1/12)D^(3/4). K factor: ∫r²a²|H_lh|≤W₃^(2/3)(∫r²|H_lh|³)^(1/3); latter ≤||ω||₆^(2/3)||H_lh||_(9/2)≤C B_L Z^(1/12)D^(3/4). Multiplication by 3C_K dτ cancels W₃ and yields the same rate. Therefore whole mixed pressure debit (both channels, all phases) ≤C B_L C_D^(3/4) C_E^(1/4).
For the high OUTPUT of LH after the earlier total low-output Hess split, subtract its own low output, whose Poisson source obeys ||q_lh||₁≤2Z by orthogonality and Cauchy; the previous finite low-output estimate applies. Do not invoke sharp-ball Lp multiplier boundedness. No actual term double-counted: high-output LH defined as full minus low, and estimates may overbound via triangle.
Mixed turning 2(Πξ S_lξ)·(Πξ S_hξ) has |mixed|≤2||S_l||∞ |S_h|. For X apply Hölder ||ω||₃²||S_h||₃≤C Z^(3/4)D^(3/4), producing same rate after a_w. For K use Hölder as above with ||S_h||_(9/2)≤C Z^(1/12)D^(5/12), hence the same rate. Thus the mixed turning debit also closes across all phases. The high-high turning and high-high pressure are not closed.
This supersedes the earlier active-only result. Keep the separately proved second-order Taylor-remainder identity as an alternate bound/structural fact, not an extra term added to the total mixed pressure debit.

## Global viscous cubic tensor: all terms with a low factor
Let G=∇ω (avoid confusion with a_w), and T(S,G,G)=6S:G²−4S:GGᵀ+2S:GᵀG, the exact integrated V_P−G_D from #517. Define its ordered bilinear extension T(S,G1,G2)=6S:G1G2−4S:G1G2ᵀ+2S:G1ᵀG2. Frobenius |T(S,G1,G2)|≤12|S||G1||G2|. Exact split is T(S_l,G,G) + T(S_h,G_l,G_l) + T(S_h,G_l,G_h) + T(S_h,G_h,G_l) + T(S_h,G_h,G_h). No duplicate. Low strain ||S_l||∞,F²≤E₀Λ⁵/(10π²): Fourier ||Ŝ||F²=|k|²|û|²/2 using incompressibility and radial Cauchy. Low G ||G_l||∞,F²≤E₀Λ⁷/(7π²): |Ĝ|F²=|k|⁴|û|². Also ||S_h||₂²≤D/(2Λ²), ||G_l||₂²+||G_h||₂²=D. Thus sum of absolute non-all-high integrals ≤ [12||S_l||∞+12√5/(√2Λ)||G_l||∞]D. The X coefficient ν C_X dτ=ν a_w1_{H>0}dt gives a closed debit bounded by
ν[12√(E₀Λ⁵/(10π²))+12√5/(√2Λ)√(E₀Λ⁷/(7π²))] C_D.
The remaining pure high-high-high tensor is still signed and open. This bound does NOT cover the differently weighted K-chain Hess terms.

## Global negative-alignment square: exact low and mixed parts
X contains C_X∫r²α_-². With l=ξ·S_lξ, h=ξ·S_hξ, exact expansion α_-²=1_{α<0}(l²+2lh+h²), retaining FULL α<0 mask, not separate false low/high sign masks. The low square is bounded by the fixed low-strain debit already derived (using the X coefficient alone, hence fraction 2 rather than 8 in the β weight). Mixed |2lh| uses 2||S_l||∞|S_h|, same X mixed-turning estimate above. Thus low and mixed negative-alignment parts are closed; high square remains.

## Proof gate
Actual closed members now include fixed low pressure, fixed low turning, low palinstrophy destruction, whole mixed-input pressure, mixed turning, all low-containing X viscous cubic tensors and low/mixed pieces of X negative-alignment square. These are exact independent energy-paid bounds for fixed Λ; no need to count them as separate research programs. The remaining high-high pressure, high turning/negative alignment, pure high X viscous tensor, weighted K geometry Hessian and high palinstrophy destruction stay open. No uniform Λ→∞ or adaptive cutoff, no regularity or plateau claim. When collecting constants use disjoint original-term accounting; don't add whole mixed and Taylor remainder or count low-output twice. This is a true reduction of the open budget, not an equivalent new assumption.
