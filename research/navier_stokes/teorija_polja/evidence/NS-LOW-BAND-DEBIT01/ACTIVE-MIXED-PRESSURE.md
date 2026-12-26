# Two more closed pressure sub-obligations, with disjoint accounting

Full unforced R³ NS, mean-zero is not needed on R³, use the conventions of README.md and the existing HANDOVER X+6K identity. Fixed physical sharp Fourier input split u=u_l+u_h at Λ>0. Pressure Poisson source q=tr(∇u²)=q_ll+q_lh+q_hh, q_lh=2tr(∇u_l∇u_h). Pressure Hessian H_lh is the exact full Riesz tensor of q_lh. The result below is a closed sub-budget, not a new unproved capacity.

## Active input-mixed pressure debit
On the actual set H=Z′>0, νD<P≤C_S Z^(3/4)D^(3/4) implies D^(3/4)≤ C_S³ν^(−3) Z^(9/4). Use E≤E₀ and fixed-band Bernstein ||∇u_l||∞≤C Λ^(5/2)√E₀. All constants C below are ordinary finite full-space Sobolev/Riesz constants and do not depend on time, max enstrophy, discretization or record count.

For the X part, by the L² Hessian/Riesz bound,
||H_lh||₂≤C Λ^(5/2)√E₀ √Z.
Also ||ω||₄²≤C Z^(1/4)D^(3/4), so in physical dt
∫ |ωᵀH_lhω| C_X dτ
≤ C Λ^(5/2)√E₀ ∫_{H>0} w Z^(−5/4)D^(3/4)dt
≤ C Λ^(5/2)√E₀ C_S³ν^(−3) ∫Zdt.

For the K part, retain its a² factor:
∫ r²a² |H_lh| ≤ W₃^(2/3) (∫ r²|H_lh|³)^(1/3).
Hölder gives the last root ≤||ω||₆^(2/3)||H_lh||_(9/2).
Riesz L^(9/2) and GN applied to u_h itself (its derivative L² norms are bounded by full norms by Plancherel) give
||H_lh||_(9/2)≤C Λ^(5/2)√E₀ Z^(1/12)D^(5/12),
so the root is ≤C Λ^(5/2)√E₀ Z^(1/12)D^(3/4).
Multiplying by 3C_K dτ cancels all W₃ powers, leaving at most
C Λ^(5/2)√E₀ ∫_{H>0} M^(−4/3) Z^(1/12)D^(3/4)dt
≤ C Λ^(5/2)√E₀ C_S³ν^(−3) ∫_{H>0}(Z/M)^(4/3)Zdt.
Both contributions are bounded using ∫Zdt≤E₀/(2ν). No assumption of monotonicity, late capture or finite J. Clip K as before; positive upper bounds persist. This proof closes the entire mixed INPUT pressure term on ACTIVE intervals including high output, not the inactive K part. No unproved hypothesis introduced.

If keeping the earlier sharp low OUTPUT pressure split, represent the remaining high-output mixed term as full H_lh minus its low output. Do NOT invoke boundedness of Euclidean sharp ball multipliers on L^(9/2). Instead the subtraction has ||q_lh||₁≤2||∇u_l||₂||∇u_h||₂≤2Z by orthogonal input bands; the earlier directional low-output estimate applies exactly. This triangle estimate bounds the high-output mixed term with the two finite debit bounds; actual pressure decomposition is linear and disjoint (the full mixed term and its low-output restriction are not separately counted as actual terms). The low-low input product is band-limited to |k|≤2Λ.

## Inactive separated mixed pressure remainder (exact, not truncation)
For a unit direction e let m_e(k)=−(e·k)²/|k|² be the Hessian Rayleigh symbol acting on q. Separate input pairs |p|≤Λ, |q|>2Λ. Their output obeys |p+q|>Λ. For these pairs the identity
m_e(p+q)=m_e(q)+p·∇m_e(q)+ρ_e(p,q)
defines an EXACT remainder, not a low-frequency approximation. Differentiating twice gives directional bound |D²m_e(k)[p,p]|≤20|p|²/|k|² (terms with bounds 2+8+2+8); along the segment |q+sp|≥|q|/2, so the integral Taylor formula gives |ρ_e|≤40|p|²/|q|². Polarization yields a symmetric tensor remainder and the uniform Rayleigh bound controls its operator norm.

Use Fourier Cauchy and full ∥∇u∥₂²=2Z:
∫_{|p|≤Λ}|p|² |∇û_l| dp≤sqrt(4π/7)Λ^(7/2)(2π)^(3/2)√(2Z);
∫_{|q|>2Λ}|q|^(-2) |∇û_h| dq≤sqrt(2π)Λ^(−1/2)(2π)^(3/2)√(2Z).
The convolution inverse factor (2π)^−6, exact mixed factor 2 and 40 remainder bound give
||H_lh,remainder||op∞≤20√(8/7) Λ³ Z/π².
Thus original β-weighted absolute debit, even on INACTIVE H≤0 periods, is at most
80√(8/7)Λ³ E₀/(π²νZ₀)
using Z∫βr²≤8/Z₀ and energy. This is a true high-output second-order commutator remainder of the separated input pairs (no high-output Lp cutoff claim). The leading frozen-low-gradient and first-order commutator terms are not bounded in L∞ using the same weighted Fourier L² method: q⁰ and q⁻¹ weights fail the high-frequency square-integrability integral in dimension 3. That failure does not rule out signed integrated cancellation by other exact dynamics.

## Closed/open accounting
Use the full mixed-input debit only during H>0 and the separated Taylor remainder debit on H≤0; do not add a full active mixed debit AND its remainder as additional physical contributions. The earlier total low-output pressure bound, low turning and low palinstrophy destruction remain closed, for their actual cutoffs. The inactive principal/first/near-separated mixed source, high-high pressure source, high/mixed turning and indefinite viscous terms still require a physical signed cumulative argument. These are precisely named residuals, not rebranded equivalent regularity conjectures. Two independent derivations checked this proof, including all powers, full-space Fourier constants for the explicit remainder, and sharp filter caveat. No DNS, fit or extrapolation; no proof of global regularity. 
