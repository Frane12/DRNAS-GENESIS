# Broad high-speed layers and extreme peaks: exact pressure-transfer and moving-threshold ledger
28 Dec 2026. **PROVED** exact signed local and speed-layer coupled balances, conserved donor-wise kinetic pressure redistribution, and a new finite remote speed-layer transfer sector. **OPEN:** cumulative critical production on the remaining contiguous speed layers and actual extreme peak self-work. Distinguish the level variable from a Fourier frequency, and a pressure donor from the recipient of kinetic work. No new D3 expenditure.

## 1. Full actual local amplitude/direction law
One smooth finite-energy unforced ℝ³ NS solution, ν>0, same initial data and history. U=||u||²,Z=||∇u||²,A=||Lu||²,L=−Δ,M=max Z,X=M/Z0,w=1/(1+log X). Let s=|u|, n=u/s on s>0, a=−∇p+νΔu. The exact material equations are
D_t s=n·a, D_t n=(I−n⊗n)a/s,
(D_t−νΔ)s=−n·∇p−νs|∇n|².
Thus pressure, directional deformation and genuine viscosity remain coupled; transport is volume-preserving and does not create physical speed entropy by itself. Use positive speed thresholds so direction at zero causes no division.

Define speed-volume distribution ρ_t(dr)=∫δ_{s(x,t)}(dr)dx on r>0, G_t(dr)=∫|∇s|² δ_s(dr)dx and H_t(dr)=∫|∇n|² δ_s(dr)dx, all locally finite on positive levels on smooth prefixes. J_P(dr)=∫(−n·∇p)δ_s(dr)dx. For tests compactly supported away from zero,
∂_tρ+∂_r J=0, J=J_P+ν∂_r G−νr H.
Indeed ∫f(s)Δs=−∫f′(s)|∇s|²; no sign assigned to the amplitude diffusion flux distribution. On regular smooth levels J(r) is the material flux through the speed-level surface, including pressure, physical diffusion and radial deformation. At a moving level r=k(t), its relative flux is J(k)−k′ρ(k), not J(k) alone. For hard kinetic stock ∫_{s>k}s²/2, when level fluxes have ordinary traces, its rate is
∫_{r>k} r J(dr)+(k²/2)(J(k)−k′ρ(k)).
More generally use the weak tested equation with smooth approximants; no delta terms silently dropped at a tangency or a nonregular level. Viscosity in the material amplitude flux contains the level derivative of G; only the full convex entropy viscosity is nonnegative. Compression/expansion of speed-level populations is not a new loss of kinetic energy.

## 2. Coupled kinetic and cubic entropies, exact threshold exchange
For any positive speed threshold r(t), (not a spatial radius or Fourier cutoff), define
G_r(s)=(s−r)_+²/2, F_r(s)=(s−r)_+³/3,
v_r=(s−r)_+ n, q_r=(s−r)_+² n.
Write E_r=∫G_r, S_r=∫F_r, J_r=∫(s−r)_+²=2E_r, L_r=∫(s−r)_+. For fixed scalar pressure p_D denote P_{2,r,D}=−<v_r,∇p_D>, P_{3,r,D}=−<q_r,∇p_D>. Full pressure sums are P2,r,P3,r. Exact local viscous costs at s>r:
d2,r=ν[|∇s|²+(s−r)s|∇n|²],
d3,r=ν[2(s−r)|∇s|²+(s−r)²s|∇n|²],
both zero below. Integrated D2,r≤νZ, D3,r≤D3. Full material transport integrates to zero. Exact equations on moving thresholds:
E_r′+D2,r=P2,r−r′ L_r,
S_r′+D3,r=P3,r−r′ J_r.
These are literal same-history identities; threshold movement is a bookkeeping transfer, not physical dissipation. Use F_r and G_r with their weak Hessians; first derivative vanishes at level. At fixed time, S_r=2∫_r^∞ E_l dl, D3,r=2∫_r^∞ D2,l dl and P3,r=2∫_r^∞ P2,l dl, with exact moving lower-limit term, no repeated kinetic expenditure.

Choose h=h0 X^.25, k=k0 X^β with .25≤β≤.5, k0≥h0. Broad-layer entropy S_B=S_h−S_k≥0; peak S_E=S_k≥0. Broad/peak viscosity D_B=D3,h−D3,k≥0 by ordered Hessians, D_E=D3,k≥0; pressure signed P_B=P3,h−P3,k, P_E=P3,k. Broad layer is a convex **speed-layer** stock, not hard physical support {h<s≤k}; it also has contributions at s>k. Weighted joint law:
d(w S_B)+w D_B dt = w P_B dt −(w² S_B+wh J_h/4)dlog M +w β k J_k dlog M,
d(w S_E)+w D_E dt = w P_E dt −(w² S_E+w β k J_k)dlog M.
The transfer w β k J_k has exactly opposite signs and cancels in the combined ledger. Both memory terms of the original S_h remain. No monotonicity of s, pressure or enstrophy assumed; M nondecreasing. These equations include the exact full local pressure, transport, speed compression/expansion, directional diffusion, migration.

On extreme s>k,
F_h−F_k=(k−h)s²−(k²−h²)s+(k³−h³)/3,
q_B=q_h−q_k=2(k−h)u−(k²−h²)n.
The convex kinetic cap C_B=(k−h)s²−(F_h−F_k) has Hessian 2(k−h)I−(Dq_h−Dq_k)≥0 (radial and tangent eigenvalues). Its complementary viscosity is 2(k−h)νZ−D_B≥0; pressure is exactly −P_B since <u,∇p>=0. Its time-dependent coefficient gives d[(k−h)U], not constant kinetic stock; subtract broad equation from d[(k−h)U]+2(k−h)νZ dt=(k′−h′)U dt. Hence the broad pressure exchanges with this kinetic cap. Subtracting the neutral kinetic *test* without retaining its complementary storage would instead give a nonpositive viscosity, not a free damping term. No new energy stash.
At extreme k=θ X, on record Z=M, J_k≤C Z³/k⁴ by s-tail Sobolev; thus kJ_k≤C_data θ^-3. The critical transfer ∫w k′J_k is at most logarithmic in log X at this extreme threshold, not automatically a finite budget. This particular transfer cancels exactly in the combined equation anyway.

## 3. Actual kinetic pressure transfer by speed levels, donor/receiver distinction
For any account of pressure p_D which is a scalar pressure gradient (e.g. actual amplitude-donor stress split p_D=Riesz_ij[χ_D(s)u_i u_j], or fixed actual solenoidal Fourier donor and scalar output filter), define signed kinetic work measure
σ_D(dr)=∫ (−u·∇p_D) δ_s(dr)dx,
T_D(r)=σ_D((r,∞))=−∫_{s>r}u·∇p_D dx.
Because u solenoidal, σ_D(total)=0 separately for each such scalar gradient. Pressure of a donor class redistributes kinetic work among speed receiver regions, not an external source, NOT a direct donor's lost energy. If pressure is split via a spatial cut of a gradient kernel that is not itself a scalar gradient, do not claim independent neutrality for that piece; regroup it with its complement first.
For a finite amplitude partition of unity χ_D(s)≥0, stress u_i u_j=∑χ_D u_i u_j exact, p=∑p_D; donor amplitude masks need not preserve divergence or be solenoidal, pressure Poisson is applied to the full stress, not to an incorrectly filtered velocity equation. For any receiver partition χ_R(s) sum_D/R consistent; signed matrix T_{D,R}=−∫χ_R u·∇p_D obeys ∑_R T_{D,R}=0 for each D, total ∑_D T_{D,R} actual pressure work on that receiver. Its coefficients can both signs, no causal conclusion from instantaneous correlation.
Let f3,h(s)=(s−h)_+²/s, f2,K(s)=(s−K)_+/s. Then pressure work with q_h or v_K is ∫f σ. Since f3,h′(r)=1−h²/r² for r>h and f2,K′(r)=K/r² for r>K, signed-measure Fubini gives exact identities
P3,h,D=∫_h^∞(1−h²/r²)T_D(r)dr,
P2,K,D=∫_K^∞ K/r² T_D(r)dr.
Consequently
P_B,D=∫_h^k (1−h²/r²)T_D(r)dr+(k²−h²)∫_k^∞ T_D(r)/r² dr.
Here the broad layer receives a diminishing coefficient at the far extreme levels; the self peak cubic pressure P_E has coefficient 1−k²/r² for r>k and lacks this attenuation. For ANY K≥k, the exact tail of the broad source from speed levels r≥K is
P_B,D^tail=((k²−h²)/K) P2,K,D.
This is an exact physical kinetic pressure redistribution projected onto a speed-layer test, NOT the unmodified pointwise cubic source on {s>K}; its complement below K is retained. Equivalently subtract 2(k−h)u from q_B by global pressure neutrality, then the compensated test above K is −(k²−h²)n. The latter is a different spatial partition of the same ledger and must not be added as another pressure owner.

## 4. New absolute paid transfer from separated speed scales
For p_D formed from actual amplitude-stress partitions, full p, or scalar pressure with actual Fourier-projected donors, ||p_D||₃≤C||u||₆²≤CZ by order-zero Riesz estimate, norm contraction in H¹ for the projected donors; for split smooth amplitude stresses χ_D≤1. For artificial fields after old/fresh subtraction do not assert identical current Z norms without correction. Apply this independent speed-layer grouping either before or instead of the earlier Fourier ownership; never double count.
From divergence-free u, P2,K,D=∫_{s>K} p_D (K/s) n·∇s. Using Hölder (3,2,6) and true volume bound |{s>K}|^(1/6)≤||u||₆/K≤C√Z/K,
|P2,K,D|≤C Z²/K.
Therefore the exact broad-layer remote transfer has
w |P_B,D^tail|≤C (w k² Z/K²) Z.
Take K=K0 X^(β+1/2), K0≥k0, β∈[1/4,1/2]; then coefficient ≤C_data (since Z≤Z0 X and w≤1) and the tail is integrable using only ∫Z≤U0/(2ν). Even the smaller threshold K=K0 X^(β+1/2)√w works where K≥k, with max(k,...) if needed. For β=1/4, extreme levels ≥C X^(3/4) already paid in this broad pressure ledger; β=1/2 requires ≥C X. This is sharper than the direct ∇p estimate below. No use of D3.
Alternative exact check for K=θX: original kinetic material high-speed action bound in 5369ed4d applies to v_K, giving ∫|P2,K|<∞. Since w(k²−h²)/K≤C for k≤C√X, exact pressure tail costs at most that old kinetic action. This does not imply the complete peak entropy is finite.
For comparison, ∫||∇p||²/Z² finite from ||∇p||₂≤C Z^.75 A^.25 and the original ∫Z,∫A/Z² clocks. Neutral compensated vector above K has L² bound ≤C k² Z^(3/2)/K³, hence w times pressure action ≤C (w k² Z²/K³) √Z·||∇p||/Z. The threshold K∝X^((2β+2)/3) suffices; the exact pressure-level estimate above improves it for β<1/2. Alternatively use smooth χ(s/K) in spatial compensated peak test; div n=−n·∇s/s, div(χn)=[χ′/K−χ/s]n·∇s, |P|≤C k² Z²/K² with transition retained. Same account represented differently; no additive price.

## 5. Genuine amplitude donor→receiver pressure split and remaining barrier
With χ_E(s/K) smooth, zero for s≤K, one for s≥2K, and χ_B=1−χ_E, p_E=Riesz(χ_E u⊗u) and p_B=Riesz(χ_B u⊗u). Both scalar pressures separately conserve total kinetic work. The extreme donor stress has L¹≤∫_{s>K}s²≤C Z³/K⁴. Its low pressure output at physical frequency radius R obeys ||∇p_E,≤R||∞≤C R⁴ Z³/K⁴. Paired with actual cubic receiver q_h 1_{h<s≤k} (L¹≤U), w absolute action ≤C w U R⁴ Z³/K⁴. Thus the low-output pressure from extreme donor concentration to the broad real velocity sector is finite when w U R⁴ Z²/K⁴≤C_data (e.g. K~X, R~X^.5 with dimensional constants). This is a legitimate alternative direct spatial receiver accounting; not to be added to previously paid overlapping low-output sector. Smooth low amplitude donor stress gradient gives ||∇p_B||₂≤C K√Z when its cutoff at K; kinetic recipient loss and critical recipient loss differ by the exact extra speed factor, no assumed pointwise pressure sign.
The outstanding terms from the exact broad/peak equations are proximal broad levels (h to k), intermediate levels (k to the paid K), and the peak self pressure P3,k, together with the original memory. The remote estimate does **not** close peak self-work, whose critical weight tends to one rather than k²/r². Nor does it prove every regenerative event reaches K~X: the selective annular price establishes only its support above 2h, and the actual cost may reside entirely below a given extreme cutoff. For each stage the exact physical selective D3 splits into {2h<s≤K} and {s>K}; at least one carries ≥d_H/2, so if infinitely many stages then at least one corresponding set has a divergent harmonic subseries. This is a necessary statement, not an upper bound or a theorem that one sector disappears.
The preceding record pressure-energy proof and scalar kinetic action do not control the remaining critical self-price. The original selective price, harmonic necessity, HH Fourier middle residual and 3/4 D3 remain as before; no inference of global regularity. 
