# Uniform full scalar exterior viscosity matching by bounded high receiver stock
A new exact TWO-SIDED signed prefix bound of the full physical scalar exterior viscosity minus the comparable filtered viscosity, through all adaptive caps including recovery. No high derivative regularity assumption beyond previously proved clocks/G0 and no common-square or ¾D3 debit. The critical comparable scalar endpoint remains.

## 1. Full original scalar high receiver and uniformly bounded stock
Use original scalar current annular receiver T_j=m_j I−K_j*, K_j=χ_jρ^-3, original scalar coefficient b=2(c/3)(κ+1), exterior selector ζ_j. Fixed smooth lowpass profile Π_K as in previous moving-boundary theorem. Define high complement T_hi,j=T_j(I−Π_K), full scalar increment operator (not just old high constant). Actual adaptive K=max(Λ_j,K_*s_j^-δ/d_eff), d_eff=max(d,Q^-3/2), d²=(Z+a)/(ZA), a=A/M². Full high receiver support |k|≥K and bounded T_j multiplier, exact complement of adaptive upper. Define f_hi,j=⟨h,T_hi,j u⟩.

Both h and u in this paired inner product can be restricted to high receiver support by Parseval. The following three spectral-tail estimates hold:
|f_hi,j|≤C min(K^-2 G0 Z, K^-3 Z^(3/4) A^(3/4), K^-1 E^(1/4)Z^(5/4)).
First uses h H¹ via G0√Z and u H¹, second h H¹ via Z^.75 A^.25 and u H², third h L² and u H¹. Every original multiplier is bounded in L² with derivatives commuting. These are precisely earlier moving-boundary stock weights without log-rate factor.

On d_eff=d≤1, distinguish:
a≥Z: d²≤2/(ZM²), G0≤CQ gives first bound ≤Cs^(2δ)/M≤Cs^(2δ)d^(2/3);
a≤Z: d²≤2/A, Z²≤2E A yields second ≤C_E s^(3δ)d^(3/4)≤C_E s^(3δ)d^(2/3).
On d_eff=d≥1, d²Z²≤2E+Z/Z0² gives Z≤C/d and third ≤C s^δ d^(-1/4).
On record floor d_eff=Q^-3/2, first bound ≤Cs^(2δ) Q^-1. Lower cap K≥Λ_j only improves all these high tails. Thus Σ_j |f_hi,j|≤C uniformly in time and all record/scale counts; no critical Y bound assumed. The actual weighted high stock F_hi=Σ ζ_j f_hi,j bounded both signs at endpoints.

## 2. Full true pressure on high receiver
Use FULL g=∇p (not already split pressure-input masks). Genuine Poisson and Sobolev give
||g||₂≤C Z^(3/4) A^(1/4), ||∇g||₂≤C Z^(1/4) A^(3/4), ||g||₃≤C sqrt(ZA).
Therefore ||Dh(u)g||₂≤CZ√A and the first high receiving pairing gains K^-2√A from u H² tail; second high pairing gains two K^-1 tails from ∇h₂≤C Z^.75 A^.25 and ∇g₂. Consequently
|P(T_hi,j,g)|≤C K^-2 ZA≤C s^(2δ) d_eff² ZA≤C s^(2δ)(Z+a).
Last inequality exact: if d_eff=d it is equality Z+a, if d_eff floor Q^-3/2 then Q^-3 ZA=Z0²(Z/Q)a≤Ca. Sum shells then shared finite time clocks. This is a bound for true full pressure, not relying on signed low receiver subtraction. No assertion for x-dependent masked pressure stress without its actual reconstruction.

## 3. Exact two-sided high receiver viscosity telescope
Transport C(T_hi,j)=C(T_j)−C(T_up,j) by linearity, and the original physical minus adaptive upper filtered transport mismatch was proved uniformly absolute in ANCHORED-JOINT-RADIAL-FILTERED-TRANSPORT-CLOSURE.md on ALL exterior shells (active and inactive pair caps). The time derivative of high complement has opposite sign to adaptive upper, so its absolute boundary integral is controlled by ANCHORED-RELATIVE-ADAPTIVE-VARIATION-SCALAR-BOUNDARY.md. The original ζ_j boundary term can also be bounded directly using sup |f_hi,j|≤Cs^δ and TV ζ_j≤1, sum geometry. No derivative of adaptive pair or pressure-source mask is taken. Smooth cutoff profile only, not sharp spectral delta.

The exact full NS stock identity, now for this high receiver, is
dF_hi/dt = Σ ζ_j[P(T_hi,j,g)+C(T_hi,j)+V(T_hi,j)] + B_hi,
V(T)=ν[2⟨h,ΔTu⟩−⟨Q_h,Tu⟩],
where Q_h=Σ D²h(u)[∂_i u,∂_i u] and B_hi contains the two actual moving cutoff terms. Every term OTHER than V has just been uniformly bounded (stock endpoints and signed/absolute time actions). Therefore
sup_{t<T}|∫₀ᵗ Σ ζ_j V(T_hi,j) ds|≤C_T.
This is a genuine TWO-SIDED signed prefix bound on the FULL high receiver scalar viscosity, through all caps including recovery. We do not infer absolute variation or negative sign. It uses no high-pass positivity or extra D3. The older active kernel mismatch lemma is a subordinate identity, not an additional paid term.

Fixed low receiver T_low,j=T_j Π_Λ already had uniform signed/absolute aggregate viscosity from critical half-power low receiver proof. With exact T_mid=T_j(Π_K−Π_Λ),
V(T_j)−V(T_mid,j)=V(T_hi,j)+V(T_low,j).
Thus the FULL physical scalar exterior viscosity matches comparable filtered scalar viscosity up to uniform signed prefix bound on all exterior shells. This is stronger than merely controlling active smooth kernel differences.

## 4. Exact original master scope: preserve old common square honestly
On reconstructed full physical scalar exterior triple, combine previous radial transport match and present viscosity match:
Σ ζ_j [P(T_mid,j,g)+C(T_j)+V(T_j)]
= (d/dt Σ ζ_j⟨h,T_mid,j u⟩) − B_mid + Σ ζ_j[(C(T_j)−C(T_mid,j))+(V(T_j)−V(T_mid,j))].
All terms on right except comparable stock derivative have uniformly bounded prefix actions. Old scalar pressure source/input/receiver subdivisions are exact known signed subtractions (their overlaps handled in earlier reconstruction). Restore full signed geometry before old upper-only weak D_g/4 contraction absorption.

IMPORTANT: V on left is the actual full physical SCALAR exterior viscosity before the K0 tensor common-square decomposition. If incorporating this as an alternative net master, reconstruct exact pre-square viscosity; removing the full scalar viscosity leaves actual traceless/memory viscosity, and the old combined K0 common square or upper-only mixed D_c/4 absorption cannot be asserted unchanged on that difference. No use of those already assigned squares in this theorem, no claiming an extra spare reserve, no opening them covertly. One may retain the original master and this exact scalar matching as a joint identity, or explicitly re-audit the remaining viscosity in an alternative master. Original microscopic joint viscosity is not claimed individually bounded by this theorem.

## 5. Coercive comparable endpoint identification, not closure
Let F_mid, F_low, F_hi denote weighted exterior receiver correlations, including b when comparing to physical stock. The exact full scalar current stock is b(F_mid+F_low+F_hi+F_micro), where F_micro is full scalar correlation with θ_j=1−ζ_j. Low endpoint uniform by old critical aggregate telescope; high endpoint proved above. Microscopic scalar endpoint bound follows from full pair representation: |F_j|≤C r_j^(3/2) Z^(3/2) using ||δh||₂≤Cr_j^.5 Z and ||δu||₂≤r_j√Z. On θ support r_j≤C Q^-2, sum gives C Q^-3 Z^1.5≤C uniform. No inference of microscopic individual viscosity bound from this endpoint.

Original global Hessian audit states S_net=F_scalar+C_R+Fhist,ψ and Y≤F_scalar+C_R because original F0≥0; C_R bounded. Thus
b F_mid(t)≥Y(t)−C,
S_net(t)=b F_mid(t)+Fhist,ψ(t)+O(1).
This identifies the genuine comparable scalar endpoint as COERCIVE if RETAINED (up to bounded additive correction). Subtracting F_mid to erase its derivative can remove the very Y control, leaving bounded correlations and remaining history only; therefore not a permissible closure proof without a separate lower stock theorem. We have no uniform F_mid endpoint bound. This exact matching narrows the joint scalar obstacle to its actual critical stock production, but does not close it or the remaining traceless/memory/mixed viscosity and unmatched sectors. No global proof. Exactly one reserved ¾D3 whole and no hidden second use.