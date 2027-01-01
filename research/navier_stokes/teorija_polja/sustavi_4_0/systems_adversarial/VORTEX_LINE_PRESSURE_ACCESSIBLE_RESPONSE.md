# Vortex-line physical response: a mandatory part cannot be driven by full pressure
2027-01-01. Same full smooth finite-energy unforced incompressible R³ NS ν>0. Follows f7fcf481, cd5a9000 and 98149550. GLOBAL REGULARITY OPEN. ¾D₃ untouched. 

## 1. Physical longitudinal and transverse flux
Let F=Aω=Sω=(ω·∇)u, T_F=∇p⊗ω+2ν A(∇ω)ᵀ, Q=||F||₂². At |ω|=r>0, χ=ω/r, P_⊥=I−χχᵀ. With A=∇u, 
 ∇ω=χ⊗∇r+r∇χ.
Therefore
 T_F χ=r∇p+2ν A∇r,
 T_F P_⊥=2ν r A(∇χ)ᵀ.
The full pressure flux is directly longitudinal in the vortex-direction column; transverse flux is mixed viscous directional geometry. This is a true physical decomposition, not an arbitrary Cartesian one. Pressure still changes all directions indirectly via S evolution. At ω=0 use the original undivided T_F. Pointwise contraction has exact two parts
 ∇F:T_F= (∇Fχ)·(r∇p+2ν A∇r)+2ν r (∇F P_⊥):A(∇χ)ᵀ.
At zeros no direction is artificially assigned. Do not separate final global gradient projection of these two local tensors as independent budgets.

Also from ∂_jA_ik=∂_kA_ij,
 ∇F−A(∇ω)ᵀ=(ω·∇)A+A(∇ω−(∇ω)ᵀ).
Here (∇ω−(∇ω)ᵀ)v=(curl ω)×v, curl ω=−∆u. This identifies the genuinely coupled vortex-line derivative and the rotational gradient correction in the negative square of f7fcf481.

## 2. Exact kinetic constraint on pressure-visible response
Define G=(ω·∇)F=(ω·∇)^2u (directional response derivative, not simply scalar curvature of vortex lines). Since div ω=0, integration by parts on smooth finite-energy state:
 ⟨u,G⟩=−⟨(ω·∇)u,F⟩=−Q.                              (V1)
In particular G cannot vanish for nonzero F. On a complete vortex line, if G identically zero along it then F constant along that line; u bounded on a smooth prefix, hence F must be zero there. This is a direct physical restriction: a nonzero stretching response cannot be spatially unchanged along an entire vortex line. No claim of global transport trajectory equivalence (vortex-line parameter is spatial, not material time).

The real pressure work in the F ledger is
 −∫F·Hω=⟨∇p,G⟩=⟨∇p,(I−Π)G⟩,
where Π is Leray projection. Uniform spatial pressure acceleration pairs zero also since ∫G=0 on sufficiently decaying fields (or periodic). Since u solenoidal and E=||u||₂²/2>0, V1 enforces a mandatory exact solenoidal part:
 G=−(Q/(2E))u+G_perp+(I−Π)G,   G_perp=ΠG+(Q/(2E))u⊥u.
All three parts orthogonal, so
 ||G||₂²=Q²/(2E)+||G_perp||₂²+||(I−Π)G||₂².             (V2)
Consequently 
 |−∫F·Hω|≤||∇p||₂ sqrt(||G||₂²−Q²/(2E)−||G_perp||₂²).
The pressure-visible piece is restricted by actual vortex-line geometry; compulsory solenoidal component is not a new loss in kinetic energy and cannot be counted separately. V2 alone gives no uniform positive fraction on all high records (global E can be large relative to local scale).

## 3. Stronger whole-field material-zone projection without double count
For four true material/active masks χ_a summing to one, let v_a=Π(χ_a u) (not raw masked velocity, which is not generally solenoidal). Then Σv_a=u. Let Gram M_ab=⟨v_a,v_b⟩, c_a=⟨G,v_a⟩. Orthogonal projection onto their actual span gives exact minimum unavoidable solenoidal squared norm cᵀ M^+ c (Moore-Penrose, including rank changes). Therefore 
 ||(I−Π)G||²≤||G||²−cᵀM^+c,
 cᵀM^+c≥Q²/(2E).
This is a simultaneous multi-zone restriction on the SAME pressure-visible G; don't sum four independent individual lower bounds. For each c_a,
 c_a=−⟨F,(ω·∇)v_a⟩,
 and writing v_a=χ_a u−∇φ_a gives
 −c_a=∫χ_a |F|²+∫(ω·∇χ_a)u·F−∫ F·(ω·∇)∇φ_a.
Retain real spatial boundary and projection correction. Sum recovers Q. This enables actual material measurements of solenoidal geometry with changing roles and no double-counting. No guarantee Gram pseudoinverse is uniformly conditioned and no need to assume it; projection is exact.

## 4. Independent Fourier control
Use genuine 3-coordinate periodic initial field +u from f86b8aa3. Gaussian-integer convolution with 2û integer, 4F̂ integer and 8Ĝ integer gives exact (normalized spatial average):
 ||u||₂²=7/2, Q=5, ⟨u,G⟩=−5, ||G||₂²=121/4=30.25.
Actual Fourier Leray splitting gives
 ||(I−Π)G||₂²≈7.48541593855,
 ||ΠG||₂²≈22.76458406145,
 compulsory Q²/||u||₂²=50/7≈7.14285714286.
Here pressure-visible fraction of G norm² is ~0.24745177. This is an example, not a universal fraction. Full pressure actual p determined by the complete field; only its possible coupling measured by the projection. No dynamic claim from one snapshot. Fixed Fourier modes and exact coefficients allow independent repetition. 

## Status
DOKAZANO: vortex-line constraint V1/V2, one physical longitudinal/transverse flux, exact compatible pressure restriction and simultaneous four-zone Gram. UVJETNO: if actual pressure-visible G and mixed viscous response are cumulatively controlled, renewal is excluded. OTVORENO: near-pressure/mixed flux upper on actual A/B sequences. ¾D₃ untouched.
