# Gap-free three-direction moments and unavoidable branch-A response renewal
2027-01-01, 03:00 research checkpoint. Full unforced smooth finite-energy incompressible R³ NS, ν>0. One fluid, no reset, ¾D₃ untouched. GLOBAL REGULARITY OPEN. Extends bf32d630, 349b5f57, de7c6348 and full-domain temporal mechanism 10721192. The identity for Sω itself is known in the DRNAS shape equation e35dbc70; new point is gap-free complete directional moment representation and a repeated quantitative *un-normalized* response-growth requirement on A blocks. 

## 1. Complete three-direction spectral measure without arbitrary angular cutoff
At every actual point define W=ωᵀω, P=ωᵀSω, Q_loc=ωᵀS²ω=|Sω|². If S has eigenvalues λ_i, ω-components w_i, these are the first three moments of the positive spectral measure μ=Σ_i w_i² δ_{λ_i}. Given the eigenvalues, these three moments uniquely determine the three weights when distinct (Vandermonde); when equal, they uniquely determine the total weight of each distinct eigenvalue. No physically meaningless split into individual axes at collision. These are scalar invariants of the complete directional distribution of ω relative to S; orientation and spatial tensor information still require actual S,ω and full gradient. No mask threshold required. Pointwise positivity W Q_loc≥P² and support in actual three eigenvalues. All true directions are summed before any modulus.

Exact material evolution, including full H=∇²p:
 D_t W=2P+2ν ω·∆ω.
 D_t P=Q_loc−ωᵀHω+ν(2∆ω·Sω+ω·∆Sω).
 F=Sω:
 D_t F=−Hω+ν(∆S ω+S∆ω).
 D_t Q_loc=−2 F·Hω+2ν F·(∆S ω+S∆ω).
The S² and Sω stretching contributions cancel in D_t F, and O²ω=0. Thus the local *third moment* Q_loc has no direct quadratic self-stretching source; actual pressure and viscosity change it, including spatially mixed geometry. This is not a statement that viscosity always decreases Q_loc. Gap-free even through equal eigenvalues and ω=0. Retain all three matrix components of F and Hω.

Let M_mix=Σ_k (∂_k S)∂_kω; L=D_t−ν∆. Exact product equation
 L F=−Hω−2ν M_mix.
For `Q(t)=||F||₂²` (global, not Q_loc), integrating actual divergence-free transport yields
 (1/2)Q'(t)+ν||∇F||₂²=−∫F·Hω−2ν∫F·M_mix=:S_F(t).      (M1)
For a material/active mask χ the equation adds ∫ (|F|²/2)(D_tχ+ν∆χ) on RHS, and dissipative/source terms weighted by χ. All four zone weights sum to unity and their boundary/recruitment cancel. No separate energy reserve: (M1) is a higher physical response ledger, not the kinetic energy equality. Signed pressure work and signed viscous mixed term may compensate. Do NOT discard M_mix or assert its sign.

## 2. A requires repeated regeneration of this full gap-free physical response
Set Z=||ω||₂²/2, R_j=2^j R_0, I_j=[t_j,t_{j+1}], m_j=∫_I Z, h_j=ν³/R_j², ℓ_j=ν²/R_j. A assumption only X_j=R_j m_j/ν³≤M along hypothetical infinite first-hit sequence. Audited de7c6348 gives |I_j|≤D_M h_j, D_M=3M²/(2·2^19), and |I_j|≥196608 h_j. Includes all returns. From Z'=∫ω·F−ν||∆u||₂² and Cauchy on the SAME record,
 R_j≤∫_{I_j}∫ω·F≤ (2 m_j ∫_{I_j}Q)^(1/2).
Therefore at some true time s_j∈I_j,
 Q(s_j) ≥R_j²/(2m_j |I_j|) ≥c_M R_j^5/ν^6, c_M=(2M D_M)^−1.   (M2)
This is a necessary production peak, not assumed alignment or dominant direction.

The matching uniform A upper, with a possibly much larger unknown constant, follows from genuine past smoothing. Scale each late I_j and preceding I_{j−1} by ℓ_j,h_j and velocity ν/ℓ_j. Then ||∇U||₂²≤4 over both intervals (first hits), previous interval length at least 4·196608 and total length ≤5D_M. By the palinstrophy integral from f253a5cb, ∫ on preceding interval ||∆U||₂²≤C_M. Select a real past anchor inside I_{j−1} with bounded ||∆U||₂². For Y=||∆U||₂², B3=||∇∆U||₂², differentiate actual equation; highest transport cancels, full pressure orthogonal to solenoidal test, remaining terms ≤ C||∇U||₂ ||∇²U||₄²≤C||∇U||₂ Y^(1/4) B3^(3/4). Young gives Y'+B3≤C||∇U||₂^4 Y. Grönwall on bounded real interval yields uniform Y on I_j. Sobolev interpolation then ||S_U Ω_U||₂≤C||∇U||₄²≤C_M. Undo scale: Q(t)≤C_M R_j^5/ν^6 throughout I_j. (M3)

Choose finite integer L=L(M) with C_M 2^(−5L)≤c_M/2. For every disjoint block of L+1 records, last record i, start t_{i−L} and actual peak s_i from M2, M2–M3 give
 (ν^6/R_i^5)∫_{t_{i−L}}^{s_i} S_F(t)dt
 = (ν^6/(2R_i^5))[Q(s_i)−Q(t_{i−L})]+(ν^7/R_i^5)∫||∇F||₂²dt
 ≥c_M/4.       (M4)
Thus normalized common pressure/mixed-viscous response work must be renewed with strictly positive lower bound on every such block. Infinite disjoint block sum diverges. No permanent donor, no fixed axis, no sign of pressure, no omitted returns. This isolates an independent signed renewal target; it does NOT prove a contrary upper bound. Even if one direction changes label, it cannot erase M4 because Q is exact spectral moment.

## 3. Remote pressure cannot carry this repeated A-normalized response
For each true recipient x, use actual q=tr(∇u²), whose L¹≤2Z, and split its canonical Newtonian Hessian at distance d_j=Λ_j ℓ_j. The far part is a smooth integral D²G against q with |x−y|>d_j, local trace term in near. Thus ||H_far||∞≤C Z/(Λ_jℓ_j)³, no source region made autonomous. By M3 and first hits, ||F||₂ ||ω||₂≤C_M R_j³/ν³. Actual complete record time ≤D_M h_j yields
 (ν^6/R_j^5)∫_{I_j}|∫F·H_far ω|dt≤C_M Λ_j^(−3).
Take Λ_j=(1+j)^β, β>1/3, and d_j→0 despite increasing relative reach. Then sum over every record finite, hence far pressure cannot supply the divergent normalized work in M4. For each whole block normalized by R_i^5, earlier record factors (R_j/R_i)^5≤1 preserve the summability. This is an upper on the same pressure channel only, not a separately charged reservoir. Near H and viscous mixed geometry remain. Remote past influence on actual A,ω not removed. 

## 4. Exact narrowed question / conditional class
On A, full field must repeatedly rebuild F=Sω, independent of which spatial zone or principal direction appears to dominate. Direct stretching alone cannot rebuild F; its evolution has only actual pressure and mixed-viscous geometry. If the integral of the residual signed near work −∫F·H_nearω−2ν∫F·M_mix, normalized by last-record R_i^5/ν^6 on the disjoint blocks above, had finite positive sum or even mean strictly <c_M/4 after far errors, A would be excluded. No such inequality has been proved in general. Earlier existing energy does not bound this source at critical near scale. B with unbounded X needs separate treatment (no M3 claimed).

DOKAZANO: complete gap-free measure, actual full F ledger, necessary A peak and block renewal, remote-pressure summability. UVJETNO: A excluded under additional residual source upper in §4 (trajectory criterion not proven for all data). OTVORENO: near-pressure/mixed-viscous renewal and global regularity. ¾D₃ untouched.
