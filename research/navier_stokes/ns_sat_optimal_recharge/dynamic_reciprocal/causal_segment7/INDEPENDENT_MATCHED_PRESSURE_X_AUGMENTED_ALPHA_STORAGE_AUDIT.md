# Independent matched pressure–X augmented alpha storage audit

**DOKAZANO:** exact pressure mean/centered response, pressure–storage coupling, and uniform lower endpoint of the augmented storage. The latter is a genuine improvement over the plain signed ξX endpoint. **OTVORENO:** actual joint jerk/pressure/gradient, activation and unfavorable coefficient cumulative control.

## Matched pressure and normalization

Use the previous exact density bridge and pressure notation from dd3b442be0ebe0371c1c8f4c287396a33f973ba9, cde409e7d7ef4cd142524ad83f126b7859b1efce, and independently audited mu/B bridge d42daf3688de25ad6f0e5ced9b7ae6ec50f1ef6d. On compact smooth prefixes set U=||u||²,Z=||ω||²,c=Z/U,s=log(U0/U),χ=(P−νA)/(νcZ), ξ=(χ−ℓ)/χ on χ>ℓ≥1, zero otherwise. The density B>0 locally; no uniform terminal lower bound. X=K/(νcB). Define
  P0=∫z_p, z_p=−ω·H_pω/Z, p̂=P0/(2ν²c²),
  P_W=∫W z_p, y=P_W/(2ν²c²B), z=p̂+y=(∫b z_p)/(2ν²c²B),
  E_*=(I/2+2D_b)/(cB), L_*=L_B/(2νcB).
Here z is the actual matched normalized pressure source, not enstrophy, and all symbols use the same physical history.

For reference the pressure-density evolution is exact: ℒz_p=Pcal−2kz_p with ℒ=D_t−νΔ, k=Y/Z. In deriving it, ℒH_p=∇²ℒp−(∇u)^T H_p−H_p ∇u−Σ_l ∂_lp ∇²u_l; the terms 2q·H_pω and ω·[(∇u)^T H_p+H_p∇u]ω cancel because q=(∇u)ω. The differentiated Poisson equation Lℒp=−2tr((∇u)^3)−2tr((∇u)H_p)−2div(S∇p)−2νΣ_l tr((∂_l∇u)^2) follows by [D_t,L]=2div(S∇), L=−Δ; the common viscous trace cancels before any estimate. This confirms pressure jerk is actual full dynamics, not a prescribed force of convenient sign. Diffusion cross terms in Pcal remain as in the source archive.

The centered pressure density d_p=z_p−P0ρ has ℒd_p=Pcal−ρ∫Pcal−2kd_p−2P0g. Product integration with b gives
  P_W'=∫W Pcal−2kP_W−2P0 C+2∫g d_p/r+ν∫d_p|∇b|²−2ν∫∇b·∇d_p.
Thus because (log c)_s=1+χ, (log B)_s=X+L_*, and C/(νcB)=X−E_*,
  p̂_s=J0−(2+3χ)p̂,
  y_s=J_W−(2+3χ+X+L_*)y−p̂ X+p̂ E_*.
Add to get
  z_s=J_z−(2+3χ+X) z, J_z=J0+J_W−L_*y+p̂ E_*.
J_z retains all actual pressure jerk, covariance, derivative and F1 contributions. No sign assumed.

The true X equation is
  X_s=y+R_X−a X, a=1+χ+(log B)_s=1+χ+X+L_*,
with R_X the entire actual nonpressure K'/(2ν²c²B). The exact I+ξX bridge is
  (I_thr+ξX)_s=ξ[R_T,np+z−(1+χ+L_*)X−X²]+ξ_s X,
where R_T,np is the entire matched transformed nonpressure physical source. This distinguishes R_X and R_T,np: do not identify their signed sources or allocate their terms as interchangeable budgets.

## Positive-part pressure plus quadratic storage

Put H=z_++X²/2. For locally AC z, (z_+)_s=1_{z>0}z_s a.e., also at level coincidences and tangencies by the AC level-set derivative property. Thus
  H_s=1_{z>0}J_z−(2+3χ+X)z_++X(y+R_X−aX).
Using y=z−p̂ and z=z_+−z_-, the terms −Xz_++Xz cancel exactly to −Xz_-. Consequently
  H_s+(2+3χ)z_++aX²=1_{z>0}J_z+X(R_X−p̂)−Xz_-.
All signs and coefficients verified. The cross against negative pressure is not discarded.

For fixed κ>0 define S_aug=ξ(X+κH). Its endpoint has the genuine uniform lower bound
  S_aug=ξ[(κ/2)(X+1/κ)^2+κ z_+−1/(2κ)]≥−1/(2κ)
because 0≤ξ≤1. This bound needs neither B lower nor bounded X,z, nor positive terminal U, nor eventual favorable residence. It resolves the previously open lower endpoint of the plain ξX storage in this augmented accounting. Initial S_aug is finite on a nonzero regular initial prefix. No uniform upper endpoint is implied.

Adding κ times the H equation with activation and product chain to the original bridge gives the exact law
  (I_thr+S_aug)_s
  + ξ[κ(2+3χ)−1] z_+
  + ξ(1+κX) z_-
  + ξ[1+κ(1+χ+(log B)_s)] X²
  = ξ[R_T,np−(1+χ+L_*)X+κ 1_{z>0}J_z+κ X(R_X−p̂)]
    + ξ_s(X+κH).
In this derivation the original pressure +ξz on the right is z_+−z_-, hence coefficients are κ(2+3χ)−1 and 1+κX, not κ(2+3χ) and κX. The original −ξX² is present once only as the leading 1 of the combined coefficient. The additional factor κ a comes from the actual H derivative, and may be adverse. It is not a second freely spendable physical square.

## Actual favorable and open sectors

On active χ>ℓ≥1, choosing κ≥1/5 gives κ(2+3χ)−1>0 (strict even if κ=1/5). The z_- coefficient is nonnegative only when X≥−1/κ (unless z_-=0), and X² coefficient nonnegative only when a≥−1/κ (unless X=0). Neither inequality is implied by χ>1: B can decrease and X is signed. Uniform lower endpoint does not imply these other favorable properties. If favorable masks are used, retain signed endpoint and boundary transfer through their complement, and never debit the original quadratic term again in a separate prior favorable allocation. The whole displayed signed law also permits joint compensation where one coefficient is negative.

The remaining forcing contains 1_{z>0}J_z, X(R_X−p̂), the matched transformed nonpressure terms, and the actual moving activation return. Full pressure jerk is still present in J_z; no derived upper bound from finite energy, no assumption of uniform pressure-square integral, no implied divergent pressure response. A sufficient uniform signed upper bound of the entire RHS minus the signed dissipative-side integral, using the original budgets, would bound I_thr thanks to the endpoint below; that estimate is precisely not established.

## Threshold contacts and BV qualification

For locally AC ℓ, ξ is locally AC: on active χ≥ℓ≥1 use ordinary derivative ξ_s=(ℓ/χ²)χ_s−ℓ_s/χ; where inactive its derivative zero a.e. At χ=ℓ the continuous activation value is zero, so no artificial episode jump. No division by ξ or by χ off mask. Positive-part z contact creates no atom. These facts cover arbitrary accumulation, nested visits, and last unfinished active intervals on every regular prefix.

For merely BV ℓ on a compact regular prefix, ξ is BV (χ locally AC, active denominators ≥1). Then the correct storage product is dS_aug=ξ d(X+κH)+(X+κH)dξ, with the latter a Stieltjes measure, including singular-continuous parts and actual jump ΔS_aug=(X+κH)Δξ at a continuous physical state. The original I_thr is integrated against ds, unaffected by isolated jumps, but its storage ledger must include all such activation contributions. Finite BV on each prefix gives finite local variation, not independently uniform terminal forcing because X+κH has no uniform upper bound. One must not replace the measure by ξ_s ds while omitting contacts with jump thresholds.

Thus the exact new coercive endpoint and matched pressure cancellation are established. The signed cumulative forcing remains open, including U→0 (s may be infinite), B→0, arbitrary adverse coefficient episodes. Protected J_E/A and ¾D3 untouched. GLOBAL REGULARITY — OPEN.
