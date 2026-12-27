# Exact dimensionless original alpha bridge: quadratic response and genuine adverse partition

**DOKAZANO:** in the same original signed alpha bridge dd4d80d59587d4d1ba292f40a67fc47e876f790b, the actual dynamical normalization yields a unit-coefficient negative quadratic term in a dimensionless storage, together with full mean-drift/activation return. A disjoint favorable selector retains a specified share of this one square, and the adverse mean sector has a necessary covariance condition. **OTVORENO:** simultaneous pressure/gradient and adverse activation/endpoint cumulative control. No global proof.

## Definitions and exact dimensionless equation

Use all definitions from dd4d80..., particularly s′=2νc, χ=k/(νc), ξ=(χ−ℓ_thr)_+/χ, zero off active, density logarithm b and B=∫ρb>0, K=J+2ν∫bd, a0=1/(ν c B)=U/(ν Z B). Define
\[
 X=a0K,\quad D_*=(D_b+I/2)/(c B),\quad D_b=\int b d,\quad
 L_B=-2νI-4νD_b+2\int gρ/r-\nu\epsilon I_0,\quad L_*=\frac{L_B}{2νc B}.
\]
All F1-related amplitude/gradient terms D_b and I explicitly retained; small measured net does not set them to zero. Exact B′=2K+L_B gives \((\log B)_s=X+L_*\). Since a0′/a0=−2νc−2k−B′/B,
\[
 X_s=\frac{a0}{2νc}K'-(1+\chi)X-X²-L_*X.
\]
No singular ξ factor. X finite on each regular prefix; no assumption of uniform endpoint.

Full original signed alpha matching I_thr′+aK′=a R_b, a=ξa0 in physical time, implies in energy clock
\[
 (I_{\rm thr}+\xi X)_s
 =\xi\frac{a0}{2νc}\mathcal R_b-\xi(1+\chi)X-\xi X²-\xi L_*X+\xi_s X .
\]
This is a genuine unit-coefficient quadratic normalization response −ξX² arising from original B evolution. Not another dissipation. All threshold derivative and exact history retained. In particular with C_s=ξ_s−ξL_*,
\[
 -ξX²+C_s X=\xi_s X-\xi(\log B)_s X=B X(\xi/B)_s .
\]
The rightmost equality shows why independent worst-case estimates of B motion and threshold motion are not a physical cancellation; the combined coefficient is the actual relative activation/normalization change.

## Exact mean drift and F1

In R_b the mean drift is −4k∫bj. Since ∫bj=K−νD_b−νI/2+kB, its dimensionless contribution a0/(2νc) times that term is exactly −2χ(X+χ−D_*). Therefore combined mean, normalization and activation block (excluding other genuine transformed sources):
\[
 \mathcal M=-\xi X²-\xi(1+3\chi)X-2\xi\chi²+2\xi\chi D_*+C_sX.
\]
The signed complement rest is the b-weighted pressure/q², true deformation, h², strain-Fisher and coupled Hessian block with β=b, never b+B because the B higher-Hessian part was already used in matching original alpha. Whole resulting law retains every physical source and endpoint.

### Disjoint favorable allocation

For fixed 0≤τ≤1, restrict to actual active χ>ℓ_thr with both
\[
 X\ge D_*\ge0,\qquad C_sX\le(1-\tau)\xi X² .
\]
Then \(\mathcal M\le-\tau\xi X²-\xi(1+\chi)X-2\xi\chi²\).
This spends at most (1−τ) of the one quadratic term in the return; it does not count −ξX² again in mean. All remaining F1 terms in D_* appear in the exact inequality. One may use the remaining τ square only inside this same combined identity; no independent credit.

On complementary geometry even if one of these two selectors fails, the **full signed M** may still be favorable by joint cancellation. Do not separately absolute-value C_sX or D_*. On active ξ>0, the full exact square (with τ<1) is
\[
 \mathcal M=-\tau\xi X²
 -(1-\tau)\xi\left(X-\frac{C}{2(1-\tau)\xi}\right)^2
 +\frac{C²}{4(1-\tau)\xi}-2\xi\chi(\chi-D_*),
 \quad C=\xi_s-\xi(1+3\chi+L_*).
\]
The polynomial undivided form is used at contacts/ξ=0; C²/ξ residual is not proved integrable.

### Necessary actual covariance in adverse mean sector

The condition X<D_* is equivalent to ∫b h<0, because
\(X-D_*=\int b h/(\nu c B)\).
But \(\int b h=\nu m B+\int W(j-pρ)\). Therefore failure requires genuinely adverse stretching covariance less than −νmB. Cauchy with true V_S=||q−pω||₂² and ζ=d0 V_S, d0=U²/(2ν²Z³), gives
\[
 |\int W(j-pρ)|≤\nu c\sqrt{2\zeta\,\mathrm{Var}_{\rho}(b)},
\quad X<D_*\ \Rightarrow\
 2\zeta\,\mathrm{Var}_\rho(b)>(m/c)² B² .
\]
This is a real necessary geometric/spectral condition, not a proof of the opposite. No uniform bound of Var_ρ(b)/B² is available; B may approach zero and rare peaks matter. Relative to this same covariance,
\(X_-≤\sqrt{2ζ\mathrm{Var}_ρ(b)}/B\).
Neither adverse mean nor K endpoint can be erased. On the other adverse return (even when mean favorable), C_s X>(1−τ) ξ X² captures true coupled activation and normalization; no mandatory sign change.

## Threshold crossing/near-sector bookkeeping (existing moving-threshold owner)

The previously proved clipped storage G_ℓ(χ)=χ−ℓ−ℓ log(χ/ℓ) on χ>ℓ, zero otherwise, controls bounded near-threshold episodes without reset. To make complementary masks explicit, take upper u=ℓ+δ>ℓ. Let H=G_ℓ(clamp(χ,ℓ,u)). Locally AC, exact derivative includes 1_{ℓ<χ<u}ξχ_s, outer term 1_{χ≥u} ξ(u)u_s, and −ℓ_s log(clampχ/ℓ). Contact sets use consistent ownership; derivatives agree a.e. on a level coincidence. Thus
\[
 \int_{\ell<\chi<u} I_{{\rm thr},s}\,ds
 \le \sup\delta²/(2\ell)+\int\delta\,ds+\int(\delta/\ell)(|\ell_s|+|u_s|)\,ds.
\]
Here I_thr,s=ξχ_s+(χ−ℓ)_+. This is the existing near-threshold owner, not a newly invented extra allowance. One may use it instead of the full μ/B bridge on that region, retaining true masked bridge boundary terms at u when restricting a storage derivative (or use full continuous activation and subtract the already paid source only once). In particular no unjustified disappearance of aK at a new outer mask.

If U has positive terminal lower limit (not assumed generally), s=log(U0/U) stays finite. For ℓ bounded BV and fixed cutoff u=ℓ/(1−θ), near contribution finite and deep active ξ≥θ. Finite s does not automatically control deep X, ξ_s or C_s²/ξ; no further conclusion. If U→0, s may diverge. Prior integrable BV envelope ℓ=1+f(s),u=1+2f(s), f>0 integrable, gives finite near term even s infinite (bounded f and variation), but deep ξ lower now f/(1+2f), possibly tends to zero; not uniform.

Structural activation obstruction: any smooth storage F(χ,X,ℓ) satisfying F_X=ξ(χ,ℓ) to preserve **full** μ/B matching must be F=ξ(χ,ℓ) X+G(χ,ℓ). Its χ derivative necessarily returns ξ_χ X+G_χ, which cannot be removed by G alone for arbitrary X. Thus full matching and universally eliminating threshold return cannot both be achieved by this independent two-variable potential. Additional true NS correlation would be needed. This is not a no-go for all possible dynamics-dependent storage.

## First remaining unsolved estimate

On the unpaid active complement, need actual signed cumulative control of the transformed pressure/stretching/viscous law plus full \(\mathcal M\), with uniform lower endpoint of ξX (or an independently justified alternative), using original finite physical budgets. The exact negative unit square, optional clipped near owner, and covariance necessary condition do not imply this. No assumption of uniform Var/B², B lower, finite activation count or future higher norms. No extra J_E/A, ¾D3; no reuse of prior b+B negative square, no dropped F1. No global regularity claim.
