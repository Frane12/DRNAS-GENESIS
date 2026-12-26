# Independent exact W_J boundary audit and actual local crossing

26 Dec 2026. **DOKAZANO** periodic rational witness and qualitative existence of smooth compact R³ witnesses with full pressure and local crossing. **OPEN** fixed-history uniform cumulative source. No dissipation debit.

Use spatially averaged periodic norms on the 2π torus, L_op=−Δ, N=−𝓟(u·∇u), U=||u||²,Z=||∇u||²,A=||L_opu||²,B=||∇L_opu||², P=<N,L_opu>, GA=<N,L_op²u>. m=A/Z,c=Z/U,γ=c/m,Δ=m−c,V=B/A−m,j=J_E/A=V+Δ²/m,n=GA/A−νc(3−γ), μ=Z′/Z, a=A′/A. s′=Z, W=(a−5μ/3)/Z, W_J=W+2ν(j−c)/Z. Definitions compatible with 522dd7eeb549624580ca9e65f0ab589130f31562 and independent 4659dcab2874df60086fbc1d066724e9489b8297.

## Full NS Fourier evaluation

u=(0,e^(−νt)sin x,w(x,y,t)); w₀=sin y−εsin x cos y+h cos 2x sin y. ε=1,h=5/4. The full divergence and all Poisson sources vanish identically in this unperturbed invariant family. Exact PDE w_t+e^(−νt)sin x w_y=νΔw. For imaginary Fourier coefficients i b(j,l), l=±1,
```
b₀(0,l)=−l/2, b₀(±1,l)=jε/4, b₀(±2,l)=−lh/4
b_{n+1}(j,l)=−ν(j²+l²)b_n(j,l)
  −(l/2)Σ_{a=0}^n binom(n,a)(−ν)^a[b_{n−a}(j−1,l)−b_{n−a}(j+1,l)]
M_p^(n)=(−2ν)^n/2 + Σ_{a=0}^n binom(n,a)Σ_{j,l}(j²+l²)^p b_a(j,l)b_{n−a}(j,l).
```
All generated 10,14,18 scalar modes retained through derivative order 2, no cutoff. U,Z,A,B=M_0,...,M_3. P=Z′/2+νA, GA=A′/2+νB; P′=Z″/2+νA′, GA′=A″/2+νB′. Exact energy identities checked.

At ν*=7849800/1219392661, reproduce
```
U,Z,A,B=(105,221,753,3317)/64, P=23/32, GA=129/32.
W_J=0,
W_J,s=699352433777487020195676160/12085342169029860464822703693 > 0.
∂ν W_J=156082260608/405469434825 > 0.
```
The second derivative route W_s+2ν[j′−c′−μ(j−c)]/Z² and the no-B′ formula return exactly equal rationals. The slope is exact for fixed initial shape because W_J=[2GA/A−(10/3)P/Z+ν((10/3)m−2c(3−γ))]/Z, affine in ν.

All additional exact strict signs:
| quantity | rational |
|---|---|
| Z′ | 25090581503/19510282576 |
| A′ | 144282759969/19510282576 |
| (AV)′ | 2996749082747/2155886224648 |
| (ZΔ²)′ | 2443713683496698/990360234447675 |
| W | 460811777024/202922790894993 |
| W_s | 179554039942625562343331889152/3033420884426494976670498626943 |
| n | 1135320430/3658177983 |
| n−νj | 92041494686/306067557911 |
| S_o=GA−ell P | −555/1889 |
| j | 12417056/8301825 |

Here ell=(UB−ZA)/(UA−Z²)=11367/1889. Moment formulas show j>0. Distinguish the protected source W_J=0 from the derivative of stored log(UQ): (log(UQ))_s=−2νj/Z<0 at the boundary. Neither W>0 nor n−νj>0 implies growth of UQ there.

Reproduce via Node: verify_independent_WJ_boundary_fourier.cjs (ad5caca057228f140851b7681ae2e1ce80d785f0); exact fractions and 17 equality/strict-sign assertions, full recurrences in the script.

## Local upward crossing, not irreversible runaway

At ν* the actual local derivative ∂t W_J=Z W_J,s>0. Smooth dependence of full smooth NS solution on positive ν yields a common sufficiently small rectangle of t≥0, ν close to ν*, on which ∂t W_J>0 and all strict signs above persist (except W_J itself, intentionally crossing). Choose any sufficiently small t₁>0 in this rectangle. At ν*, W_J(t₁)>0; for ν<ν* sufficiently close, W_J(0)<0 by the exact positive affine slope, W_J(t₁)>0 by continuity. IVT and strict transversality give one actual upward crossing in (0,t₁). This is a fixed ν and initial field throughout that trajectory. It does not assert how long the regime persists.

## Nonconstant pressure and genuinely 3D perturbation

Add a small nonzero δ sin z to the initial x component of u, keeping the other components. This is divergence free and genuinely depends on all coordinates. Its Poisson equation at t=0 has Δp=−2δ cos z ∂x w, not identically zero. The initial NS moment derivatives depend continuously on δ when the full Leray projection is retained. The affine W_J coefficient in ν is still strictly positive for small δ, so tune ν(δ)=−W_J(0;δ,0)/∂νW_J(0;δ) (only to choose initial test viscosity, never resetting the trajectory). This produces an exact boundary W_J=0 at positive ν(δ), and all strict signs persist for sufficiently small |δ|. By lowering ν(δ) slightly obtain the same strict local upward crossing, with actual nonconstant pressure. This is a qualitative existence proof; no decimal perturbation radius or exact perturbed pressure coefficient is claimed.

## Compact localization with full Poisson pressure

The torus profile is not a finite-energy R³ datum. For rigorous transfer, freeze small δ and a compact positive viscosity interval around its tuned root. Choose a smooth family of mean-zero periodic full NS solutions U_a(t), P_a(t) from a times the perturbed initial field, for a∈[0,1] and short common time, with bounded finite-order derivatives in time, x, a (smooth dependence around smooth local solutions). Choose periodic mean-zero vector potentials A_a(t), curl A_a=U_a, with same bounds. Let η_L(x) equal 1 on a cube of side L, vanish outside a cube enlarged by O(L^γ), 0<γ<1, with derivatives O(L^(-γk)). Set V_L(t,x)=curl_x[A_{η_L(x)}(t,x)] (total curl), pressure approximation P_{η_L(x)}(t,x). Boundary terms from parameter derivatives are supported in the transition region of volume O(L^(2+γ)), bounded by O(L^(-γ)) in each fixed derivative. This follows by the chain rule: the terms without derivatives of η_L solve the frozen local full NS system, and the difference between total curl and frozen curl always carries ∇η_L. Outside the cube plus transition all fields vanish, since U_0=P_0=A_0=0. Thus the exact projected NS residual of V_L has H^s norm O(L^(1−γ/2))=o(L^(3/2)), and W^{s,p}=o(1) for p>(2+γ)/γ, uniformly in the chosen viscosity interval and each fixed temporal derivative order.

At t=0 the actual compact-data full NS solution has identical initial field V_L(0). Its first two temporal jets differ from V_L by projected residual and differentiated residual plus products from the projected quadratic recurrence. Leray is bounded on Sobolev L² and L^p, 1<p<∞. Induction uses the uniform bounded derivatives of V_L and small W^{s,p} error (choose spatial order high enough for L∞ embedding on the differences); hence jet errors remain o(L^(3/2)) in required H^s, o(1) in W^{s,p}, for the finite derivative order. This includes the nonzero pressure via projection; no local pressure approximation is inserted into the true PDE. Source Poisson equation is actually nonzero on the interior cube wherever the periodic source is nonzero. After division by interior volume, all moment values and their jets converge uniformly to the periodic averaged ones. Normalized products of two L² jets converge by Cauchy and relative o(L^(3/2)) error.

For physical R³ norms W and W_J carry an inverse volume factor, W_s and W_J,s carry inverse volume squared. Therefore use volume·W_J and volume²·W_J,s to transfer strict signs; do not identify their R³ numerical values with the displayed periodic rationals. At each finite sufficiently large L, affine exact ν tuning again exists by positive slope and convergence to positive ν(δ), preserves all other strict signs, and gives exact W_J=0. Lowering its tuned ν slightly and continuity then produce a true local upward crossing for a smooth compact 3D divergence-free R³ datum, with nonconstant full pressure. No explicit radius L or duration is certified, and the construction does not use a fixed-data blowup sequence.

## Scope

This refutes invariant barrier W_J≤0 under the listed positive gradient-channel signs, W>0, W_s>0, n>0, n−νj>0 and S_o<0, including in actual nonconstant-pressure R³ NS histories. It is not a counterexample to finite cumulative W_J on one history and does not settle global regularity. At W_J=0 the physical positive j is retained; no additional usage of J_E/A or reserve ¾D3.
