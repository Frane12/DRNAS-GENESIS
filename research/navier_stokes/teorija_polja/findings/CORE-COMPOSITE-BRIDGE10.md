# CORE-COMPOSITE-BRIDGE10 — high-tail work and quantile mobility barrier
13 Dec 2026. Analytic extension of BRIDGE09. No new DNS; R³ global regularity OPEN.

## Exact high-tail identities
Physical R³ norms, smooth divergence-free unforced NS. E,A,Z,B as BRIDGE09; dα=r|û|²dξ/2; w=r²/(r²+K²), H=∫w dα=h on A>h, L=2∫w(1−w)dα, B_H=∫r²w dα. N=−Leray(u·∇u). W is Fourier multiplier w. P_H=−<ΛWu,(u·∇)u>, pressure cancels. Exact B=B_H+K²h, by r²(1−w)=K²w. Hölder (3,6,2) and homogeneous Sobolev embeddings H^(1/2)→L³, H¹→L⁶ give
|P_H|≤||ΛWu||₃||u||₆||∇u||₂≤C Z sqrt(B_H),
C=2sqrt(2) C_S(1/2) C_S(1), with appropriate vector/tensor constants. Indeed w²≤w. Constants independent of K, ν and u. Therefore P_H−2νB_H≤C²Z²/(8ν) by completing the square; also P_H−2νB_H≤C Z sqrt(B_H)−2νB_H, retaining the actual B_H. A sufficient condition for nonincreasing Q=KE is C Z sqrt(B_H)≤2νB_H+2ν(Z/E)L, not asserted universally.

## New spectral mobility barrier
Let ell=L/(2h)=∫(1−w)dβ, where dβ=w dα/h is a probability measure. Then 0<ell<1, and B_H/(K²h)=∫ w/(1−w)dβ. Jensen for x↦1/x, or Cauchy–Schwarz applied to 1−w, gives
B_H≥K²h(1/ell−1).
Equality iff the radial spectrum weighted by β is supported at one radius (limiting shell case on R³). This directly couples small transition mobility L to strong high-tail dissipation; it does not assert a global lower bound on L.

Set x=sqrt(B_H)/(K sqrt(h)), rho=C Z/(2νK sqrt(h)). Then ell≥1/(1+x²) and exact quantile evolution obeys
(log K)'≤νK² x(rho−x)/ell.
In particular growth of K requires x<rho, and therefore ell>1/(1+rho²). If ell≤1/(1+rho²), K cannot increase (strict decrease for strict inequality). This is an instantaneous conditional sign barrier, with directly measurable variables. For x≥rho it follows directly that P_H−2νB_H≤0.
Uniform upper rate independent of a separate lower bound on L:
((log K)')_+≤νK² max_{0≤x≤rho} x(rho−x)(1+x²)≤νK²(rho²/4+27rho⁴/256).
Last step maximizes x(rho−x) and x³(rho−x) separately; no assumption on cancellation. In physical variables this is C² Z²/(16νh)+27 C⁴ Z⁴/(4096ν³ K² h²). Since Z² or Z⁴/K² is not controlled by the ordinary energy identity alone, this does not close global regularity.

## Optional advector split retaining small high-tail coefficient
v=P_{r≤K}u, z=u−v. A_z≤2h by w≥1/2 for r>K. Hölder (3,3,3) gives |P_H,z|≤C_H sqrt(A_z) sqrt(B B_H), with C_H=2sqrt(2) C_S(1/2)^3. Let b=B_H, use B=b+K²h and sqrt(b(b+K²h))≤b+K²h/2. If C_H sqrt(2h)≤ν/2, then |P_H,z|≤ν b/2+ν K²h/4. The low advector contribution obeys
|P_H,v|≤2||v||∞ sqrt(Z Z_H)≤2 K^(3/2) sqrt(EZ) h^(1/4) b^(1/4)/(sqrt(3)π),
Z_H=∫r w dα, Z_H²≤h b, and ||ΛWu||₂²≤2Z_H. Thus the low contribution is sublinear in b. These inequalities imply a second explicit sufficient absorption condition: if D_low=2K^(3/2)sqrt(EZ)h^(1/4)/(sqrt(3)π), then P_H−2νb≤D_low b^(1/4)−(3ν/2)b+νK²h/4. Whenever b≥K²h and b^(3/4)≥D_low/ν, the same upper bound is at most νb−3νb/2+νb/4=−νb/4<0. Here b>0 because H=h>0. Thus the decrease is strict even when either sufficient input inequality is an equality. Choose h≤ν²/(8C_H²), additionally respecting BRIDGE09 tail threshold if needed. No proof that these conditions hold all along all solutions. The high-tail split is distinct from BRIDGE08's full-critical-work split; do not sum their viscous reserves.

## Exact remaining target
The signed integral of (P_H−2νB_H)/L−2νZ/E must be bounded above along arbitrary prefixes. The new barrier removes the apparent independent small-L singularity from a pointwise upper bound and gives sufficient local signs, but leaves supercritical Z dependence. No numerical experiment or interval certificate in this revision. Existing simulations untouched.


Audit clarification, 13.12.2026.: CORE-AUDIT-BRIDGE11 makes the existing strict margin explicit; the admissible regime is unchanged.

