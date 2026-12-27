# CORE explicit finite-time cumulative signed bound in exact periodic 2D3C pump class

**DOKAZANO, restricted fixed periodic datum with positive viscosity only.** This strengthens 6ada1b820aa0ccdcb31cae00b62f9e05233a64ad by explicit data-dependent bounds on original signed I_b, shifted augmented net and full signed augmented RHS, including actual entropy-divisor return. No claim for localized whole-space later evolution or general R³ NS; no positive minimum frequency used there. This is finite-time exhaustion of the actual decaying horizontal pump, not assuming eventual regularity of arbitrary fluids or taking t→∞ before a hypothetical finite T*. No new J_E/A,¾D3.

Use normalized (2π)^3 torus, mean-zero full 2D3C u=(v(x,y,t),w(x,y,t)), horizontal eigenfunction initial v0=(ψ_y,−ψ_x) with −Δψ=5ψ and nonzero horizontal data. Exact unforced NS:
```
v(t)=e^(−5νt)v0, p_pressure(t)=e^(−10νt)p0,
w_t+v·∇w=νΔw.
```
This is true coupled special class (horizontal unaffected by vertical due ∂z=0), smooth global periodic via linear parabolic vertical scalar. Define actual original U,Z,A,P,Y,c,k,χ,ξ,s,B,B_e,λ,X,X_e,z,Splus as prior, threshold1, fixed ε>0. All precise original signed identities unchanged.

## 1. Explicit finite activation cutoff and lower denominators on its actual time range

Let L0=||∇v0||op,∞, L(t)=L0 e^(−5νt), J=L0/(5ν) finite. Exact full stretching P=−∫∇w·(∇v)^T∇w, thus |P|≤L(t)M(t)≤L(t) Z(t). Torus A≥Z by nonzero integer vorticity modes. Define
```
T_stop=(5ν)^−1 log_+(L0/ν).
```
For t≥T_stop, P≤νZ≤νA ⇒ Y≤0, χ≤0, ξ=0 permanently. This is actual finite pump exhaustion; physical state and pressure continue, selector turns off, no reset. All original activated source I_b,s and Splus vanish derivative thereafter, accumulated I_b constant (including contact at cutoff via locally AC positive parts). No global regularity assumption beyond known exact special class.

On [0,T_stop], original U≤U0, Z≤Z0 exp(2J) from Z′=2(P−νA)≤2L Z. Horizontal subset gives
```
U_min=U_h0 exp(−10νT_stop)>0,
Z_min=Z_h0 exp(−10νT_stop)>0,
c_min=Z_min/U0>0,
s_max=log(U0/U_min).
```
Here U_h0=||v0||²,Z_h0=||curl v0||², legitimate positive initial data of this class. These lower bounds **only on finite T_stop**, not presumed positive terminal U of general fluids. On active χ>1,
```
χ≤χ_max=U0 L0/(ν Z_min)
```
by Y≤P≤L0 Z. Define χ_max^+=max(1,χ_max) for G evaluated at threshold.

## 2. Actual passive high moments on finite range, no future norm assumption

Let g=∇w,H=∇²w, M0=||g(0)||₂², G0∞=||g(0)||∞, H0₂=||H(0)||₂, H_v0=||∇²v0||F,∞. Differentiated passive equation yields material heat inequality for |g|² with source −2g·(∇v)^Tg≤2L|g|², hence maximum principle/energy
```
||g(t)||∞≤G0∞ exp(J), ||g(t)||₂≤sqrt(M0) exp(J).
```
Hessian equation includes exactly two gradient transport commutators and ((∇²v)g); norm energy gives
```
(d/dt)||H||₂≤2L(t)||H||₂+H_v0 e^(−5νt)||g||₂
```
(in regularized norm at zero, no division by zero). Thus conservative explicit upper
```
H_max=exp(2J)[H0₂+H_v0 sqrt(M0) exp(J)/(5ν)].
```
Actual A=||∇ω||²=horizontal derivative norm²+||H||₂² due ω_h=J_rot g (rotation), so
```
A_max=A_h0+H_max², m_max=A_max/Z_min,
ρ_max=(G0∞² exp(2J)+||ω_z0||∞²)/Z_min,
b_max=log(1+ρ_max/ε).
```
No derivative control of arbitrary future singular fluid used; exact linear passive scalar estimate.

On normalized torus volume 1, Jensen for convex ρ log(1+ρ/ε), ∫ρ=1:
```
B≥B_min=log(1+1/ε)>0, B_e≥B/2.
```
This floor is explicitly periodic, not a whole-space statement. Exact Fisher I=∫|∇ρ|²/(ρ+ε)≤4A/Z=4m using |ω·∇ω|²≤|ω|²|∇ω|², and D_b≤b_max m. Full actual stretching cancellation gives |j|≤Lρ, |p|≤L, so |C_p|/B≤2L0. Since K=C_p+ν(mB+D_b+I/2),
```
|X|≤X_max=[2L0+ν m_max(1+(b_max+2)/B_min)]/(ν c_min).
```
Actual Π_b/B pressure contraction quotient is bounded by ||Hess p_pressure||op,∞≤H_p0, where H_p0=||Hess p0||op,∞ finite; therefore
```
|z|≤z_max=H_p0/(2ν² c_min²).
```
All constants are explicit from fixed initial fields, ν,ε; can be huge, no uniform energy-only assertion.

## 3. Actual B motion and λ return explicit finite bound

Use true density equation ((D_t−νΔ)ρ=2g_ρ), (g_ρ=j−νd−kρ), (d=|∇ω|²/Z). Then
```
∫|g_ρ|≤L0+ν m_max+|k|≤2(L0+νm_max)
```
by |k|=|P−νA|/Z≤L0+νm_max. For f=b+ρ/(ρ+ε), |f|≤b_max+1, 0≤f′=1/(ρ+ε)+ε/(ρ+ε)^2≤2/(ρ+ε). Exact signed full derivatives (global incompressibility and integration by parts):
```
B′=2∫ f g_ρ−ν∫ f′|∇ρ|²,
B_e′=2∫ b g_ρ−ν∫ |∇ρ|²/(ρ+ε).
```
Therefore finite estimates on chosen interval
```
B1=4(b_max+1)(L0+νm_max)+8ν m_max ≥ |B′|,
Be1=4 b_max(L0+νm_max)+4νm_max ≥ |B_e′|,
C_B=B1/(2ν c_min B_min) ≥ |(log B)_s|,
C_λ=(B1+2Be1)/(2ν c_min B_min) ≥ |λ_s/λ|.
```
In particular actual activated return in original X law, on all active portions before T_stop (including arbitrary returns),
```
∫ ξ |(λ_s/λ)X| ds≤C_λ X_max s_max,
∫ ξ |(λ_s/λ)X²| ds≤C_λ X_max² s_max.
```
Absolute estimates here are just upper bounds in true restricted history with actual fixed pump, not new dissipation or general λ bounded-value⇒variation claim. All inactive portions multiplied ξ=0. Entire actual activated storage derivatives retain exact λ_s term; our earlier counterexample 9a081da... shows sign may be genuinely adverse.

## 4. Explicit original signed cumulative I_b and augmented RHS, one fixed periodic history

Original exact I_b=G(χ(s))−G(χ0)+∫(χ−1)_+ds, G=χ−1−logχ for χ>1 else0. With above finite active clock and χ:
```
I_b(t)≤I_max=G(χ_max^+)+(χ_max^+−1) s_max
```
for every t (after T_stop I_b constant), no assumed finite activation count or monotonic threshold. Original shifted Splus=ξ[(X+5)²/10+z_+/5]≥0 with uniform
```
S_max=(X_max+5)²/10+z_max/5.
```
Thus original actual full signed augmented **net** ∫(R_aug−D_aug)=I_b+Splus−Splus(0)≤I_max+S_max, and record-targeted A_rec≤same (subtract O≥0 exactly, not extra budget). This is explicit data-dependent bound for selected special class.

Also original full signed RHS itself finite:
```
D_aug=ξ[(2+3χ)/5−1] z_+
      +ξ(1+X/5) z_-
      +ξ[1+(1+χ+(logB)_s)/5] X².
```
On active before T_stop, absolute magnitude bounded by
```
D_max=[1+(2+3χ_max^+)/5] z_max
      +(1+X_max/5) z_max
      +[1+(1+χ_max^++C_B)/5] X_max².
```
All pressure/nonpressure/K/F1/threshold terms remain exactly in actual signed R_aug, no dropping adverse sector. Since D_aug zero off ξ, and exact ((I_b+Splus)_s+D_aug=R_aug),
```
∫_0^s R_aug dσ ≤ I_max+S_max+D_max s_max
```
for any physical time in this special fixed periodic history, including after finite pump exhaustion. No fake positive variation counted as energy. If T_stop=0, no active source at all, formulas harmless (zero clock).

This demonstrates the concrete missing physical ingredient for general attempt: here actual finite strain action and finite pump exhaustion give all needed true denominator/gradient and λ-return control **before** any putative singular time, because horizontal mode physically decays and is not replenished in this decoupled geometry. Generic full R³ NS has no fixed horizontal pump, no periodic minimum wave number, no periodic entropy floor, and can refill strain via actual nonlinear dynamics; none of these restricted estimates transfers to general same-fluid arbitrary finite T*. Our finite genuine R³ localizations of periodic reference do not assert this eventual pump law in their subsequent full 3D evolution. No new J_E/A or ¾D3 spent; GLOBAL REGULARITY — OPEN.
