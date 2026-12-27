# CORE: actual active full NS finite-energy field outside the joint Hess selector with positive complete K′

**DOKAZANO, genuine smooth finite-energy R³ nonzero initial time interval**: there exist unforced 3D Navier–Stokes trajectories with fixed positive ν, χ>1 and growing true global enstrophy record, where the recent joint Hess favorable selector fails on an open physical patch, while the actual fully normalized signed K′ is positive. This is not a proof of divergent same-datum regeneration, not a proof of positive pointwise full viscous block, and not a counterexample to a data-dependent cumulative bound. No new J_E/A, no new 3/4 D3 debit.

## 1. Exact periodic unforced Euler seed used only for constructing initial data

On normalized (2π)^3 periodic measure consider
```
u(x,y,z,t)=(sin y,0,sin(x−t sin y)).
```
This is an exact smooth Euler solution: horizontal shear stays fixed and material derivative of the third component vanishes. It is divergence-free, periodic mean zero, pressure may be chosen zero, since tr((∇u)^2)=0. All three vector components/evolution understood in full 3D; special 2D3C seed, not a universal model. Set X=cos²(x−t sin y), Y0=cos² y. Under volume-preserving change (x,y)→(x−t sin y,y), X,Y0 are independent identically distributed variables with E X=E Y0=1/2. Then
```
ω=(−t cos y cos(x−t sin y),−cos(x−t sin y),−cos y)
R=|ω|²=X+Y0+t² XY0
Z=∫R=1+t²/4, P=Z'/2=t/4
U=∫|u|²=1.
```
Use source convention Z=||ω||², actual material derivative of ρ=R/Z, fixed ε=1/16. At t=0, ρ_t(material)=0 and
```
ρ_tt(material at 0)=2 X Y0−(X+Y0)/2.
```
For the covariance/Fisher definitions in c503d7192a04246c8dbb1643ea4e167241828971, at ν=0 one has g=(ω·Sω/Z)−(P/Z)ρ=ρ_t(material)/2, and K=J=C=∫b g with b=log(1+ρ/ε). Therefore
```
K′(0)=C′(0)= E[b(X+Y0)(2 X Y0−(X+Y0)/2)]/2>0.
```
Strict sign proof, no quadrature: for bounded increasing f(s)=log(1+s/ε), size-biased X* has law dμ*=2X dμ. It strictly first-order stochastically dominates X on (0,1), since Cov(X,1_{X>a})>0 for all 0<a<1. Hence E f(X*+Y0*)>E f(X*+Y0). Independence and symmetry give E[2XY0 f(X+Y0)]=E f(X*+Y0*)/2 and E[(X+Y0) f(X+Y0)/2]=E f(X*+Y0)/2. This proves strict positivity. This derivative includes density normalization and centering, not just an isolated positive term.

Fix a sufficiently small positive snapshot t=σ of this explicit Euler flow. By continuity K′ at ν=0 remains strictly positive and P=σ/4>0. Now use that snapshot only as initial data for unforced NS with sufficiently small **fixed positive ν**. The initial NS derivative from full equations and K identity is continuous in ν at zero for this fixed smooth snapshot; all viscous pieces are actual. Thus K′ remains positive, Y=P−νA>0, and χ=UY/(νZ²)>1 by reducing ν if necessary. Any bounded finite initial activation threshold can similarly be exceeded. This is a true positive-viscosity local NS solution, not prescribing the Euler history as viscous history or adding forcing.

## 2. Exact failure of the joint Hess sufficient selector

At t=0 Euler snapshot, take y=0, cos²x=3/4. The vorticity gradient is rank one (only x derivative nonzero), w=ω/√Z, d=|∇w|²>0, r=ρ+ε, v=log r. The dimensionless s=r|∇v|²/d satisfies
```
s=4 X/(1+X+ε)=48/29.
```
Let Kmat=(∇wᵀ∇w)/d=eeᵀ, e the nonzero gradient direction. The right-hand side of joint selector in c503, divided by d²/r, is
```
(1−reserve_sigma)|2Kmat−s eeᵀ|²+2−2s
=(1−reserve_sigma)(10/29)²−38/29
≤−1002/841<0.
```
The left side Σ f_ij·M^-1 f_ij is nonnegative wherever the selector is defined. Thus this sufficient selector fails for every allowed τ,σ reserve fraction, independently of β=b+B. The same negative RHS also applies to the recent bridge using local b instead of β, since local b>0 here. Strict inequalities persist at small positive snapshot σ and in an open spatial neighborhood. By choosing the fixed positive ν as above and using the actual local smooth NS solution, these coexist with positive complete K′ and actual enstrophy growth on a nonzero initial time interval.

This proves failure of a sufficient selector, not positivity of the original full viscous block at that point. The exact negative completed square can still win; no such sign inferred.

## 3. Rigorous localization to genuine finite-energy R³

For fixed σ and ν as chosen above, let \u_per be the smooth periodic snapshot with zero mean. It has a smooth bounded periodic vector potential a_per with curl a_per=u_per (Fourier a_hat=i k×u_hat/|k|² on nonzero modes), with bounded derivatives of every fixed order. Let Q_L=[-L/2,L/2]^3, V_L=L³. Choose cutoff c_L=1 on Q_L, supported on expanded cube with transition width sqrt(L), with derivatives of order j bounded by constants O(L^{-j/2}). Set
```
u_L=curl(c_L a_per).
```
This is real smooth compactly supported solenoidal full R³ initial data, equal exactly to periodic field in Q_L. Every fixed-order derivative has uniform bounds, exterior transition volume O(L^{5/2})=o(V_L). All local polynomial integrals divided by V_L converge to periodic means by the cube averaging theorem or elementary partition into full period boxes plus boundary o(V_L). In particular U_L/V_L→U_per, Z_L/V_L→Z_per>0, A_L/V_L→A_per, P_L/V_L→P_per, Y_L/V_L→Y_per>0, so χ_L=U_LY_L/(ν Z_L²)→χ_per>1.

Use fixed (for each selected L, throughout its local time history) density regularizer ε_L=(1/16)/V_L. Thus V_L ρ_L=V_L|ω_L|²/Z_L→ρ_per in the plateau, and
```
b_L=log(1+ρ_L/ε_L)→b_per,
B_L=∫ρ_L b_L→B_per.
```
Global b_L uniformly bounded because V_L/Z_L uniformly bounded and derivatives of u_L bounded. Similarly V_L g_L,V_L h_L,V_L d_L,V_L r_L converge to their periodic counterparts throughout plateau (and uniformly remain bounded in transition). The centered expressions use B_L and actual Z_L, not periodic Z artificially inserted. The scalar denominators V_L r_L≥1/16 uniformly; factors w_L,∇w_L,H_L scale V_L^{-1/2}, v_L derivatives remain bounded, and all normalized K′ integrands away from pressure have magnitude O(1/V_L) on support and converge after multiplying by V_L. Their transition integrals vanish. For actual angular/gradient blocks at the selected point s_L converges to s_per, and the negative RHS margin of the normalized selector remains strict. Outside support b_L=0, v_L is constant, and derivative/storage contributions vanish even though W_L=−B_L there.

Pressure cannot simply be replaced by zero. The actual R³ pressure solves −Δp_L=tr((∇u_L)^2). The RHS is exactly zero in Q_L, as it is for the seed, and outside support, uniformly bounded in transition. Consequently its L² norm is O(L^{5/4})=o(V_L^{1/2}). By Fourier L² contraction of the Hessian inverse-Laplacian tensor symbol (squared sum of k_i²k_j²/|k|⁴=1), ||Hess p_L||₂=o(V_L^{1/2}). In the K′ full identity the pressure divergence term is ω·div(∇p⊗ω)=ω·Hess p ω since div ω=0. Its normalized centered integral is bounded by
```
Z_L^{-1} ||W_L |ω_L|²||₂ ||Hess p_L||₂ = o(1),
```
as first L² factor O(V_L^{1/2}) and Z_L~V_L. All viscous commutator pieces have bounded local derivatives and follow normalized cube averaging. Thus K′_L(0)→actual periodic NS instantaneous K′>0, including full R³ pressure, viscosity, orientation and all normalization changes. This is convergence of actual PDE initial derivatives, not a claim that localized fields follow periodic PDE globally. Choose any finite sufficiently large L, fix its true initial field and regularizer ε_L, and invoke smooth local NS existence. Strict χ_L>1, Z′_L>0, K′_L>0 and selector failure on the patch persist by smoothness and pressure continuity over some positive time window. Since Z′>0 starting at t=0, these are actual rising global records on that interval.

Each L is a different potential field; one finite L suffices for the claimed existence. No extrapolation to infinite regenerative events of one fixed field. At finite L the genuine cutoff field is fully 3D, not a periodic column or infinite energy shear.

## 4. Independent algebra audit of new I_b + (μ/B)K bridge

Distinguish density b from threshold b_th(s). ξ=(χ−b_th)_+/χ on χ>0 (else zero for positive threshold), μ=ξU/(νZ), a=μ/B, k=Y/Z. Exact χ=UY/(νZ²), Y′/Z=∫T and Z′/Z=2k imply
```
I_b′=(χ−b_th)_+(Y′/Y−4k)=μ(∫T−4k²)
```
on active set; off it original expression is zero, no division by Y required. Substitute existing K′ from c503. Gauge aB=μ gives exact cancellations: ∇ω:∇q coefficient −4νμ+4νaB=0; q² and pressure coefficient μ+aW=ab; deformation coefficient 2νμ−2νa(b+B)=−2νab; physical high Hess coefficient 2ν²μ−2ν²a(b+B)=−2ν²ab. These are algebraic signed cancellations, not new independent dissipative budget.

Product derivative of I_b+aK retains a′ K exactly. With threshold locally AC and positive, on any compact smooth nonzero history B>0, ξ and a are AC (threshold crossing derivative zero on equality set a.e.; no singular jump), and
```
a′=U/(ν Z B) [ξ′−ξ(2ν Z/U+2k+B′/B)]
ξ′=1_{χ>b_th}(b_th χ′/χ²−b_th′/χ).
```
ξ′ formula on active only, so no division by small χ off threshold. No division by ξ near entry/exit. On R³ no proven uniform positive B floor as density disperses. New b local may vanish at ρ=0, so β=b+B selector cannot be imported automatically. At chosen actual patch b>0 and strict negative selector RHS remains, but full I_b′+aK′ includes other signed sources and a′K. Positive complete K′ does not prove a weighted bridge failure or a necessary divergent cumulative source. A valid original cumulative bound could still hold. **GLOBAL REGULARITY — OPEN**, adverse complement must retain dynamic compensation, not assume selector universal.
