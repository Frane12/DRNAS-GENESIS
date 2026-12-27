# CORE: actual entropy-divisor return defeats favorable reweighted X_e drift on one true fixed-data interval

**DOKAZANO, genuine finite smooth ℝ³ NS witness:** with fixed positive viscosity, fixed density regularizer on each chosen history, and χ>1, there is a nonzero actual time interval where the entropy-normalized X_e **decreases**, while original X **increases** and both are positive. The ratio derivative λ_s<0 exactly supplies the adverse return; original activated quadratic is recharged while its comparable entropy-normalized counterpart decreases. This is an actual full NS history with pressure retained after whole-space localization, not a scalar invented trajectory. No claim ratio return diverges cumulatively for one fixed datum or global regularity; no new J_E/A,¾D3.

Use exact entropy normalization from fc26cddc33574c99fde4bd199417fcf52f52d737 and independent audit in main3a594504...:
```
ρ=|ω|²/Z, b=log(1+ρ/ε), B=∫ρb,
C0=∫[ρ−ε b], B_e=B−C0=∫[(ρ+ε)b−ρ],
λ=B/B_e∈[1,2], X=K/(νcB), X_e=λ X=K/(νc B_e),
K=C_p+ν(mB+D_b+I/2), c=Z/U, ds=2νc dt,
X_s=(X_e)_s/λ−(λ_s/λ)X.
```
All derivatives actual; λ bounded in value only. Do not spend X_e square as second physical reserve.

## 1. Exact periodic shear preparation and exact density distribution

On normalized torus use actual steady-shear 2D3C Euler
```
u(x,y,z,t)=(sin y,0,sin(x−t sin y)).
```
Full mean-zero actual Euler, horizontal pressure zero for this special geometry, divergence free. Under volume-preserving phase coordinates X0=cos²(x−t sin y), Y0=cos²y, independent identically distributed (cos² of uniform angle) with moments 1/2,3/8,5/16. Exact U=1, Z=1+t²/4, P=t/4, c=Z, raw normalized vorticity density
```
ρ(t)=(X0+Y0+t² X0Y0)/(1+t²/4)
    =(1−τ)(X0+Y0)+4τ X0Y0,
τ=t²/(4+t²)∈[0,1).
```
This represents the actual spatial distribution at each t via incompressible phase map, not replacing material dynamics. 0≤ρ≤4, |∂_τ ρ|≤4, ∫ρ=1. Exact polynomial moments, using independence:
```
M2(τ)=∫ρ²=(10+4τ+4τ²)/8,
M3(τ)=∫ρ³=(14+15τ+18τ²+3τ³)/8,
M3′M2−M3 M2′=(94+248τ+102τ²+24τ³+12τ⁴)/64>0
```
where primes in this display mean τ derivative. Thus M3/M2 strictly increasing. All coefficients exact rational; no fit or numerical search.

## 2. Strict actual entropy ratio decreases, with fixed large finite ε

Choose fixed periodic ε=10^8 (not changing within path), a=1/ε=10^-8. Uniform Taylor over 0≤ρ≤4, |ρ_τ|≤4:
```
B=a M2−a² M3/2+R_B,
B_e=a M2/2−a² M3/6+R_e.
```
For first line expand log(1+aρ) (alternating remainder ≤(aρ)^3/3 and derivative remainder ≤ a³ρ²|ρ_τ| from 1/(1+aρ)); second line use B_e density primitive (int_0^ρ log(1+a s)ds). Safe explicit bounds on τ∈[0,1]:
```
|R_B|≤100a³, |R_B′|≤400a³,
|2R_e|≤50a³, |2R_e′|≤200a³.
```
For example |R_B|≤4^4 a³/3<100a³, derivative remainder ≤4·4^3a³/3+4·4²·4a³<400a³. For primitive second line |2R_e|≤2·4^4 a³/12<50a³; |2R_e′|≤2·4·4³a³/3<200a³. Derivatives under finite periodic integral legitimate. Define P0=B/a, Q0=2 B_e/a (symbols local to this ratio calculation, not fluid stretching P). Then
```
P0=M2−a M3/2+O(100 a²), Q0=M2−a M3/3+O(50 a²),
P0′=M2′−a M3′/2+O(400 a²), Q0′=M2′−a M3′/3+O(200 a²).
```
λ=2P0/Q0 and its derivative sign that of P0′Q0−P0 Q0′. Exact first coefficient
```
P0′Q0−P0Q0′=−a(M3′M2−M3 M2′)/6+O(10^5 a²).
```
This safe error bound follows direct multiplication of above remainders for a≤1/8 and uniform M2<3, M2′≤2, M3<7, M3′≤8; each cross product bounded by product of displayed constants, terms a^4≤a²/64. With a=10^-8, remainder≤10^-3 a whereas leading magnitude≥94a/(64·6)>0.24 a. So λ_τ<0 strictly everywhere, hence λ_t<0 for every t>0. Also B_{e,τ}/a=M2′/2−a M3′/6+O(100a²)>0 since M2′≥1/2. All strict signs for fixed finite ε, not asymptotic assumption without chosen constant.

## 3. Actual original/reweighted opposite drift on finite interval

At inviscid preparatory field use scaled diagnostic limits, not define actual positive-viscosity X at ν=0. Euler material ρ_t+u·∇ρ=2(j−kρ), k=p=P/Z. Primitive derivative d[(ρ+ε)b−ρ]/dρ=b gives exact B_{e,E}'=2 C_{p,E}, with actual global incompressible transport integrated out. Thus scaled small-ν limits
```
x_e(t)=lim ν X_e=C_{p,E}/(c_E B_{e,E})
       = B_{e,E}'/(2c_E B_{e,E}),
x(t)=lim ν X=C_{p,E}/(c_E B_E)=x_e/λ.
```
For t>0, B_{e,E}'>0 from τ_t>0 and strict B_{e,τ}>0 above, so x_e>0. At t=0 x_e=0 (τ_t=0); as t→∞ x_e→0 because τ_t=O(t^-3), c_E~t², and B_e(τ),B_{e,τ}(τ) bounded with B_e positive on compact closed τ∈[0,1]. This t→∞ property is used **only to locate a finite maximum of this explicit smooth Euler reference**, not to assume hypothetical NS regularity past finite T*. The function x_e(t) is real analytic (integral of analytic rational/log density with fixed regularizer and bounded support on torus, derivatives locally uniform), nonconstant, positive for t>0. Hence has a strict positive interior maximum at some finite t_*>0; maximum points isolated locally by analyticity. There x_e′=0 and
```
x′=(x_e′−(λ′/λ)x_e)/λ>0
```
since λ′<0 and x_e>0. By analyticity x_e′<0 immediately right of chosen strict local max, and x′ remains positive by continuity. Select nonzero compact subinterval [a,b] strictly inside this right neighborhood, all strict signs separated from zero:
```
x_e>0, x>0, λ_t<0, x_e′<0, x′>0, P_E=t/4>0.
```
No need exact decimal t_* or universal reversal; existence is rigorous from explicit formulas and analytic nonconstant strict extremum.

Now fix actual periodic initial datum as original shear at t=0 (or its finite snapshot before a; no restart later). Actual positive-viscosity NS issued from that datum converges on finite [0,b] to exact Euler reference as ν→0+ by smooth finite-time stability (special 2D3C exact horizontal heat shear and passive advection-diffusion, or perturbative smooth stability). At fixed prepared smooth field, (
u X=K/(cB)), (
u X_e=K/(cB_e)), and their t derivatives converge uniformly to x,x_e and derivatives (actual K′ full signed pressure/viscosity law, B′/B_e′ exact density equations). No uncontrolled future derivatives; ν terms vanish in limit at fixed finite reference derivatives. Choose one sufficiently small **fixed positive ν**. Actual χ>1 on [a,b], X>0,X_e>0, λ_t<0, X_{e,t}<0, X_t>0, genuine local opposed drift; signs unchanged by positive time change s. Exact original return identity forces
```
−(λ_s/λ)X > |(X_e)_s|/λ
```
on this actual interval. This is a true positive return dominating negative reweighted drift, not an absolute error estimate or spending an additional quadratic reserve.

For activated quadratic stores Q=ξX²/2, Q_e=ξX_e²/2=λ²Q, ξ→1 and ξ_t=Oν uniformly (P_E>0 fixed compact interval, χ~1/ν, χ_t=O1/ν), so scaled actual derivatives ν²Q_t→x x′>0 and ν²Q_{e,t}→x_e x_e′<0 uniformly. Same true interval has original activated quadratic increasing while entropy-normalized activated quadratic decreases. Exact relation
```
Q_s=(Q_e)_s/λ²−2(λ_s/λ)Q
```
shows adverse return pays that regeneration as well, even with full activation derivative retained. No claim ξ_s itself has favorable sign.

## 4. Genuine finite-energy whole-space transfer, pressure retained

Use independently audited long finite-time modulation/stability transfer in 2110e20c..., 69d00..., on this fixed finite Euler reference [0,b]. Choose finite large cube L, cut off periodic vector potential with slow taper via amplitude/time modulated divergence-free approximate trajectory, actual unforced whole-space NS with sufficiently small fixed positive ν. Residual small Hölder after Leray low log bound, true pressure gradient Lipschitz and transport-diffusion Hölder bootstrap ensure full actual finite lifespan, L²/high moment stability and actual Poisson Hess convergence. Exact pressure on finite R³ solution is not necessarily zero; no negative/positive sign imposed, all full pressure terms used in K′ derivative transfer.

Set ε_L=10^8/V_L fixed on chosen actual whole-space history (volume V_L=L³). True scaled density denominator Z_L ε_L→Z_per·10^8, so b,B,B_e,λ and their derivatives converge to prepared periodic values; B_e density integrable even outside support via primitive ≤B≤ρb, compare using actual normalized L²/high moments. Derivatives B′/B_e′ from material density equations and viscosity gradients, K′ from full signed law incl actual pressure Hess; all compare uniformly on selected finite interval with fixed positive denominators of reference, no terminal B lower assumption. Thus select finite actual datum and fixed positive ν preserving strict opposite X/X_e and Q/Q_e drift on same [a,b], deep active. This is real full-space pressure and viscosity, not only a periodic countertest or prescribed scalar.

## 5. Scope

This proves bounded comparable entropy ratio does **not** make original return dispensable, even on an actual positive active history where the reweighted derivative itself is favorable. The exact negative X_e² cannot be substituted as independent spendable physical square for −ξX² without the signed λ_s return. The witness is one finite genuine interval of replenishment (not claim infinitely many independent ratio cycles, nor uniform cumulative drift price). Actual λ_t<0 throughout the explicit reference is a feature of that chosen preparation, not imposed universal monotonicity. Data-dependent constants can absorb a finite interval, no contradiction to C(u0,ν,T). Future simultaneous actual pressure/gradient/covariance and ratio return across arbitrary fixed-datum renewals remains open. J_E/A,¾D3 untouched. GLOBAL REGULARITY — OPEN.
