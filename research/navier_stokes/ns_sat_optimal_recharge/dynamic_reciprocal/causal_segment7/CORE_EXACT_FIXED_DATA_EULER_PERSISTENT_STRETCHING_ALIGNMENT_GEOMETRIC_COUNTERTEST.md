# CORE exact fixed-data global smooth Euler countertest: persistent real stretching, increasing alignment, positive raw covariance

**DOKAZANO, one fixed initial smooth periodic Euler datum, all finite t≥0:** real unforced 2D3C Euler can sustain strictly positive raw enstrophy production P and strictly positive raw signed K=C_p for every t>0, with actual stretching covariance becoming more aligned rather than forced misaligned. Actual q² production never decays. Normalized critical diagnostics nevertheless fall later, and solution remains smooth at every finite time. This defeats any universal inviscid local forced reversal/geometry-only brake hypothesis, not a finite-time singularity or a counterexample to Navier–Stokes global regularity. At each prescribed finite horizon the same periodic initial datum with sufficiently small actual positive ν gives true NS approximation/sign persistence; genuine finite-energy smooth R³ Euler/NS finite-time transfers also possible with parameter-dependent localized data. No fixed infinite R³ history claimed. No convenience division by ν at Euler, no new J_E/A,¾D3.

## 1. Exact full unforced periodic Euler solution

Normalize torus mean. One fixed initial field (u_0=(sin y,0,sin x)). Exact full Euler
```
u(x,y,z,t)=(sin y,0,sin(x−t sin y)).
```
Divergence-free, pressure constant zero (horizontal steady shear, full material velocity derivative zero). Special 2D3C geometry in full 3D equations, not asserted generic or genuinely z-dependent 3D. Smooth at each finite t, all derivatives explicit, one history no reset. Set Xphase=x−t sin y, Cx=cos Xphase, Cy=cos y, independent uniform phases (incompressible phase change). Actual material derivatives D_t Xphase=0,D_t y=0. Full vorticity and stretching:
```
ω=(−t Cy Cx,−Cx,−Cy),
q=Sω=(ω·∇)u=(−Cy Cx,0,0),
D_t ω=q, D_t q=0.
```
Thus the full material stretching vector is constant on each trajectory; no hidden pressure forcing. Actual raw U,Z,P,Q:
```
U=∫|u|²=1,
Z=∫|ω|²=1+t²/4,
P=∫ω·q=t/4,
Q=∫|q|²=1/4.
```
P strictly positive for every t>0 and increasing, Z′=2P, Q persistent. Kinematic gradient formation does not force raw stretching to vanish. Actual palinstrophy A from full Hessian of passive w and horizontal vorticity:
```
w_xx=−sin Xphase, w_xy=t Cy sin Xphase,
w_yy=t sin y Cx−t² Cy² sin Xphase,
A=∫|∇ω|²=1+3t²/4+3t⁴/16.
```
All terms exact by sine/cosine averaging, cross sin Xphase cos Xphase zero. Real gradient production grows even inviscid, not itself dissipative.

Raw centered stretching variance (no ν normalization)
```
p=P/Z=t/(4+t²),
V_S=∫|q−pω|²=Q−P²/Z=1/(4+t²),
corr=P/(sqrt(Q Z))=t/sqrt(4+t²).
```
Hence actual normalized correlation approaches maximal positive alignment 1 as t grows, not inevitable alignment loss. V_S decreases and ∫_0∞ V_S dt=π/4 finite, while ∫_0^T P dt=T²/8→∞ and ∫_0^T Q dt=T/4→∞ as T→∞. This is one actual fixed smooth Euler trajectory, not different initial scales treated as one. Finite variance integral alone cannot force finite raw total enstrophy production over arbitrarily long inviscid time. This is t→∞ behavior of explicit globally smooth Euler, NOT a proof of finite-time singularity or argument assuming existence past unknown T*. On any preassigned finite T all statements are exact without using future regularity.

## 2. Positive actual raw log covariance K for every t>0 and any fixed ε>0

Use fixed original density regularizer ε>0 (arbitrary, not enlarged for this proof). Let X=cos² Xphase, Y=cos² y independent with mean1/2, and τ=t²/(4+t²). Then actual normalized density
```
ρ=(1−τ)(X+Y)+4τ XY = r0+τ D,
r0=X+Y, D=4XY−X−Y, ∫D=0.
```
Define actual entropy primitive
```
B_e(τ)=∫[(ρ+ε) log(1+ρ/ε)−ρ],
b=log(1+ρ/ε), B=∫ρ b.
```
Exact derivatives in τ:
```
(B_e)_τ=∫b D,
(B_e)_ττ=∫ D²/(ρ+ε)>0
```
(strict since D not zero a.e.). At τ=0 let f(X+Y)=log(1+(X+Y)/ε), strictly increasing. Size-biased X*, independent Y*, have law dμ*=2X dμ, strictly stochastically dominate original X,Y. Exact
```
E[4XY f(X+Y)]=E[f(X*+Y*)],
E[(X+Y) f(X+Y)]=E[f(X*+Y)].
```
Hence (B_e)_τ(0)>0 by strict stochastic dominance (conditional on X*, Y* vs Y), and strict convexity gives (B_e)_τ>0 all τ∈[0,1]. This extends earlier large-ε ratio proof 9a081da... and early local size-biased proof to **any fixed ε and whole explicit history**.

Actual Euler density material law D_tρ=2(j−pρ), j=ω·q/Z. Global incompressible integration of B_e primitive derivative b gives exact
```
(B_e)_t=2 C_p,  C_p=∫b(j−pρ).
```
At ν=0 raw K=C_p (all ν Fisher/gradient terms vanish in the original definition, not dividing by ν). Since τ′=8t/(4+t²)^2>0,
```
K=C_p=(τ′/2)(B_e)_τ>0 every t>0.
```
B_e,τ bounded above/below by positive finite constants on τ∈[0,1] for each fixed ε; hence K~t^-3 at late t, positive but decays due normalization/phase-density saturation. In fact exact ∫_0∞ K dt=[B_e(1)−B_e(0)]/2 finite. This is a true physical distinction: normalized centered log storage saturates while raw stretching P grows, not forced physical stoppage. Raw (int P), q² and A must not be identified with (int K).

## 3. Critical diagnostics can decline while actual raw production grows

With raw Y=P at inviscid Euler and no ν-scaled χ,/s factors, exact
```
H=Y/(2Z²)= t/[8(1+t²/4)^2]>0,
J_+'=Y_+²/Z³=t²/[16(1+t²/4)^3]>0,
α_eff=(d log P)/(d log Z)=1/2+2/t²  (t>0).
```
H reaches max at t=2/√3 then falls while P continues increasing; J_+' reaches max at t=√2 then falls, α_eff<3/2 for t>√2; ∫_0∞ J_+' dt=π/32 exactly (substitute t=2x, standard beta integral). So positive raw stretching, growing true gradients and strengthening alignment coexist with falling normalized critical readouts, without finite-time singularity. This is an exact falsification of interpreting every normalized decrease as raw nonlinear production stopping. No viscous energy reserve is spent in Euler; inviscid formulas not imported as a proof for ν>0.

## 4. Positive-viscosity finite continuation, actual finite-energy R³ transfer scope

For this **same fixed periodic initial datum**, actual positive-ν 2D3C NS has horizontal v=e^-νt sin y and vertical solves actual advection-diffusion, smooth via explicit linear subsystem. On each preassigned finite [0,T], actual NS converges in smooth norms to explicit Euler as ν→0+ by finite-time difference stability, no assuming Euler path is viscous. Thus for any [a,T], a>0, strict positive raw P_E,K_E with positive minima persist for sufficiently small fixed ν; same initial periodic field for all comparison ν, not retuning after evolution. If desired require actual Y=P−νA>0 by choosing ν sufficiently small relative finite A and P margin. No uniform sign all future fixed ν claimed; exact horizontal pump e^-νt decays, earlier restricted finite pump cutoff argument (eigenvalue1 version) gives eventual ξ off for periodic positive ν. Actual finite-time smooth comparison does not imply singularity or universal delayed brake.

For genuinely finite-energy compact smooth ℝ³ initial data, apply already independently audited modulation transfer 2110e20c..., 69d00... to this explicit periodic Euler reference on arbitrary chosen finite [0,T]. At ν=0 also valid: exact amplitude/time-modulated divergence-free curl cutoff approximate with small residual and actual local Euler difference Hölder bootstrap/pressure gradient Lipschitz bounds, L²/high moment stability; continuation only through finite prepared smooth T. For positive sufficiently small ν same transfer. Fixed ε_L=ε/V_L for log normalized density comparison. Full actual pressure Hess retained, no assertion localized flow remains pressure-zero/shear; true normalized U,Z,P,Q,V_S,K and pressure converge to reference per volume appropriate (V_S etc per volume raw moments, K normalized scalar); strict P,K positive and finite increases in alignment persist on selected [a,T]. Different L/data may be needed for larger T, not single global smooth R³ history proof.

## 5. Genuine missing dynamics beyond this countertest

The exact Euler mechanism is persistent horizontal shear and passive gradient alignment, not an external force. It refutes *universal local* geometry/pressure/variance sign reversal and shows finite unweighted raw production need not follow from normalized K/V or H/J decrease alone. It does not refute a data-dependent finite-time cumulative signed bound for a single fixed ν>0 NS history, nor establish indefinitely refilled shear in generic full 3D. To close regularity one needs actual finite-time cumulative control of simultaneous raw nonlinear/pressure/viscous redistribution, not merely observing one geometry's normalized brake. No new J_E/A,¾D3, GLOBAL REGULARITY — OPEN.
