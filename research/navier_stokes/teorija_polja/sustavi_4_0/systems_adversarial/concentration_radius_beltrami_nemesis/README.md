# NEMESIS — concentration radius on an exact 3D periodic full NS path

Diagnostic for DRNAS_Vrijeme_reorganizacije(1).pdf, using its radius definition supplied by CORE. Attachment metadata verified, original pages not materialized in this worker. **NUMERICAL ONLY; GLOBAL REGULARITY OPEN; ¾D₃ untouched.**

## Actual full field
On 2π-periodic cube, k=(1,1,0), l=(0,1,1), e=(0,0,1), f=(1,0,0), h=k×e/√2, g=l×f/√2. Set
u=a(t)[e cos(k·x)−h sin(k·x)+f cos(l·x)−g sin(l·x)],
a(t)=2.2exp(−2νt), ν=.07.
This is solenoidal, curl u=√2 u, Δu=−2u. Full nonlinear convection =∇(|u|²/2); true pressure p=−|u|²/2 up to constant, so full unforced NS exactly. G=|∇u|², not the strain density, equals
a²[4−√2 sin((k−l)·x)−.5 cos((k−l)·x)−.5 cos((k+l)·x)].
This is a nonconstant concentration field depending on all three spatial coordinates, despite two-mode structure.

## Clearly periodic weight
F(t,r,z)=r/ν² ∫_{torus}(1+S(x−z)/r²)^(-5/4)G dx with S(y)=Σ_i(2−2cos y_i). Physical cube integral (not average). Smooth torus chord diagnostic, **not** a periodization by divergent R³ summation and not equivalent to the original R³ criterion. Positive Fourier coefficients of the chord weight follow from its Laplace integral representation and exp(c cos y) having positive modified Bessel coefficients. Thus an exact continuum maximizer z satisfies (k−l)·z=atan2(−√2,−.5), (k+l)·z=π. A representative is (.61547970867,0,2.52611294492); symmetry gives a line of equivalent maximizing centers. At t=.4 actual speed at this center is 3.6029880, global max speed 4.1603722 (both wave polarizations can align along their common transverse line); G there=25.96304523781. No independent maximizer proxy. At all positive r, r∂rF lies between F and 3.5F. Since amplitude squared decays at rate 4ν, ∂tF=−4νF there, so dlogr/dt=4νF/(r∂rF)>0 for every epsilon on this particular path, between .08 and .28. Strictly increasing r implies unique radius for every epsilon>0. This witness cannot test small-epsilon asymptotics at unresolved grid spacing.

## Signed full gradient equation
A_ij=∂_j u_i, H_p=∇²p:
∂tG=−u·∇G−2 A:A²−2 A:H_p+νΔG−2ν|∇A|².
All five components evaluated from exact analytic A, Hessian u and full pressure Hessian H_ij=−(∂_i u·∂_j u+u·∂_ij u). Pointwise closure <=4.27e−14 and weighted closure <=3.13e−12 across direct grids N=12,24,48. At symmetric active centers cubic integrands are odd under x−z→−(x−z) or change sign under a translation flipping both waves; explicit integration finds each signed transport, nonlinear deformation and pressure work zero to roundoff (<3e−13). This is a cancellation on the selected solution and weight, not a universal bound. Diffusion relocation νΔG integrated against weight is negative because active maximum, and true dissipation always negative. They are distinct in the equation but their sum is one physical viscous term, no double accounting.

Fine quadrature exploits exact shifted harmonics at maximizing center: G=a²(4+1.5 cos((k−l)·y)+.5 cos((k+l)·y)), ΔG=−3a²(cos((k−l)·y)+cos((k+l)·y)); dissipation=−ν(ΔG+4G), identical to the direct Hessian expression. This permits N96 without independently inventing fields. t=.4:

|epsilon|r N48|r N96|dlogr/dt N96|dr/dt N96|νΔG work|negative dissipation|
|---:|---:|---:|---:|---:|---:|---:|
|10|.11319193236|.11323808664|.08309416950|.00940942|−2.42345622|−25.57654379|
|20|.17125559403|.17125936727|.08407428814|.01439851|−8.72630185|−103.27369816|
|40|.26053496346|.26053504131|.08550365962|.02227670|−30.05023770|−417.94976229|

N48→96 radius changes .0408%, .00220%, .000030%; N12 was badly underresolved for smallest radius, retained. These epsilon values are deliberately large numerical targets, not the theorem's small epsilon. No time solver error because exact evolution; central differences of computed log r(t±dt), dt=.02,.01,.005 at N48 agree with implicit velocity to 1.5e−8 (nonmonotonic tiny rounding errors retained).

## Scope
No enstrophy doublings and all radii expand; not a counterexample to singular candidates or proof of their exclusion. Pressure and strain terms not freely assigned. This numerical control tests the active maximum, signs and velocity formula on one actual full periodic solution; no R³ lower bound, no uniform class closure and no statement about a moving maximizer trajectory. Needs nonlinear evolving multi-mode turbulent field data to test changing center/residual signs, and resolved small epsilon. No unavailable full-field data substituted by a proxy.

Run `node reproduce.mjs`, compare results.json. JS float64; no dependencies. **GLOBAL REGULARITY OPEN; ¾D₃ untouched.**
