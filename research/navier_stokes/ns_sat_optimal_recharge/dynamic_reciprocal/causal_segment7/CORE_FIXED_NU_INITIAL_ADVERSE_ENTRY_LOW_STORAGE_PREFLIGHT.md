# CORE initial-only adverse entry: fixed ν=.0002, U=1, fixed regularizer, no large initial negative-storage release

**NUMERIČKI (actual initial full NS tangent, three spatial grids):** frozen 4-candidate finite Fourier genuine 3D periodic panel passed 12/12. At t=0 itself, fixed ν=1/5000=.0002 and exact initial U=1, fixed ε=1/16, one candidate has χ≈1.9991, X≈2.2142, pressure z<0, modest positive Splus≈2.6011, positive true product derivative and large positive signed net tangent. No preceding storage collapse, no tuning ν or evolving/restarting to select. **DOKAZANO (separate analytic family):** for sufficiently small prechosen fixed input ν, a smooth fully three-dimensional periodic initial construction with fixed U=1 and ε=1/16 enters same adverse sector directly and has true short actual growth. Numeric concrete ν=.0002 is not declared interval-certified by analytic small-ν existence. No global proof, no new J_E/A,¾D3.

## 1. Frozen reproducible concrete initial-only experiment

Code commit 6b3246e286b6bcf6970777ea15e054532df00b40, workflow a9a557242fcd5123d540d7b53cb5d73a006ab8de, [actual successful run52151058609](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52151058609), artifact17992980390 SHA256 837871a5b4ebe9640d440d3fb53d18024aaabcc8ca679ffed2cf64341ee8aa12. All parameters frozen before run. Normalized periodic measure (2π)^3. Exact smooth finite trigonometric formula:
```
ν=1/5000, ε=1/16, δ=η=1/100, ζ=1/10000,
σ=C ν, C ∈ {12,16,24,40} frozen,
u_raw=(sin y+ζ sin z,
       δ sin x,
       sin x−η sin(2x) cos y−σ sin y[cos x−2η cos(2x) cos y]),
U_raw=1+(ζ²+δ²)/2+η²/4+σ²(1+η²)/4,
u0=u_raw/sqrt(U_raw).
```
Exact div u0=0 (each component independent of its own coordinate), U=1 by orthogonality and exact scalar integrals (vertical cross linear σ vanishes by ∂x derivative of squared vertical seed integral). Mean zero. Genuinely three-dimensional: x,y,z dependence and no nonzero constant translation direction annihilating all Fourier modes (sin y and sin z in first component, sin x second). Not just 2D3C. Small ζ fixed, not zero. One can select C=12 before continuation as minimum initial S from frozen initial-only screen; no dynamic trajectory data used.

Actual t=0 spectral computation: finite Fourier u, true pressure Poisson −Δp=tr((∇u)^2) using all generated modes at sufficiently large grids, u_t=−u·∇u−∇p+νΔu exact PDE expression (numerical Fourier/spatial quadrature, no temporal time step). Curl gives actual ω_t. Moments P′,A′,ρ_t,∇ρ_t,K′ computed by literal product/quotient differentiation of original definitions; e.g.
```
P′=∫2ω_t·q+ω·S_tω, A′=2∫∇ω:∇ω_t,
ρ_t=(2ω·ω_t−ρZ′)/Z, b_t=ρ_t/(ρ+ε),
B′=∫ρ_t b+ρ b_t,
K′=C_p′+ν(m′B+mB′+D_b′+I′/2),
X′=(K′−K(c′/c+B′/B))/(νcB),
χ′=U/(νZ²)[Y′+Y(U′/U−2 Z′/Z)].
```
Full Fisher derivative retains both ∇ρ_t and denominator term; all actual pressure Hess contraction. On actual z<0 branch Splus_s=ξ_s(X+5)^2/10+ξ(X+5)X_s/5, I_b,s=ξ(χ_s+χ), exact **signed net tangent** (R_aug−D_aug)=I_b,s+Splus_s; full R_aug from same exact identity net+D_aug (not independently re-summed each source term). D_aug negative-pressure branch and actual B motion used. No pressure z derivative needed on strictly negative branch. Energy/enstrophy defects relative exact original balances checked.

N=96 numerical outputs (rounded displays, not rigorous interval endpoints):
|C|σ|χ0|X0|z0|Splus0|net R_aug−D_aug per s|log(UZ)_t|
|---:|---:|---:|---:|---:|---:|---:|---:|
|12|.0024|1.999096|2.214206|−673.894789|2.601062|5.79018944e6|.000399679|
|16|.0032|2.998912|2.285308|−673.892411|3.537739|4.14189783e6|.000799647|
|24|.0048|4.998499|2.427511|−673.885616|4.413103|3.45287550e6|.001599569|
|40|.0080|8.997399|2.711907|−673.863873|5.286343|3.31067990e6|.003199331|

All 12 actual rows across N32/64/96 strict numerical pass χ>1,X>0,z<0,net>0,R_aug>0,log(UZ)_t>0. For C12 N96 additionally y=z−p_hat≈−361.537621<0, Π0≈−2.4993643e−5 raw normalized negative, Y≈.000399900339, Y′≈.2500110, X_t≈88.87570085, χ_t≈1249.797523, I_b,s≈1.561383169e6, Splus_s≈4.228806275e6, D_aug≈489.97284, R_aug≈5.790679417e6. N64→96 X differs 5.32e−9 and net differs .006121 (~1.1e−9 relative); energy/enstrophy defects magnitude <10^-16. Note values per energy clock s, not physical t; ds/dt=2νc≈.00040004, so physical tangent finite, large per-s reflects true normalization. Initial S modest 2.6 and positive, not huge negative or a large prior release. N32/64/96 agreement strongly supports signs but is **not directed interval continuum certification**. No evolution after t=0 in this action; future continuation from exact frozen seed should be separate with dt/2/N controls. No fake regularity or singularity inference.

## 2. Rigorous analytic initial-only scheme for sufficiently small prechosen fixed ν

The concrete numeric finite polynomial above is separate from this existence proof (no unsupported claim its exact ν certified by asymptotic threshold). Fix ε=1/16 and target U*=1. Original exact unperturbed periodic Euler shear u=(sin y,0,sin x) at t=0 has P=C_p=0 and actual inviscid P′>0,C_p′>0 (strict size-biased covariance proof 145e693... ). The explicit shear phase snapshot shift w_σ=w(x−σ sin y,y) has same positive first P,C_p variation signs at base (it coincides with actual unperturbed Euler evolution).

Construct one smooth explicit pressure-negative base perturbation, independent of input ν: at base X0=cos²x,Y0=cos²y,r=X0+Y0+ε,b=log(1+(X0+Y0)/ε), define
```
G_b,x=2 cos y [b X0+X0²/r], G_b,y=2 b sin x sin y cos x,
w_p=div_{x,y} G_b.
```
This is smooth odd x/even y and mean zero. As earlier exact pressure variation proof cfaf4c57... , the first variation in vertical w of actual weighted horizontal pressure coefficient F_b(w)=−∫b ω_h·Hess(cosx cosy)ω_h at w=sinx equals ∫G_b·∇w_p=−∫(div G_b)^2<0 (div G_b nonzero at x=π/4,y=0 by explicit formula in that proof). Hence for small fixed η>0, w_even=sinx+η w_p gives F_b<0. Add small fixed δ>0 horizontal second component δ sinx, actual 2D3C pressure p=δcosx cosy, weighted Π_b<0 strictly by continuity from δ→0. Then add fixed tiny ζ>0 first component ζ sin z; genuine 3D field, actual pressure continuous under smooth perturbation (Poisson multiplier), so weighted Π_b remains strictly negative. Choose η,δ,ζ sufficiently small in this **initial-only geometric design**, independent of later viscosity choice, preserving all strict actual inviscid P′, C_p′ and phase shift ∂σP,∂σC_p positive from unperturbed base. These choices can be made from positive dyadic sequences since strict open conditions hold; exact existence, no post-trajectory fitting.

Base field u_base=(sin y+ζ sin z,δ sinx,w_even) satisfies anti-equivariance u_base(x)=−R u_base(Rx), R=diag(1,−1,−1), proper rotation. Thus cubic P and centered C_p vanish exactly at σ=0 (density/log invariant, stretching cubic odd), and actual Euler B′=0 by same parity. This permits small initial X even with strong actual pressure magnitude. Define explicit initial family u_σ=(sin y+ζ sinz,δ sinx,w_even(x−σ sin y,y)), normalize by constant amplitude for U=1 (vertical shear shift volume preserving, energy independent σ). Divergence-free, genuine 3D, smooth. Let p1=∂σP|0>0, c1=∂σC_p|0>0, A0,Z0,B0 etc base actual moments. These are finite smooth initial quantities, not future NS output.

Choose desired χ_* >1 (e.g.2). For any sufficiently small **fixed positive input ν selected before starting NS**, set purely initial phase
```
C=(A0+χ_* Z0²/U*)/p1>0, σ=Cν.
```
No adjustment of ν or initial phase after evolution. At actual t=0 with this family as ν→0+:
```
Y/ν→C p1−A0=χ_* Z0²/U*,
χ0→χ_*>1,
X0→[C c1/B0+m0+(D_b0+I0/2)/B0]/c0>0 finite,
z0=Π_b/(2ν² c² B)<0 (strict base pressure sign),
Splus0→(1−1/χ_*)(X0+5)^2/10 finite.
```
No huge initial pressure store because z_+=0, no negative-X release. These limits from Taylor of actual initial field snapshots and exact original definitions; ε fixed finite, no singular denominator. At t=0 actual full Y′→positive Euler P′ and K′→positive Euler C_p′ by smooth initial PDE dependence and finite fixed ε. B′=O(ν+σ)=Oν due base parity; c′/c=2k+2νc=Oν. Then
```
ν² χ_s→U*P'_E/(2 c0 Z0²)>0,
ν² X_s→C'_{p,E}/(2 c0² B0)>0,
ξ_s=χ_s/χ²>0,
I_b,s>0, Splus_s>0, log(UZ)_t=2νc(χ−1)>0.
```
Full signed net I_b,s+Splus_s>0, and full R_aug=net+D_aug positive for sufficiently small ν: negative pressure branch D_-=ξ(1+κX)z_- positive Oν^-2, D_X bounded at initial as χ,X,B_s bounded. Therefore direct initial adverse sector entry rigorously exists for sufficiently small fixed input ν, with no massive initial S or prior storage release. This is genuine full 3D periodic, not a prescribed scalar trajectory. The exact numerical ν=.0002 above is tested separately.

## 3. Actual early evolution in this analytic scheme, without tuning

For selected smooth base and phase σ=Cν, actual periodic NS local smooth stability estimates uniform for small ν (high Sobolev Euler/NS local energy; pressure Poisson). At base inviscid P′,C_p′ strictly positive, weighted pressure negative. On common sufficiently short actual interval 0≤t≤T0 these strict derivatives/pressure remain separated, so actual Y,K∼ν+t, Y′,K′ bounded positive, U,Z,c,B positive bounded for this family. Using exact derivative formulas and initial parity B′=O(ν+t), c′/c=O(ν+t), obtain actual χ_t,X_t∼1/ν>0 after shrinking T0 if needed (normalization corrections O((ν+t)^2) before degree factors), χ>1 remains, X>0,z<0. Thus actual ξ and Splus increase, true product records all times, no restart. For finite delayed interval t=ν^β, 1/3<β<1, original Splus∼ν^{2β−2} greatly exceeds finite initial S0 across selected input-viscosity family, while ∫ξ X² ds=O(ν^{3β−1})→0. This is genuine relative future regeneration from modest t=0 storage, not merely initial diagnostic artifact; every selected datum/ν fixed throughout its own actual path. No inference of deficient total augmented response or later monotonicity beyond proven local interval. Different input ν/datum family, not infinite same-data source. Numeric ν=.0002 actual continuation still requires independent dt/2/N controls.

**Scope:** fixed ν,U and fixed ε concrete initial tangent signs are numerical three-grid result; analytic construction for sufficiently small prechosen ν proves continuum local entry/existence, not specifically numeric constant certification. No unconditional R³ generalization merely from periodic example; no new dissipation or physical reserve. GLOBAL REGULARITY — OPEN.
