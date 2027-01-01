# Remote fluid is dynamically active: exact R³ pressure-Hessian and full 3DNS source-distance ledger

1 Jan 2027. FIZIKA FIRST. Native CORE 0.42.0 Stage/Mesh at c30066244f605e28038b96b1e28b2bfc544c2d5d; same jojo pre-shear as prior pressure/source studies. Full unforced incompressible 3DNS, all three physical axes, no reset, ¾D₃ untouched. The R³ calculation is an exact smooth initial configuration, not a singularity or a long-time simulation; the periodic numerical replay is a separate finite-path diagnostic. GLOBAL REGULARITY OPEN.

## 1. Exact whole-space remote packet

Let G(x)=1/(4π|x|), −ΔG=δ. Let e be a unit rotation axis, f(r)=exp[−1/(1−r²)] for r<1, zero for r≥1. Put v(y)=A f(|y|)(e×y), a smooth compactly supported solenoidal field. Translate it by d with |d|>2. Define its kinetic energy E=∫|v|²/2. Then
```
M_ij=∫v_i v_j=E(I−eeᵀ)_ij
q=tr(∇v)² = A² (−2 f² −2r f f′ sin²θ)
             = q0(r)+q2(r)P2(cosθ),
q0= A²(−2f²−4r f f′/3), q2= A²(4r f f′/3).
```
The l=0 integral is zero (incompressibility); only l=2 remains outside support. Equivalently q=∂ij(v_i v_j). In the quadrupole coefficient, integrate twice by parts against 3(n·y)²−|y|²:
```
∫q(y)[3(n·y)²−|y|²]dy = 6 nᵀ M n −2 tr M .
```
The multipole expansion is **exact** outside the unit support because there are no higher spherical-harmonic degrees of q. Thus exterior pressure and Hessian are
```
p_v(x)= E(1−3(e·n)²)/(4π |x−d|³) = −E ∂ee G(x−d),
H_v,ij(x)=−E ∂ijee G(x−d).
```
At any point outside the source trace H_v=0 but H_v is generally nonzero. Its scale E/d⁵ follows from the actual full-space pressure, not artificial rescaling of the local core.

For independently checked evaluation use
```
4πr⁵ ∂ijkl G =
105 n_i n_j n_k n_l
−15(δij n_k n_l+δik n_j n_l+δil n_j n_k+δjk n_i n_l+δjl n_i n_k+δkl n_i n_j)
+3(δijδkl+δikδjl+δilδjk).
```
Two independent quadratures of H, first using the full q and Hessian Newton kernel, second using the full dyadic v⊗v and fourth derivative Newton kernel, reproduce the analytic expression with 64 radial/polar Gauss-Legendre knots and 128 azimuths. Max absolute errors 1.42e−12 and 8.82e−14, respectively, across three orientations and three distances. No finite-box pressure, no omitted spatial tails.

## 2. Identical local core + equal total energy, different initial material production

Take central swirl u_c(y)=exp(1)f(|y|)(e_z×y), f_c(0)=1, and its remote counterpart as above. Both supports radius 1, |d|=3, E_remote=60; supports disjoint at t=0. u=u_c+v(y−d) is legal smooth finite-energy solenoidal initial data. Total E=60.0614879516 in each orientation. Incompressible pressure Poisson source is exactly q_c+q_v at t=0, because supports do not meet. It is the same full fluid equation and full-space pressure, not a forcing term or two uncoupled future flows.

At x=0, u=0, S=0, ω=2e_z, P=ω·Sω=0. Pure central swirl has P identically zero near its center at the initial instant (strain has only azimuthal-meridional components, ω is meridional). Hence ΔP=0 and ∂_lS=∂_lω=0 there. Ωω=0; alternatively ΔS(0)=0 by radial symmetry, so viscosity does not modify the initial P′ at that point. The full smooth NS identity gives D_tP(0)=−ωᵀ(H_c+H_v)ω, at t=0, for every ν>0.

To get H_c exactly, near r=0 the l=0 pressure has r² coefficient 1/3 since q0(0)=−2. The l=2 regular coefficient is
```
(1/5)∫₀∞ q2(s)/s ds = (4/15)∫₀∞ f_c f_c′ ds = −2/15 .
```
Thus p_c=p_c(0)+r²/3−(2/15)r²P2(cosθ)+O(r⁴), H_c=diag(4/5,4/5,2/5). Central-only material P′=−8/5.

| identical remote E=60, d=3 | H_v diagonal | actual initial D_t P(0) |
|---|---|---:|
| e=e_z, d=3e_z | (+.23578510,+.23578510,−.47157020) | +.28628081 |
| e=e_x, d=3e_x | (−.47157020,+.23578510,+.23578510) | −2.54314040 |
| e=e_z, d=3e_x | (+.23578510,−.05894628,−.17683883) | −.89264470 |

The axial case changes sign exactly above E>πd⁵/15 (at d=3, 50.89380099). This rigorously shows a purely local initial profile does not determine the instant production reaction even with total energy held fixed. No inference about indefinite maintenance; remote packet also evolves after t=0.

## 3. General R³ distance constraint, same fluid, no double count

At any smooth instant, use radial C² cutoff χ=0 for |y−x|≤r, χ=1 for |y−x|≥2r, quintic taper h(z)=10z³−15z⁴+6z⁵ for z∈[0,1]. Define the remote part by direct Hessian kernel at x with χ multiplying q; the complement includes the principal-value/contact term at x. This is a fixed observation-point partition of the pressure source, not a new gradient of a moving pressure decomposition.
```
H_far(x) = ∫ χ(y−x) ∇²G(x−y) q(y)dy, tr H_far=0.
||H_far||op ≤ Z/(πr³),   Z=∫|∇u|²/2.
```
Reason: ||∇²G||op=2/(4πd³), ∫|q|≤∫(|S|²+|ω|²/2)=2Z.
Also q=∂ij(u_i u_j) distributionally. Two integrations by parts in this smooth tail (boundary justified by L² u and decaying cutoff derivatives) give the full energy representation H_far=∫∂kl(χ∇²G)u_k u_l. With h′≤15/8, |h″|≤6, for a unit b directional fourth derivative contraction bounded by 204/(4πd⁵), third by 24/(4πd⁴), second by 2/(4πd³), one conservative explicit constant is
```
||H_far||op ≤ (306/(4πr⁵))∫ |u|² = (153/π) E/r⁵.
```
This bound does not secretly spend ¾D₃. Ordinary energy is nonincreasing. A fixed positive physical distance cannot alone furnish arbitrarily growing Hessian as Z diverges. At a record R=Z and natural length ℓ=ν²/R, take r=Aℓ; then
```
(ν⁶/R⁴)||H_far||op ≤ 1/(π A³).
```
In the natural normalized core, sufficiently distant sources are uniformly small; at a fixed physical distance the energy bound is stronger for large R. At comparable shrinking distances sources may remain large and are not ruled out. No all-scale, all-time regeneration proof.

## 4. Native full periodic replay with material label and moving peak separated

For periodic pressure split q_D=|S|² and q_R=−|ω|²/2, partition by smooth weights based on the minimum-image **physical** distance to the observation center. W_R=1 inside R, fades by quintic to 0 at 2R. The four weights are W_.15, W_.30−W_.15, W_.60−W_.30, and 1−W_.60. They are nonnegative and sum exactly to one; transition overlaps are weighted, not independent copies of fluid. Every pressure source is neutralized by its individual mean, then full periodic inverse Laplacian. This is a diagnostic of instantaneous pressure-source contributions at that point. Thus unlike R³ an isolated far periodic contribution may have trace equal to its mean source; explicitly retain isotropic and deviatoric contractions.

Native path unchanged, zero forcing, ε=.002, ν=.0005, seed phase 4. Full-velocity particle tracing with RK4 same intermediate fields; the **same fixed initial phase (0,0,π)** in all four grids, not the slightly different grid maxima from the preliminary coarse experiment. Also independently sample instantaneous grid maximum of |ω|². A label and a spatially moving maximum are not interchangeable. On a finer diagnostic padded grid (minimum 65×129×49) apply the full Poisson kernel and reconstruct the Hessian at the observation point by spectral evaluation. Check total trace against independent tr A(x)²; split both strain and vorticity sources. Do not retain scalar P alone; store all nine H entries and all signed contractions.

Fixed label table, −ωᵀH_band ω:
| N, t | near | middle 1 | middle 2 | far | total |
|---|---:|---:|---:|---:|---:|
|12×128×12,0|−.427928|+.269480|+.305884|+.056857|+.204293|
|18×192×18,2.06|+.103207|−.042613|−.009887|+.008139|+.058846|
|24×256×24,2.06|+.102098|−.042983|−.008372|+.008196|+.058939|
|12×128×12,4.68|−5.193389|+2.667351|+2.809086|−.003323|+.279725|
|18×192×18,4.68|−2.453699|+1.230615|+1.066705|+.000574|−.155805|
|24×256×24,4.68|−1.784706|+.841305|+.704828|+.012031|−.226543|

Most important: on two finest spatial grids near and intermediate band signs and negative total at recross agree, but magnitude and tiny far remainder remain REFINE. The opposite coarse scalar sign is a spatial resolution warning, not a contradiction in the exact identity. The instantaneous maximum migrates to different grid points; at t=4.68 its decomposition can even reverse the near vs intermediate signs, so do not equate it with the fixed particle. Total tensor closure ≤2.78e−16; trace error ≤6.51e−15; branch reconstruction ≤9.93e−15 across four base controls. Each individual radial contribution is finite quadrature, not a continuum interval certificate.

Source code and replay raw files contain all matrices, isotropic/deviatoric pieces, marker/peak positions, tails, and branch-by-branch signs. This separates physical near/remote mechanisms while remaining compatible with the earlier pressure-source strain/rotation compensation.

### Further targeted controls on the finest run

Newest independent control actually repeats 24×256×24 with dt=.01 on the same initial label (not just coarse dt/2). At t=4.68 the signed four contributions are (−1.784709666,+.841306179,+.704829144,+.012030748), total −.226543594. Time-refinement difference in total 7.17e−7. Independent source integration quadrature only, min padding 97×193×73 on the dt=.02 finest trajectory, gives (−1.847921189,+.905923925,+.703386879,+.012067507), total −.226542878. The near-middle partition magnitudes change moderately; signs are preserved. Far deviatoric contraction .02066943 versus .02064631 and the total remote contraction includes the periodic isotropic term. Full Hessian and total rate are unaffected by the source weights or increased diagnostic padding. Moving sampled grid maximum changes location with padding, so this same-label comparison is the controlled one. No claim of interval-certified PDE convergence or general pressure sign.
