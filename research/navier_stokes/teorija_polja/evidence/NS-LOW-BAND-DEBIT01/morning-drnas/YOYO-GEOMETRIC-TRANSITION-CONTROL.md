# YOYO GEOMETRIC TRANSITION CONTROL: separate physical feedback from record normalization

## Exact local and global identities on the original smooth branch
Full unforced incompressible R³ NS, ω=curl u, S=(∇u+∇u^T)/2, B=Sω=(ω·∇)u. Distinct from pressure H_p=∇²p, define H=P−D (D includes ν), Z=||ω||₂²/2, M=sup_{s≤t} Z(s), W=∫|B|³. Exact differentiated momentum/vorticity cancellation yields
(D_t−νΔ) B=f=−H_p ω−2ν C, C=Σ_j(∂_jω·∇)∂_ju.
At r=|B|>0, n=B/r and Π_n=I−nnᵀ:
(D_t−νΔ)r=n·f−νr|∇n|²,
(D_t−νΔ)n=Π_n f/r+ν n|∇n|²+2ν ∇log r·∇n.
Taking the cubic amplitude and integrating by div u=0 gives
W′=3∫r² n·f −6ν∫r|∇r|²−3ν∫r³|∇n|².
For B=0 use the global C² chain rule for |B|³, with zero integrands there, not the unit equation. The shape heat ν∫r³|∇n|² and amplitude heat 2ν∫r|∇r|² are the true viscous losses of this stock. They sum exactly to the existing vector and longitudinal heat, because |∇B|²=|∇r|²+r²|∇n|² and Σ(B·∂_jB)²/r=r|∇r|². No second dissipation debit.

For W>0, K_B=c0 M^(-3/2) W^(1/3),
dK_B=c0 M^(-3/2) W^(-2/3)[∫r² n·f−2ν∫r|∇r|²−ν∫r³|∇n|²] dt−(3/2)K_B dlogM.
Clip Kδ=max(K_B,δ); multiply both rates by its a.e. active indicator, no extra term. Pressure tangential to n changes direction but does no instantaneous amplitude work. No universal sign assumption. For normalized spatial distribution μ=r³/W of mass one, exact
(D_t−νΔ)μ=[3r²n·f−6νr|∇r|²−3νr³|∇n|²]/W−(W′/W)μ.
Its last term preserves mass and is not a physical sink. This exposes the direction-dependent true energy loss and the algebraic normalization separately.

Exact integrated split (when W positive at endpoints):
log(K_B(b)/K_B(a))=(1/3)log(W(b)/W(a))−(3/2)log(M(b)/M(a)).
On advancing records M=Z, H>0, so decrease despite W′>0 iff 0<W′/W<(9/2)H/Z. On a record plateau dlogM=0, any strict K_B decrease has negative physical amplitude rate. These are exact interpretations, not a proof of the required upper bound on generic signed source. The existing normalizer remains legitimate record coercivity, not measured physical viscosity.

## Recomputed observed N96 full B ledger
Source raw CSV commit 0fe19771bd78d916ea1deb054f36a4b1476ce8d6. Physical rate is sum of pressure, mixed_C, vector_heat, longitudinal_heat; algebraic record term separate. Actual log identity residual ≤.0000000000000003 at all saved anchors. Signed quadrature/projection defects explicitly retained.

| t | W/W0−1 (%) | M/M0−1 (%) | K_B/K_B0−1 (%) | physical rate | record normalizer | full stock rate |
|---:|---:|---:|---:|---:|---:|---:|
|0|0.00000|0.00000|0.00000|-0.09934984|-0.01212357|-0.11147341|
|0.48|-10.71780|3.79976|-8.94711|-0.03191463|-0.35187982|-0.38379445|
|0.8|-8.24980|9.66044|-15.38240|0.13956357|-0.49386460|-0.35430104|
|1.12|5.66959|18.64754|-21.18747|0.29557081|-0.63929051|-0.34371970|
|1.6|53.18322|40.74168|-30.95965|0.41377674|-0.82955844|-0.41578170|
|2.4|493.87106|115.33580|-42.69097|0.86601062|-0.96066853|-0.09465790|
|2.88|1366.95202|181.63215|-48.20570|0.52443783|-0.72892111|-0.20448328|
|3.2|1774.53689|225.26024|-54.71530|0.30151626|-0.51523953|-0.21372327|

Exact endpoint log split 0→1.12 is +.0183823240 (physical W scaling) −.2564805561 (record) = −.2380982321. Raw W^(1/3) rises 1.85523%; M^-3/2 drops 22.62300%. Early t=0→.48 W decreases, but later t=.8 and 1.12 actual physical rate is positive even though K_B decreases. Hence the decline at t=1.12 reflects relative dilution by faster Z growth, NOT negative net physical source. This does not deny actual negative viscous terms. The later samples have failed spatial gate, so no extrapolation of their signs. Full B source is not the affine recent-HH remainder. Record and overlapping-window bookkeeping remains intact; cannot infer a signed cumulative bound from observed K_B monotonicity.

## Polarization improvement
The longitudinal part for opposite helicities on the existing near-equilateral mask has the same radial gap cancellation as the transverse part for same helicity. Indeed k·[(a·iq)b]=i(a·q)(b·p)=k·[(b·ip)a]; longitudinal projections are identical, so the pair weights λ_p+λ_q, of magnitude ||p|−|q|| for opposite helicity. This gives direct no-heat absolute payment, not a new independent credit for a longitudinal slice previously paid by the pressure bundle. Replace its old bundled contribution (do not duplicate); the retained heat amount is not increased merely from removing one contribution.

## New non-equilateral input-radius sector — proof and independent audit
Let k=p+q, all input/output radii comparable to symmetric dyadic max INPUT K within fixed factor, but require only ||p|−|q||≤ε_K K. No near-equilateral constraint: arbitrary compatible output angles. Exclude all earlier paid masks separately in matching pressure and C polarization components, preserving pair/conjugation symmetry. At fixed k≈K, |p|²−|q|²=2p·k−|k|²; thus p lies in slab of thickness O(ε_K K) and transverse disk area O(K²). Measure ≤C ε_K K³; no independent angular probability assumption. Fixed-output Cauchy and Fubini give L² norm ≤C ε_K^(1/2)K^(3/2) times raw symbol bound and product of input L² norms; L³ Bernstein adds K^.5 and L∞ adds K^1.5. Input band enlargement has bounded overlap.

- Same-helicity transverse and opposite-helicity longitudinal C inherit factor ε_K from the exact symmetrized paired eigenvalue difference or sum. With raw symbol ε_K K⁴ one has ||C_K^pol||₃≤C ε_K^(3/2) K⁶||c_K||₂². Choose ε_K=min(1/4,(k0/K)^(8/3)); total ≤C k0⁴ Z_c, normalized absolute source ≤Cν M^-3/2 Z_c, integrable. This genuinely pays extra sectors outside former near-equilateral shape, but their widths shrink with K.
- On sharper input gap ε_K=min(1/4,(k0/K)^4), pressure gradient raw symbol O(K) yields ||∇p_K||∞≤C ε_K^.5 K⁴||c_K||₂²≤C k0² K²||c_K||₂². Longitudinal C scalar potential (I−P)C_K=∇φ_K raw symbol O(K³), giving ||φ_K||₃≤C ε_K^.5 K⁵||c_K||₂²≤C k0² K³||c_K||₂². Sum gives ||∇p||∞≤C k0² Z_c and ||φ||₃≤C k0²√(Z_c d_c). As in earlier near-equilateral proof, combine in SINGLE old pressure Young bundle before applying the same quarter vector heat. Remainder bounds C M^-1 √(Zd) and Cν M^-2 d_c follow from the clip and Z_c≤CM. Both are integrable by existing derivative and energy clocks. No extra heat; overlaps with direct polarizations excluded.
- Opposite-helicity transverse C with raw symbol K⁴ has no radial multiplier vanishing. Narrower ε_K=min(1/4,(k0/K)^8) yields volume-only absolute bound C ε_K^.5 K⁶||c_K||₂²≤C k0⁴ K²||c_K||₂², paid by ∫Z_c. Existing exact equilateral opposite-helicity Fourier witness rules out claiming a stronger automatic symbol cancellation.

These bounds remove precise non-equilateral regions of the original recent-HH source, with no derivative of the moving mask or new regularity assumption. They do not address generic finite radial gaps and are not a proof of the full signed transition. All constants depend on prior clocks, fixed comparability and k0, not time, number of scales or M.

## NEMESIS: actual positive physical stock with negative normalized derivative on R³
This independently refutes only the inference "negative K_B′ means physical net amplitude damping", not a per-data cumulative bound.

Periodic 2.5D solenoidal seed u=(v,w), v=(sin x cos y,−cos x sin y), w=B0 ψ(x,y) sin(Ny) with ψ≥0 smooth even in y supported in |x|,|y|<δ; all fields independent of z. Mean zero; exact pressure p=(cos2x+cos2y)/4 independent of w because vertical derivatives vanish. A_h=∇v, S_h=diag(cos x cos y,−cos x cos y), H_{p,h}=diag(−cos2x,−cos2y). ω_h=ζ=(w_y,−w_x), Bvec_h=A_h ζ, Bvec_3=ζ·∇w=0. As N large, ζ/(B0N)=ψ cos(Ny)e1+O(N^-1). Cos² and |cos|³ periodic averaging and large B0 give inviscid ratios
P/Z→2∫ψ² cos x cos y /∫ψ²,
W′/W→3∫ψ³ |A_he1| cos x cos y cos2x /∫ψ³ |A_he1|³.
Here W′ uses exact inviscid f=−H_pω. δ small then finite N,B0 large yield strict 1.8<P/Z and 2.7<W′/W<3.3, so W′/W < (9/2)P/Z. Thus inviscid positive stretch and physical positive cubic stock while normalized K_B decreases.

Full-space localization (not simply a periodic proof): mean-zero smooth periodic u has smooth periodic vector potential A=curl(−Δ)^−1u; take compact curl localization u_R=curl[η(x/R)A] with smooth plateau η∈[0,1] whose support is a slightly enlarged cube. Fixed derivatives u_R=η_Ru+O(R^-1), ω_R=η_Rω+O(R^-1) and B_R=η_R² B+O(R^-1). For pressure Hessian from the exact stress u_R⊗u_R, multiplier m_{ij,ab}(k)=±k_i k_j k_a k_b/|k|² is continuous at zero, polynomial bound C|k|². Stress is η_R²τ_per plus error O(R^-1) in Fourier weighted L¹ order two (products of rapid periodic coefficients and smooth rescaled compact envelopes). For each harmonic n, m(n+q/R)→m(n) under L¹ integration against rapidly decaying (η²)^hat(q), controlled by polynomial domination; summing rapid coefficients gives Hp_R=η_R² Hp_per+o(1) uniformly. At zero harmonic m(0)=0. Thus normalized-volume integrals of W′_Euler, W, P, Z converge to periodic averages times I7,I6,I3,I2 respectively, I_j=∫η^j. All errors are o(R³) due support; pressure outside support irrelevant. Choose plateau thick relative to transition so I7/I6>0.95 and I3/I2>0.95; then sufficiently large finite R yields 2.5<W′_Euler/W<3.4 and P/Z>1.7. Since 3.4<4.5×1.7, strict inequalities survive.

Normalize this fixed compact seed to any E0>0 by amplitude a, multiplying both inviscid rates by a. For fixed ν>0, fixed-energy concentration u_λ(x,t)=λ^(3/2)U_κ(λx,λ^(5/2)t), κ=ν λ^-1/2, gives actual viscous rates scaling λ², inviscid rates λ^(5/2). For λ large the strict inequalities H>0, W′>0, K_B′<0 hold at t=0. They persist over a short positive interval by smooth local continuity; on a fixed short rescaled smooth Euler interval, standard strong inviscid limit yields persistence for sufficiently large λ. All fields are from the same actual unforced NS solution; no independently set tensors, backward time, or artificial forcing. This is a true physical counterexample to identifying normalized decay with net physical damping, not a singularity or a counterexample to same-flow finite record-action bound.

## Status
Existing record coercivity, prozorski accounting and conditional regular tail preserved. The narrower actual pressure/viscosity sectors have finite debit; no closure claimed for generic recent HH at finite radial separation or pre-entry transition. The verified numerical decline is not evidence that the whole physical cubic B stock is decaying. Necessary further work: actual joint signed evolution of the remaining sectors on one trajectory, including recurrent records; cannot substitute eventual weak-solution regularity for initial smooth continuation. Targeted N128 same-field diagnostics should distinguish the shape and amplitude heat from normalizer before first tail-gate failure, not extend an unresolved path.
