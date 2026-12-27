# Compact-prefix H³/L²H⁴ bridge and cumulative transverse-source certification

Status: PROVED compact-prefix regularity/energy estimates, precise signed F2 integrability requirements, and a posteriori cumulative source/error route. OPEN critical cumulative regeneration and global regularity. This is a finite-prefix certification bridge, not a future uniform estimate. No new J_E/A or D3 spending.

Raw U=||u||²,Z=||ω||²,A=||∇ω||²,B3=||∇²ω||²=||∇³u||²,B4=||∇³ω||²=||∇⁴u||², all homogeneous derivative tuple norms via Fourier on R³ or mean-zero periodic modes. Use smooth unforced NS solution on smooth compact prefix [0,T], fixed ν>0. Initial H³ finite. Do not assume bounds as T approaches a hypothetical singular time. Periodic constants depend on fixed box/normalization; nonzero constant velocity mean may be separated (constant transport does not alter derivative norms).

## 1. Verified H1 envelope suffices for actual compact-prefix H3 and integrated H4

From full enstrophy inequality using |P|≤C_P Z^(3/4)A^(3/4),
 Z'+ν A≤ C_E ν^-3 Z³,
 C_E=27 C_P⁴/16 (optimize 2C_P Z^(3/4)A^(3/4)−νA).
If actual Z≤M_T throughout a compact prefix (e.g. rigorously certified H1 continuum envelope), then
 ν∫₀ᵀ A≤Z0+C_E ν^-3 M_T²∫₀ᵀ Z,
 ∫Z≤U0/(2ν).
Hence ∫A finite, with constants dependent on verified prefix M_T, not unknown future record. This by itself gives integrated H³ only after the actual A energy estimate below; it does not give pointwise H4.

On R³, unitary Fourier split at radius R:
 ||u||∞≤(2π)^(-3/2)[(4πR)^(1/2)√Z+(4π/R)^(1/2)√A].
Optimize R=√(A/Z) for nonzero Z,A, giving ||u||∞²≤C∞√(ZA), C∞=16π/(2π)^3 (one valid constant with Euclidean vector norms; Fourier integral estimate). At zero derivative norms finite-energy u is zero; no division. Thus
 ∫₀ᵀ ||u||∞²≤C∞ (∫Z)^(1/2)(∫A)^(1/2).
On fixed periodic box use the analogous Fourier sum split (or standard mean-zero GN inequality) with its domain constant; a harmless mean/low-mode term can be added if needed. No R³ positive minimum wave number is used.

Differentiate original projected velocity equation three times, pairing nonlinear divergence by integration onto a fourth derivative of u. Tame product bound
 ||∇³(u⊗u)||₂≤C_M ||u||∞||∇³u||₂
follows from Leibniz and GN (||∇u||₆≤C||u||∞^(2/3)||∇³u||₂^(1/3), ||∇²u||₃≤C||u||∞^(1/3)||∇³u||₂^(2/3); remaining pure terms direct). Use actual Leray orthogonality and Young:
 B3'+ν B4≤C_M²ν^-1||u||∞² B3 (enlarge fixed tensor constants as needed).
Gronwall gives
 B3(t)≤B3(0) exp(C_M²ν^-1∫₀ᵗ||u||∞²),
 ν∫₀ᵀ B4≤B3(0)+C_M²ν^-1 supB3∫₀ᵀ||u||∞².
Thus actual H³ envelope on this compact prefix and L²_t H4 follow from VERIFIED H1 envelope, finite initial H³ and full NS. Inhomogeneous lower norms follow from U,Z and interpolation A≤√(Z B3). The proof is valid by smooth-prefix estimates and standard approximation/continuation at that prefix; it does not assume pointwise H4 bound. A' equation supplies B3 through its own viscous term, not B4; the latter specifically uses B3 energy. The derived exponent may be large and grows with M_T. Nothing here gives uniformity through an unknown blowup time. Periodic P4 H1 certificates can supply M_T where verified, but initial H³ and domain constants must actually be provided.

## 2. Every regularized material F2 term: pointwise storage vs integrated signed derivative

Use exact augmented projector prior note d21f8c38eac7c737c79dddcc201bb1dedbbd80b2. For fixed physical a_*>0, X=(ω,√a_*), N=X/√(|ω|²+a_*), Q_N=I−NNᵀ, H_ij=(∂ijω,0), α_ij=N·H_ij, Z_ij=Q_N H_ij, F2=Σ|Z_ij|². All smooth coefficients regular even at ω=0. Distinguish normalized log regularizer ε>0 in ρ=|ω|²/Z. For W=b−B, b=log(1+ρ/ε), B=∫ρb, v=log(ρ+ε), use verified Z≥z_min>0 on the compact prefix where density diagnostics evaluated (e.g. P4 true growing record states). This is an actual prefix condition, not assumed positive floor on future energy or enstrophy. The original unnormalized F2 equation does not require Z>0.

Let Q3=sup||u||H³ finite, G(t)=||∇³ω||₂=(B4(t))^(1/2) ∈L²_t from §1. Then ω H²⊂L∞, ∇ω H¹⊂L6 and L4, Hess ω L²≤C Q3. Moreover
 ||H||₄²≤C Q3^(1/2)(Q3+G)^(3/2),
 ||H||₃≤C Q3^(1/2)(Q3+G)^(1/2).
Hence H L4² is integrable in time (G exponent 3/2). At a single time H3 alone does NOT yield H L4 or ∇H L2.

Exact ℒ=D_t−νΔ F2 terms as prior:
 ℒF2=2ΣZ·Q_N R−2Σα Z·ℒN+4νΣ_l,ij(Z·N_l)∂lα−2νΣ|∇Z|²,
 R_ij=(∂ijq−A_ki∂kjω−A_kj∂ikω−∂ij u_k∂kω,0).
On the compact prefix:
 - ||R||₂≤C Q3² (q=Sω H² algebra, A_mat∞, ∇²u and ∇ω in L3/L6), true full strain source. Thus source pairing ≤C Q3³.
 - ||∇N||₆,||∇N||₄≤C_a Q3. Material-diffusive direction ℒN=Q_N(q,0)/√r_*+ν|∇N|²N+2ν∇log√r_*·∇N has L² bound C_a(Q3²+lower), from q L² and ∇ω L4. Thus α Z·ℒN integral ≤C_a(Q3) ||H||₄², integrable.
 - ∂α=N·∂H+N_l·Z, hence ||∂α||₂≤G+C_a Q3||H||₃. The mixed projection term absolute integral ≤C||Z||₃||∇N||₆||∂α||₂≤C_a(Q3)(1+G^(3/2)), integrable.
 - ∇Z=Q_N∇H+(∇Q_N)H, hence ||∇Z||₂²≤C[G²+||∇N||₆²||H||₃²], integrable via L²_t H4. H3 snapshot alone does not determine it.
The complementary longitudinal α² equation has the same integrability; exact internal exchange cancels in sum and reconstructs actual |∇H|². Do not treat projection diffusion as extra independent reserve.

For centered W, from ρ H², z_min and ε, W bounded, ∆v,|∇v|²,g/(ρ+ε) bounded L²; B' bounded via exact −ν∫(2b'+ρb'')|∇ρ|²+2∫(b+ρb')g (b+ρb'≤2ρ/ε). Therefore actual weight migration
 ∫F2(D_t W+νΔW)=∫F2[2νΔv+ν|∇v|²+2g/(ρ+ε)−B']
is absolutely integrable in time: first terms pair F2 L²≤||H||₄², constant B' pairs F2 L¹≤C Q3². No integral of constant B' or ε over infinite volume is taken. Actual smooth masks add their real D_t,Δ,∇ terms, bounded on certified prefix if these derivatives have verified norms; spectral cutoff K' explicit as in prior moving-band law (cannot infer arbitrary variation from H3). Record monotone M gives finite variation on this compact bounded prefix, no reset.

These estimates justify integrated weak product identity as well: H∈L∞_t L²∩L²_t H¹ and H_t∈L²_t H^-1 by full PDE and bounded u, so Hilbert-space chain rule/mollification applies. Coefficient Q_N time derivative uses ω_t∈L² (u∞∇ω L², q L², νΔω L²), other products integrable as above; W time derivative similarly L² plus constant. Hence the weighted F2 functional has AC representative with exact signed integrated law. This is the precise H³ ENVELOPE plus NS-integrated-H4 sufficiency, not pointwise H3-only evaluation of each derivative or future uniformity.

## 3. Actual cumulative-source error from H1 and integrated H4 (not pointwise)

Let u be actual continuum solution, v a smooth Fourier center reconstruction over prefix, e=u−v. Suppose sup||e||H1≤δ1 verified, actual and center H³ envelopes and integrated H4 bounds as above (center explicit or separately verified). Interpolation yields
 E3²:=∫||e||H³²≤C δ1^(2/3) T^(1/3)(∫||e||H4²)^(2/3).
This is a time-integrated H³ ERROR bound, not pointwise. Comparing transverse F2 at identical time:
 |F2_integral(u)−F2_integral(v)|≤||H−H_v||₂(||H||₂+||H_v||₂)
       +C_a ||ω−ω_v||∞ ||H_v||₂²,
since A_a derivative bounded at fixed a_*. H³→ω H²→L∞, hence total time-integrated absolute error ≤C sqrt(T) E3. With verified z_min for both actual and center, normalized ρ differences L∞ and L¹ bounded by H³ error plus δ1 (Z normalization difference bounded from H1). W difference L∞ same by Lipschitz b at ε and B center. Thus signed actual time integral of V_h,⊥=(2ν²/Z)∫W F2 differs from center by at most
 C(Q3,V3,a,ε,z_min,ν)[sqrt(T) E3+T δ1].
This directly concerns cumulative signed regeneration contribution, not only raw F2 snapshot. Actual quadrature/moving-mask errors must also be certified. Analogous for full Hessian V_h. It does NOT directly give small error of H4 dissipation/∇Z derivative terms, which depend on actual H4 error, nor exact F2 at a prescribed endpoint. A small integrated H³ error only guarantees appropriate almost-everywhere or time-averaged information, not pointwise high norms.

## 4. A posteriori higher-error route if full H2 NS residual is verified

Let center v satisfy full projected NS with residual R, including all generated Fourier modes and tail. Then actual error e solves
 e_t−νΔe=−ℙ div(u⊗e+e⊗v)−R
(up to convention sign R, irrelevant to norm estimate). H³ energy paired after moving one derivative onto error gives product bound
 ||u⊗e+e⊗v||H³≤C(Q3+V3)||e||H³.
For residual pairing transfer one derivative: homogeneous <Λ³e,Λ³R>=<Λ⁴e,Λ²R> (inhomogeneous equivalent with lower terms retained). Thus
 E3_energy'+ν E4_energy≤Cν^-1(Q3+V3)^2 E3_energy+Cν^-1||R||H²²
(up to fixed lower-norm terms absorbed in coefficient on inhomogeneous norms).
Gronwall from actual original initial H³ error, including triangle inequality for true differences of adjacent numerical centers at every recentering, yields uniform H³ error and integrated H4 error over verified prefix. No artificial zeroing of historical error. This requires full H² norm of residual with actual higher modes/tail and initial H³, not merely original H1 certificate. Once verified, all above time-integrated signed F2 terms can be certified with higher derivative error using their explicit pairings, including actual migration and viscosity.

The geometric CORE positive/negative local signatures do not determine their full-history sign. This prefix certification can test actual cumulative higher-curvature source and deformation on the same intervals with validated errors; it is not a proof of uniform recurrence bound approaching arbitrary singular time. Constants depend on verified H1 prefix and fixed regularizers, and the original critical source remains open. GLOBAL REGULARITY — OPEN.
