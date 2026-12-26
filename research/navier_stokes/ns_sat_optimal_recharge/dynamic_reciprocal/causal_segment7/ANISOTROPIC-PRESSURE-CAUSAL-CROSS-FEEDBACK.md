# Anisotropic pressure causal feedback: exact material Hessian, spectral-pair exchange, cross contraction

25 December 2026. **Exact anisotropic pressure evolution and orientation budget; local pressure flux plus complete moving-mask complement; uniform signed weighted pressure-variance response on the record-dependent exterior.** The unweighted critical outer R_rem remains open. Same fluid and existing 3/4 D3, no new physical dissipation.

## 1. Actual pressure from full unforced NS, not independently prescribed Hessian

Let G=∇u, S=sym G, Ω=skew G, K=∇²p, q_p=tr G², −Δp=q_p. All pressure is the actual R³ Poisson solution (or periodic mean-zero in numerical checks). Define ℒ=(∇²−IΔ/3)(−Δ)^−1, K⁰=ℒ q_p. For the material derivative D_t,
D_t G=−G²−K+νΔG,
D_t q_p=−2tr G³−2S:K+2νtr(GΔG).
Hence
(D_t−νΔ)q_p=F_q=−2tr G³−2S:K−2ν∑_i tr((∂_i G)²).
The final trace-square is not the positive Frobenius gradient norm; its sign is not presumed. Since ℒ commutes with Δ,
**(D_t−νΔ)K⁰=ℒ F_q+[u·∇,ℒ]q_p.**
The transport commutator is exact, required even for very weak ν. Equivalently differentiate the actual pressure Poisson equation:
−Δ D_t p = D_t q_p−Δu·∇p−2∑_i ∂_iu·∇∂_ip,
D_t K⁰=(∇²D_t p)⁰−(GᵀK+KG)⁰−∑_k(∂_kp)(∇²u_k)⁰.
All terms follow from full material differentiation. No local trace-only closure or pressure-off approximation. The two formulations agree and include pressure/deformation, transport and actual diffusion.

## 2. Coupled pair eigenvalues, orientation and negative contraction: what is a physical brake?

Use previous pair D=D₂, ρ,n,d, q=n·d (distinct from q_p), b=−q/ρ, X=δS, O=δΩ, T=X+O, Y=δK⁰. Let C=X:Y so actual pressure source of Γ=|T|²/2 is **−C**, not C. Anisotropic pressure acts only on relative symmetric deformation, not directly on the relative rotation norm (tr X=0, O:Y=0); all rotation/strain exchange cancels exactly as previously proved. Preserve it without separate absolute estimates.

Set A_s=δ(S²+Ω²)⁰, P_y=δ(ℒF_q+[u·∇,ℒ]q_p). Then
(D−νΔ_X)X=−A_s−Y,
(D−νΔ_X)Y=P_y.
For their signed contraction, exact product rule:
**(D−νΔ_X)C = −|Y|² − A_s:Y + X:P_y −2ν∑∂_{Xi}X:∂_{Xi}Y.**
Thus a growing negative pressure contribution (C increasing) does NOT follow from large |Y| alone: the explicit −|Y|² in DC actually opposes contraction growth; causal production P_y, nonlinear deformation correlation and diffusion/transport must jointly outweigh it. This identity distinguishes actual change of pressure strength/orientation from an imposed negative response. Along a material pair the additional +νΔ_X C must remain, with its sign. It also distinguishes a genuine delayed pressure response from an increase of normalized Θ due changing denominator.

For distinct eigenvalues λ_i,μ_j of symmetric trace-free X,Y, with unit eigenvectors e_i,f_j,
C=∑_{ij}λ_i μ_j (e_i·f_j)².
Dλ_i=e_iᵀ(DX)e_i, Dμ_j=f_jᵀ(DY)f_j; De_i=∑_{k≠i}e_k[e_kᵀ(DX)e_i]/(λ_i−λ_k), likewise Df_j. Differentiating (e_i·f_j)² retains the two true orientation terms. At repeated eigenvalues use spectral projectors on invariant subspaces or the nonsingular tensor identity for DC, not an assumption of a lower eigenvalue gap or bounded angular speed. For actual endpoint vorticity ξ=ω/|ω| where ω≠0,
D_t|ω|=|ω| ξᵀSξ+ν ξ·Δω,
D_t ξ=(I−ξξᵀ)Sξ+ν(I−ξξᵀ)Δω/|ω|.
At axes with zero vorticity no unit direction is defined. These formulas are exact causes of changes of eigenalignment; they imply no universal sign, turn or time delay.

## 3. Exact whole-X pressure flux; all amplitude interfaces and pressure-square compensation

For a fixed actual y write π=p(X+y/2)−p(X−y/2), T=∇_X δu with T_ij=∂_j δu_i. Since ∂_i T_ij=0,
**−C=−T:∇²_Xπ=−div_X(T∇_Xπ).**
Thus every local negative pressure contribution is a conservative spatial redistribution of relative gradient stock; whole-X pressure integral is exactly zero for each y. This does NOT mean pressure has no local effect or that it equals physical dissipation.

For any smooth mask η(t,X,y), including actual f'(B) amplitude masks, exact
(D−νΔ_X)(ηΓ)=η(N_self−C−V_Γ)+Γ(D−νΔ_X)η−2ν∇_Xη·∇_XΓ.
The pressure integral is ∫η(−C)=∫∇_Xη·T∇_Xπ. For η=f'(B), this is exactly ∫ f''(B) ∇_X B·T∇_Xπ. The complementary mask 1−η gives opposite flux; both material and common diffusion mask terms cancel exactly when summed. Include Dη and Δ_Xη, not just pressure flux; no new dissipation. A moving radial ζχ multiplies both equations with its actual transport and time terms. For a parabolic mask crossing or a hard level, use smooth approximations and retain their actual boundary distributions, not a naive crossing cancellation. The amplitude clip curvature has opposite signed terms in f and g as in the previous derivation. No claim that a weighted pressure mask is controlled simply because its sum with complement vanishes.

**New exact cross-contraction compensation at each y**: ∫_X C=0, and ∫_X∇X:∇Y=0 by integration by parts and the actual solenoidal field. Integrate the material cross equation in X, noting div of full pair drift is zero. Then
∫_X X:P_y = ∫_X(|Y|²+A_s:Y) + div_y∫_X d C.
This is a signed pressure-square/strain/transport identity; the large positive |Y|² is balanced by actual pressure evolution, deformation and flux. With radial annular ψ, last term becomes −∫∇_yψ·d C. No source is called an independent dissipative penalty. It is not a bound for unweighted local pressure.

**Relative pressure-variance isometry with the true radial transport**: Let z=δq_p and W_p=|Y|²/2−z²/3. At each translation y, ∫_X W_p=0 by ℒ*ℒ=(2/3)I, also for the corresponding X-gradient squares. Because ℒ commutes with translations, ∫_X Y:δℒF_q=(2/3)∫_X z δF_q. Subtract the relative q² and K⁰² balances to obtain
**∫_X Y:δ[u·∇,ℒ]q_p=div_y∫_X d W_p.**
This is a pressure-Hessian transport commutator accounting across actual radial bands without assuming local interactions. For adjacent shell cutoffs the corresponding transfer cancels with the exact opposite sign; no extra viscosity is created. For spatial masks the isometry no longer holds pointwise and complementary remainders must be kept. These exact pressure compensation relations are independent of any finite time high-frequency gate.

## 4. Uniform coupled signed pressure-variance action on the actual exterior, with explicit separate normalization

Prior known clocks ∫Z≤E0/ν, ∫A2/M²=P* finite, G1=||G||∞≤C_G Q² (record-dependent, not a bounded gradient assumption). ||q_p||₂≤G1√Z, ||q_p||∞≤G1², ||∇q_p||₂≤2G1√A2, ||K||₂=||q_p||₂. Use the same fixed annuli χ_j, supports [R_j/4,R_j], and actual monotone exterior selector ζ_j (nonzero only R_j Q>8r_c), so number active ≤C_N(1+L), and at motion 1/Q≤R_j/(8r_c). Constants C_s,Cχ,C_N as in previous note.

On each y, ∫_X |z δ(F_q nonvisc)|≤16 G1³ Z: ||z||₂≤2G1√Z, ||δ(−2trG³−2S:K)||₂≤8G1²√Z. Also ∫_X|z δ(F_q visc)|≤8ν G1² A2 using ||z||∞≤2G1² and L¹ gradient-square bounds. Use only after the actual source is assembled; neither a pointwise Hessian sign nor positive mixed viscosity is imposed. By isometry the **signed integrated X** Y:δℒ F_q has these same bounds times 2/3, NOT a pointwise L¹ estimate for the Riesz transform. True variance gradient loss ∫_X ν|∇Y|²≤(32/3)ν G1² A2. Both pressure-variance and q-variance endpoint shell stocks ≤C G1² Z. The exact commutator transfer from Section 3, together with radial transport, has magnitude after whole-X integration ≤C G1³ Z per shell (|d|/ρ≤G1). 

Take μ_p=Q^-6/(1+L), merely a diagnostic clock. Multiplying by the radial exterior kernel μ_p ζχρ^-3, all joined source, true weighted gradient loss, radial commutator and kernel flux sums have uniform signed prefix (and absolute values of the whole-X integrated source terms and radial-shell integrated commutator transfer):
∫∑ ≤ C [E0/ν+ν Z0² P*].
Indeed active count cancels (1+L)^−1, μ_p G1³≤C/(1+L), μ_p G1² A2≤C Q^-2 A2/(1+L). The normalization loss is explicitly [6+1/(1+L)]L′ times current weighted variance, whose sum ≤C Z0/Q. Its integral ≤C Z0. Actual moving ζ transfer similarly has sum ≤C Z0∑R_j/(8r_c), finite. Neither normalization nor compensated transport counts toward D3. The commutator is bounded only AFTER radial integration by parts of the signed whole-X flux, not by the y integral of the absolute whole-X commutator, nor by a pointwise-y absolute bound. The proof bounds a weighted pressure-variance action and its genuine computed gradient loss using existing energy and weighted palinstrophy; it cannot remove μ_p. In particular it does not bound arbitrary unweighted very short and high local pressure peaks.

## 5. Relation to the prior critical master and what the actual positive-H trace says

On the same ν=.001 positive H trajectory, full actual common gradient Γ measured at t=.3: Γ=13.61827, nonlinear source+45.5715, pressure−45.0469, true νδG:δΔG −.14296. At .3775: Γ=13.44998, nonlinear+48.9546, pressure−53.7882, viscosity−.18723. At .496: Γ=12.285339, nonlinear+49.327012, pressure−63.622786, viscosity−.278857, common loss+.023723637, diffusion−.25513305; Γ′−14.574631. From .3 to .496 absolute pressure contraction grew about1.4124-fold while nonlinear production only1.0824-fold, generating the observed gradient turn. The actual tracked axial pair is on reflection axes, so G diagonal there, relative skew zero and axes of X,Y fixed by symmetry (no inferred eigenvector rotation). Transverse gradients of relative skew can still contribute to common visc loss, do not set them to zero. At .496 S≈47.1377, H≈2.25762, both still rising; no stock or global H turn established. Actual same native field hashes reproduced, dt halved after CFL gate, ongoing. The numerical source values show the relative dominance, but equation for DC plus actual eigenvalues/pressure jerk are required to isolate its evolution further, not infer a universal pressure-growth law from two samples.

Full exact causal pressure/strain/rotation/square relations above keep the joint dynamics and opposite amplitude-masked pressure flux. Existing direct amplitude compression bound and weighted gradient action unaffected. But original R_rem includes the unweighted critical high-speed pressure source with velocity polarization (not identical to gradient-energy C), actual mixed visc and strong exterior compression. The uniform weighted pressure-variance estimate and local contraction observation do not prove an unweighted prefix of R_rem. Any use of masks in that remainder must preserve their pressure, diffusion and transport exchanges; do not claim new square, or spend 3/4 D3. None of the equations forces a later critical S or H turn or a universal time T.

Mathematical audit of previous constants/allocations: https://github.com/Frane12/DRNAS-GENESIS/commit/58fb751377085d27d8fb61c3d46080ba76ef2352. Companion 512 exact rational tensor checks for pressure trace, contraction material derivative, eigenalignment, mixed diffusion. No global proof.
