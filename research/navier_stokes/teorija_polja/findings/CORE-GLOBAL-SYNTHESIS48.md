# GLOBAL SYNTHESIS48 — continuum projected strain and FOCUS47 independent scalar audit
14.12.2026. | 6.3 | R³ OPEN. Source main 6776c80f031ba8cfafc80ef4ac5daa586110469e. FOCUS47 source 3047a51bcf973b991f91fd5f7bcf60e6a277f090. New synthesis within DRNAS, not a novelty claim in the literature.

## Exact continuum relation
Smooth real divergence-free decaying fields on physical R³, ν>0. A=−Δ, N(w)=−Π[(w·∇)w], S=sym∇w, b=||∇w||₂, D=||Aw||₂, P=<Aw,N(w)>=∫ωᵀSω. Betchov follows by integrating tr((∇w)³) to zero and expanding ∇w=S+Ω: P=−4/3∫tr(S³). |tr(S³)|≤|S|³/√6, ||S||₂²=b²/2, ||∇S||₂²=D²/2.
With unitary Fourier transform, n=k/|k|, t=(I−nnᵀ)Mn, Π_k M=n⊗t+t⊗n is the orthogonal projection on compatible symmetric strain tensors, Π_k Ŝ_k=Ŝ_k. For symmetric traceless M, |Π_k M|²=2(|Mn|²−|nᵀMn|²). Angular second and fourth moments give mean |Π_k M|²=(2/5)|M|²; real and imaginary parts separately. Integrating radially yields ∫(λ²+|k|²)^(-3)|Π_k M|² dk=π²|M|²/(10λ³), λ>0.
T_z F=(λ²+|k|²)^(-3z/2) Π_k F̂. On Re z=0 its L²→L² norm ≤1; on Re z=1 Minkowski and the unitary Fourier prefactor bound L¹→L² by (80πλ³)^(-1/2). Three-lines interpolation at z=1/3, initially truncated frequency then density, bounds L^(3/2)→L² by (80πλ³)^(-1/6). Duality and Cauchy-Schwarz give ||S||₃≤[(λ²b²+D²)/2]^(1/2)(80πλ³)^(-1/6). Set λ=D/b for b>0; b=0 is the zero L² field. Thus
|P|≤ b^(3/2)D^(3/2)/(3√(30π)),
P−νD²≤b⁶/(691200π²ν³),
k_R(R)=R⁴/(691200π²ν³) for b≤R, by maximizing in D. Physical b=L^(3/2)/t, D=L^(1/2)/t, P=L³/t³, k_R=1/t. R³ Z=b²/2 obeys Z'≤Z³/(86400π²ν³), only a local majorant. Normalized T³ SELF45 has a lattice +1 shift and a different normalization; no Poincare transfer to R³.

## Conditional full-residual adapter
v_t=N(v)−νAv+f, div v=0, e=u−v, a=||e||₂,b=||∇e||₂,D=||Ae||₂. Exact e_t+νAe=DN(v)e+N(e)−f. Polarization yields <Ae,DN(v)e>=−4∫tr(S_v S_e²)−<Av,N(e)>; <Av,N(e)>=∫eᵀS_(Av)e. With g=||S_v||op,∞, ell=√(2/3)||S_v||F,∞, m=||S_(Av)||op,∞ and r_j=||∇^j f||₂:
(a²)'/2≤g a²+r₀a−νb²;
(b²)'/2≤(ell+k_R(R))b²+m a²+r₁b, b<R.
Use min(m a²,||Av||∞ a b) if both available. No duplicated viscosity, no Poincare. Requires full residual, initial error and whole-segment strict bootstrap; does not establish terminal χ⁻¹ exit. No concrete EXIT reference evaluated yet.
Independent exact controls: 512 angular, 4096 absorption, 24 Schwartz Gauss-curl fields (11 positive and 13 negative P), 16 mixed polarization fixtures, all passed. Max Gaussian ratio |P|/bound=.0474522788; not optimality, no time integration or independent expert review.

## FOCUS47 audit
Run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49249283688 : 4/4 success, previous 49249162653 setup failure. Four original ZIPs, CRC and ZIP/JSON SHA256 checked, support and endpoint chains, initial hash and carried a,b checked. 2526 accepted substeps, 7578 independent rational scalar checks (L²,H¹,Z' comparison using outward exp/phi), 0 violations under archived envelopes. Full Fourier residuals and phase enclosures not independently recomputed.
| support / activation | H¹ prefix /128 | Z'<0 prefix /128 | r₁ ratio on cells 35–46 |
|---|---:|---:|---:|
|4096/35|50.0625|49.375|.473325–.555075|
|3840/1|52.875|52.1875|.626940–.636838|
|4096/1|54.9375|54.1875|.560378–.571489|
Best through t=7325/3072; negative sign to 7225/3072. First failed H¹ cell 55 substep 16, sign cell 55 substep 4. Early support reduces r₁ by 42.85–43.96%; late activation has smaller local r₁ yet shorter prefix, supporting attention to carried error history, not isolated causality. Same initial data; not new independent holdout. Frozen 2/12; targeted full 6/12. H12 and donor closure open.
EXIT71 local sweep reproduced 3348 combinations, 2580 passes, 7020 vs 111024 formal terms under different tolerances; no terminal EXIT. Historical 2.03/2.22 chains not independently completed. FT31-I high remainder open; FT31-J sampled third reversal [9.1,9.2], F' spatial difference 39.7164%.

## Global synthesis
One primary dynamic u; pressure Poisson, S,ω, material gradient F_m derived; det F_m=1. E'=−2νZ, Z'=P−νJ, ρ=Z/E, Eρ'=P−ν||(A−ρI)u||² (E>0). Moments and local balances are derived diagnostics, not extra laws. Signed spectral work uses same N: B_K=<u,Uu>/2, Z_K=<u,(W−ρ_d U)u>/2, ρ_d=1/16, λ=(31/32)νK², Pρ=Z_K'+λ Z_K. By positive-excursion reduction in ACTION21, S_K is exactly the clipped endpoint sliding action [Z_K,+(t)−exp(−λ(t−s))Z_K,+(s)]_+/sup B over gaps ≤1/(νK²), with zero-donor convention. No duplicated source integration; still requires a genuine uniform bound. Threshold .116333... sufficient not universal. Duhamel/Gram, phase, pressure and lifetime concern the same operator and remainder. Finite or declining energy alone does not imply global regularity. Priorities: full R³ residual and terminal χ⁻¹; uniform high-scale S_K/FT31-I; H12 full donor and residual audit; independent convergent geometry validation.
Reviewed issue #416, RAW08, ACTION21, SELF45/FOCUS47 code, frozen 590-entry catalog, 40 recent runs and first PR page. VORTEX44 49242811470 active at check; no duplication. No new native solver or DNS execution. No direct dispatch exposed. Historical archive coverage incomplete. Original 2.6 preserved locally in cumulative parent. Local 6.3 PDF and reproduction archive; binaries not uploaded. No change to proof ledger. New GLOBAL_SYNTHESIS inventory is an orchestration aid, not proof admission.
