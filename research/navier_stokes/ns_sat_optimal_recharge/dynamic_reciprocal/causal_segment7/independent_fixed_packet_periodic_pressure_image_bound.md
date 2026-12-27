# Fixed compact packet: separate initial pressure periodic-image error from localization
 
This additive independent bound concerns a *fixed* actual compact smooth divergence-free R³ packet u (e.g. original failed localization unchanged), not the varying-L asymptotic envelope. It is an initial continuum comparison; no future periodic-to-R³ evolution. No numerical finite sign certified, no reserve debit.
 
Choose Euclidean support radius R_s containing actual u, Reynolds tensor R=u⊗u, vorticity and derivatives. Box half side B with B≥2R_s. The periodic extension u_B of the same packet by shifts 2Bn is smooth solenoidal and has disjoint support copies. Its local q², Z and actual initial derivative integrals over box exactly equal the whole-space compact packet values excluding pressure images; no spatial discretization yet.
 
Whole-space canonical Hessian H=∇²L^-1 ∂i∂jRij=M(D)R with M(k)=k_a k_b k_i k_j/|k|², M(0)=0. Outside support it is convolution against fourth derivative of Newton potential G=1/(4π|x|). For r≠0:
∂abcd |x|^-1 =105 x_a x_b x_c x_d/|x|^9 −15 Σ_six δ_ab x_c x_d/|x|^7 +3 Σ_three δ_ab δ_cd/|x|^5.
Thus each entry absolute≤(105+6·15+3·3)|x|^-5=204|x|^-5. Rank4 Frobenius bound ≤9·204/(4π)|x|^-5=1836/(4π)|x|^-5 for ∂⁴G. Contract actual stress |u⊗u|F=|u|²; far Hess norm ≤1836/(4π)∫|u(y)|²/|x−y|^5 dy. Smooth near region and integrable far tail imply H∈L1. Mean Fourier coefficient zero by direct M(0)=0 and bounded stress transform, not assumed pressure zero mean at infinity.
 
Periodic Hessian equals exact periodization H_B(x)=Σ_{n∈Z³} H(x+2Bn) in L1(box) and pointwise on packet support. Far series absolutely uniformly convergent there; Fourier coefficients by Fubini equal whole-space transform at discrete lattice points times convention, and canonical periodic Hessian multiplier M has same nonzero symbol and zero mode. Hence for x,y from actual support, n≠0:
|x−y+2Bn|≥2B|n|−2R_s≥B|n|.
Therefore
||H_B−H||_{L∞(support),F} ≤(1836/(4π)) U B^-5 Σ_{n≠0}|n|^-5.
Using sup-norm lattice shells count 24m²+2 and |n|≥m, Σ≤24ζ(3)+2ζ(5)≤24(1+1/2)+2(1+1/4)=77/2. One explicit conservative constant C_img=(1836/(4π))(77/2).
 
Normalized initial pressure contraction difference:
|−∫_box ω_B H_B ω_B/Z +∫_{R³} ω H ω/Z|≤C_img U B^-5,
since ω support inside original packet and ∫|ω|²/Z=1. This is a true domain-image bound for actual fixed smooth packet before FFT/alias; no sign assumption. For cube support radius R_cube one may use R_s=√3 R_cube, so geometric condition B≥2√3 R_cube; more refined norm geometry possible, never assume B condition for original failed boxes unless checked.
 
At any fixed such B, continuum periodic exact u_B can be approximated by sufficiently resolved Fourier coefficients; smoothness gives arbitrarily high-power lattice tails, and actual pseudospectral interpolation/dealiasing error needs separate controlled bounds for sampled vector potential/curl, q/Z and pressure source. Mesh refinement at fixed B isolates numerical error. Domain enlargement at fixed physical θ,a isolates image term; changing L or taper changes packet and is a distinct preparation comparison (independent7089a388...). Do not claim finite sign based on this bound until actual U, B and numerical tail error evaluated; constant deliberately conservative.
 
This does not transfer later pressure jets automatically: time-dependent stress may no longer compact and passive split nonlocal. Requires actual separate tail bounds. GLOBAL REGULARITY OPEN, no J_E/A,¾D3.
