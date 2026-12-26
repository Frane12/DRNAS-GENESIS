# Fixed exterior pair shells: signed full traceless pressure storage closure
A new exact finite-shell closure of the STILL OPEN strong-source TRACELESS receiving component. This is a signed prefix bound through the whole same fluid history, not a bound for arbitrary independently chosen adverse time intervals. It is not uniform as the chosen finite set is enlarged toward zero radius and does not close the scalar mean.

## 1. Complete traceless receiver and exact signed stock
The original FULL-ENERGY-CHAIN-CRITICAL-ANGULAR-BRIDGE.md defines the full traceless matrix receiving multiplier M_j(k) from χ_j(y)|y|^-3(3nnᵀ−I)(1−cos(k·y)). Its angular mean is exactly zero, so T_j=M_j(D) is convolution by the negative even annular kernel (with the given Fourier convention), not an identity operator plus kernel. Keep this FULL traceless receiver for the following identity. Its kernel is smooth, compact annular, real symmetric and self-adjoint. For fixed physical dyadic r_j the L1 norm is uniformly bounded, and for derivative order m the kernel L² norm is bounded by C_m r_j^(-3/2-m), L∞ norm by C_m r_j^(-3-m).

With h(u)=|u|u (or the same fixed previously matched speed map of uniform bounded D²h, |h|≤C|u|², |Dh|≤C|u|), define F_j=⟨h(u),T_j u⟩. This is a bounded signed auxiliary correlation, not an added positive physical energy:
|F_j|≤||h||₁||T_j u||∞≤C r_j^-3/2 E^(3/2).
Do not give it a dissipation allocation. All identities below use the original full NS, no resetting. For g=∇p and Q_h(u)=Σ_i D²h(u)[∂_i u,∂_i u], the product and chain rules yield exactly
F_j' = P_j + C_j + V_j,
P_j=−⟨Dh(u)g,T_j u⟩−⟨h,T_j g⟩,
C_j=⟨h,u·∇T_j u⟩+⟨∇T_j h,u⊗u⟩,
V_j=ν[2⟨h,ΔT_j u⟩−⟨Q_h,T_j u⟩].
The first transport pairing follows by div u=0, and the second by self-adjoint T_j and integration by parts of div(u⊗u). The first diffusion pairing uses Dh(u)Δu=Δh−Q_h; integration by parts gives one ⟨h,ΔT_j u⟩, the second is the same. All signs retained; no pairing with D3. At velocity zeros h has bounded weak Hessian and the identity follows by the same smooth approximations as the previous full speed map chain rule. If another map has independent explicit time-dependence, its temporal derivative must be included; no such map is claimed here.

## 2. Finite prefix bound on every fixed physical shell
Using ||T_j u||∞≤C r_j^-3/2√E, ||∇T_j u||∞≤C r_j^-5/2√E, ||ΔT_j u||∞≤C r_j^-7/2√E, ||∇T_j h||∞≤C r_j^-4 E, and ||u||₃³≤C E^(3/4) Z^(3/4), ||Q_h||₁≤C Z, gives
|C_j|≤C[r_j^-5/2 E^(5/4)Z^(3/4)+r_j^-4 E²],
|V_j|≤Cν[r_j^-7/2 E^(3/2)+r_j^-3/2√E Z].
All are integrable uniformly to any finite T on every fixed j, since ∫Z≤E0/ν and ∫Z^(3/4)≤T^(1/4)(E0/ν)^(3/4). The explicit norm constants are allowed to depend on a fixed shell radius; no dependence on Q, reactive history, D3 or resolution.

The original exterior selector is ζ_j=1−θ(R_j/R_new), with R_new=r0 Q^-2 and θ nonincreasing smooth, as defined in PRESSURE-VISCOSITY-COMPRESSION-RADIAL-LEDGER.md. For fixed j and monotone running Q, 0≤ζ_j≤1 is nondecreasing (any fixed shell-only coefficients remain fixed). Its variation on any prefix is ≤1. Stieltjes integration,
∫₀ᵗ ζ_j P_j = [ζ_j F_j]₀ᵗ−∫_(0,t) F_j dζ_j−∫₀ᵗ ζ_j(C_j+V_j),
proves a uniform two-sided signed prefix bound including its moving exterior boundary. The original force factor 2c/3 (and fixed annular factors) is retained. No assumption of monotonicity of F_j, pressure, or the fluid. This does not give a bound on ∫|P_j| or ∫ over arbitrary disconnected adverse epochs, since their time selectors may have unbounded variation.

## 3. Exact subtraction into the actual still-open allocation
This identity was proved for the full input-pressure and full traceless receiver; no time-varying frequency projection was differentiated. Subtract the old excluded low-pressure input on this shell, then the old extreme high traceless receiving piece on the retained high-pressure input, then the previously allocated far-source and seven new anchored source subdivisions on the remaining receiving pieces. These are exact linear decompositions of the very same ζ_j weighted pressure; their uniform absolute actions were previously bounded. In particular for the fixed low PRESSURE cutoff k_j=k0 (r0/r_j)^(1/6), Fourier bound ||g_lo||∞≤C E k_j^4 follows from velocity stress L1 and the order-one multiplier truncated at k_j. Since ||Dh(u)T_j u||₁≤CE and ||T_j h||₁≤CE (L1 convolution bound here is for full smooth T_j, not a sharp projection), the full receiver pairing with g_lo is finite even on this fixed shell directly. The old high traceless receiving part is the previously closed high-input piece, including its exact time-dependent mask; this is subtracted algebraically, never differentiated. The prior anchored source allocations are made only on the remaining low/intermediate traceless receiver, so their telescopic sum plus its surviving strong source equals the exact original retained component.

Consequently the only NEW allocation is the signed full-prefix integral of the actual remaining (Kμ_Rc−Kμ_Lad) χ_s δ_z u_i δ_z u_j source in the retained traceless receiving functional, on any specified finite set of original exterior annuli. Old pieces are used to isolate the difference, not allocated again. This remains true if the adverse set has infinitely many components: no division into adverse episodes is needed, and opposite signs across all phases are preserved exactly.

## 4. Limitation and ledger
For a predetermined finite J_0, sum only j≤J_0 within the actual original exterior shell set. Constants generally grow as r_(J_0)^-4. The proof does not give a uniform bound when J_0 increases with Q or as radii go to zero. Do not select J_0(t) after this estimate without a new moving-boundary and terminal-stock proof. The actual scalar mean is not smoothing (its constant multiplier is precisely why the old local pressure identity could spend D3 twice); no scalar mean claim here. Other variable-center pressure terms, geometric and mixed terms unchanged. The strong compact traceless source in the remaining arbitrarily small shells and all still-open scalar source remain open. No global proof; ¾D3 untouched.