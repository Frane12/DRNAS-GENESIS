# RAW-PERMUTATION-BRIDGE16 — unified multiplier, Betchov bridge and complete polarization
14.12.2026. Smooth real solenoidal unforced NS on R³ (sufficient decay and integrability) or T³. R³ OPEN. No bibliographic novelty claim.

## Exact identities
A=∇u, S=sym A, Ω=skew A, ω=curl u. Integration by parts and div u=0 give ∫tr(A³)=0 (integrate one derivative, exchange the two remaining dummy indices, integrate again, giving the negative of the same integral). Expanding trace gives tr(A³)=tr(S³)+3tr(SΩ²), Ω²=(ωωᵀ−|ω|²I)/4. Hence P=−4/3∫tr(S³)=−4∫det S, using trace S=0. Differentiate along NS: P'=J+νK with independent strain representation
J=4∫tr[S²(S²+Ω²+H_p)], K=8 Σ_j∫tr[S(∂_j S)²].
Equating to SIGNED-GEOMETRY15 gives the exact pressure bridge
∫[2(tr S²)²−|ω|² tr S²+(4S²+ωωᵀ):H_p]=0.
Use tr S⁴=(tr S²)²/2. Neither pressure term nor J has universal sign established here.

For a real self-adjoint fixed scalar Fourier multiplier W, let B(a,b)=−Π[(a·∇)b], N=B(u,u), M_W=⟨u,Wu⟩/2, C_W=⟨Wu,N⟩. Then M_W'=C_W−ν⟨Wu,−Δu⟩ and
C_W'=J_W+νK_W,
J_W=⟨WN,N⟩+⟨Wu,B(N,u)+B(u,N)⟩,
K_W=⟨WΔu,N⟩+⟨Wu,B(Δu,u)+B(u,Δu)⟩.
For W=I C,J,K vanish; for W=−Δ recover P,J,K; W=Λ, Λ⁴ and fixed band masks give other balances. Moving W adds explicit Wdot terms to both differentiated functionals, with no omission of mobility/cut terms. In particular Wdot may depend on u; do not identify global J_W with the separately masked primitive S4 of MOVING-CLOCK14. If W is an adaptive function of the whole u, fixed-W polarization is applied at frozen parameters only.

For each closed triad k_i+k_j+k_l=0, complex bilinear transverse amplitudes, T_ijl=(k_j·v_i)(v_j·v_l), T_ijl=−T_ilj. Thus sum over S3 T=0 and Σ w_l T=1/2 Σ(w_l−w_j)T for any real radial weight w. Multiplication by the common Fourier phase and integration recover weighted work with consistent normalization. This is the RAW-TRIAD-KERNEL08 pairing principle. Each cubic monomial has viscous clock νΣ|k_i|², symmetric under all six permutations; the same for any homogeneous n-leg product. Duhamel retains the signed sources and rates, not a single exponential over a signed mixture.

General homogeneous n-linear insertion tensor T_n has unique symmetric polarization (1/n!)Σ_{σ∈S_n} T_n(v_{σ1},...,v_{σn}), equivalent to the signed 2^n polarization formula (1/(2^n n!))Σ_{ε∈{−1,1}^n}(∏ε_i) F(Σ ε_i v_i). Valid for multilinear tensors at frozen weights, not arbitrary state-dependent filters. This symmetrizes complete tensor, not individual noncommuting B slots. n=3,4,5,6 permits 6,24,120,720 external permutations, not an assertion that all provide independent identities or that every higher order was tested. Quartic J_W insertion tensor: ⟨WB(v1,v2),B(v3,v4)⟩+⟨Wv1,B(B(v2,v3),v4)+B(v2,B(v3,v4))⟩. Full symmetrization connects SIGNED-GEOMETRY15 to TRIAD-DYNAMICS09 and QUARTET-MIXED12; different multiplier/primitive symbols remain distinct.

## Executed independent local audit
Seed 41616, 5000 integer closed triads with transverse integer amplitudes and bounded integers (no overflow), six permutations each, exact sign and weighted pairing. 12 random real solenoidal 16³ periodic snapshots with component support ≤2, normalized E=1, full quadratic outputs, independent pressure Hessian and strain computations. Four weights I, Λ², Λ⁴, Λ. At first field four independent arguments per weight: complete 24 external permutations versus 16-term signed polarization. Maximum combined absolute residual 1.4210854715202004e−14. J positive in 12/12, no universal sign inference. First execution JSON serialization of np.int64 failed; fixed serialization, reran successfully. No new time evolution or continuum certificate. Local check.py and result.json retained. CORE plan: parallel independent seeds, signed triad symmetry, 24/120/720 polarization on exact integer tensors, full NS tangent replay, negative controls and moving-cut differentiation; no inference from sampled positivity, no duplicate viscosity budget. Seek signed joint remaining-work bound. R³ OPEN.
