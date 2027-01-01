# Objective 3D principal shape and rotation, not coordinate signs
2027-01-01. Same exact 3D four-carrier full NS control from f86b8aa3. R³ identities on regular prefixes; periodic numerical/control examples explicitly separated. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## Exact matrix evolution and invariant interpretation
Q=½∫AAᵀ with A=∇u, trace Z. Let Q'=N_Q+P_Q−νD_Q, with the three matrices given in SIGNED_3D_RESULTANT_COMPONENTS_AND_CONCENTRATION. All symmetric; global tr P_Q=0 but P_Q need not commute with Q. Set B=Q/Z if Z>0. Then B'=(Q'−B tr Q')/Z. Its eigenvalues are shares of the gradient energy in principal *velocity component* directions, not pointwise strain eigenvalues or material vortex axes. For simple eigenvalues λ_i of any smooth symmetric Q, eigenvectors e_i may be chosen locally differentiable:
 λ_i'=e_iᵀQ'e_i,
 e_k·e_i'= (e_kᵀQ'e_i)/(λ_i−λ_k), k≠i.
Thus diagonal entries in the actual eigenframe change spectral shares; off-diagonal entries change directions. No estimate with inverse spectral gap should be applied across degeneracy. At equal eigenvalues use eigenvalues of the restriction of Q' to their eigenspace for one-sided splits, or exact invariant equations below. Whole eigenspace projection is meaningful through multiplicity when separated from other spectra.

Gap-free identity: for normalized B, H=B−I/3, and I₂=tr B²,
 I₂' = 2⟨B,Q'⟩/Z−2I₂ tr Q'/Z = 2⟨H,B'⟩.
For I₃=tr B³, I₃'=3tr(B² B'). Tr B=1 always; pressure channel contributes 2⟨B,P_Q⟩/Z to I₂'. No universal sign. The trace-free commutator corresponding to a rotating frame contributes zero to these invariants but not to individual off-diagonal dynamics. Use the same on local weighted C_r from f86b8aa3, with actual radius, pressure, transport, diffusion and all mask terms. At nonsmooth switching of active maximum, weighted matrix can jump even while trace F is continuous; record the actual spatial selection jump, rather than differentiating a fictitious material center. If desired, avoid switching by retaining all active matrices, or follow a genuinely material center with its own weight balance.

## Exact nonplanar witness: same data, different interpretation
For the sign-reversed initial field −u of f86b8aa3, ν=1/100, averages over T³:
 Q=(1/4)[[6,−1,−2],[−1,6,−2],[−2,−2,2]], Z=7/2.
 The exact source matrices before sign reversal are
 P_Q=[[-1/2,0,-1/2],[0,0,1/4],[-1/2,1/4,1/2]];
 N_Q=[[1/4,3/8,-1/8],[3/8,-1/2,0],[-1/8,0,0]];
 D_Q=[[7,-5/2,-2],[-5/2,7,-2],[-2,-2,2]].
These rational averages follow from the finite Fourier modes and were independently evaluated on a 12³ alias-free trigonometric quadrature. After reversal Q'=−P_Q−N_Q−D_Q/100; Cartesian diagonal rates (.18,.43,−.52), sum .09. Q's ordered simple eigenvalues are 7/4,(7+sqrt(41))/8,(7−sqrt(41))/8. First eigenvector (1,−1,0)/sqrt(2); other two in plane spanned by (1,1,0)/sqrt(2) and (0,0,1), obtained by diagonalizing [[5/4,−sqrt(2)/2],[-sqrt(2)/2,1/2]]. In this orthonormal eigenframe:
 pressure rates (+.25,−.105478279764,−.144521720236);
 nonlinear rates (+.5,−.261652041653,+.011652041653);
 viscosity (−.095,−.063344317973,−.001655682027);
 total eigenvalue rates (+.655,−.430474639389,−.134525360611).
Only ONE actual principal direction grows, despite two fixed Cartesian rows growing. All three are needed. Off-diagonal Q' in this frame: (12)=−.426060079139, (13)=+.465736308402, (23)=+.347307149505; despite small trace net growth the principal directions rotate (e₂·e₁'≈−5.71054 in time units). Signs of off-diagonals depend on eigenvector sign convention; their physical directional coupling does not vanish. Principal normalized shares derivative (+.174285714286,−.135301745758,−.038983968528), sum zero. I₂=.479591836735, derivative +.043090379009 = pressure +.040816326531, nonlinear +.002915451895, viscosity −.000641399417. The pressure term in this example is a strong *anisotropizing* redistribution despite globally neutral pressure trace. Reversing the initial velocity reverses the P_Q numerator while Q is unchanged, so there cannot be a universal pressure isotropization sign. The strict-sign local full-R³ cutoff approximation in f86b8aa3 applies to the whole finite covariance matrices and simple eigenvalues; it preserves strict signs with practically negligible envelope boundary and a suitable positive ν. These are instantaneous local NS derivatives, not a proof of long-time directional monotonicity.

## Physical interpretation
A rising scalar enstrophy is only the net change. The full 3D dynamics can concentrate growth into a single covariance direction while depleting two others, and can rotate the preferred direction with no directly attributable trace change. This is a credible mechanism to measure before and during jojo reversals and donor handoffs, not a universal fixed sequence. Need actual signed time integral of full pressure and strain along the same evolving material zones and rank-stable spectral projectors, with all returns. No new energy reserve or scalar closure assumed.
