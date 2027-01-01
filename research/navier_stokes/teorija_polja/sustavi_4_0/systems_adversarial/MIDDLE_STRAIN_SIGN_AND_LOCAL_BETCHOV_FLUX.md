# Middle strain, three-direction resultant and exact local Betchov flux
2027-01-01. Same full smooth unforced finite-energy R³ incompressible NS, ν>0. Periodic exact control only where specified. ¾D₃ untouched. GLOBAL REGULARITY OPEN. Connect bf32d630, 349b5f57, 3265f8d1 and actual material zones.

## 1. Pointwise difference between local vortex stretching and global middle-strain production
A_ij=∂_j u_i, S=sym A, O=skew A, ω=curl u, q=tr A²=−∆p. Order λ₁≤λ₂≤λ₃, sum zero. With P_ω=ωᵀSω,
 P_ω = Σ_i λ_i w_i²,
 tr A³ = tr S³+(3/4)P_ω = 3 det S+(3/4)P_ω.
Set C=−4det S=4λ₂(−λ₁λ₃)=2λ₂(|S|²−2λ₂²). This is signed middle-strain production representation, not local omega energy in one component. The pointwise difference is
 P_ω−C=(4/3)tr A³.
Exact divergence: ∂_i(A²)_ij=(1/2)∂_j tr A², since ∂_i A_ik=0 and ∂_i A_kj=∂_j A_ki. With B=A²−(q/2)I, ∂_i B_ij=0 and B_ij∂_i u_j=tr A³. Thus
 P_ω = C + (4/3)div[B(u−c)]
for any spatially constant c, even time-dependent. No rigid drift is charged as extra production. The flux representation is an exact algebraic redistribution of the nonlinear term; **not** an independent kinetic energy stock or uniquely defined physical transport path. Integrating over the entire fluid gives Betchov's familiar P=∫C, using sufficient decay (or periodicity). This is why the *global* signed contribution is controlled by the middle eigenvalue with both extreme eigenvalues as weights, but the sign of a local C does NOT prescribe local P_ω.

## 2. One full scalar balance, all four material zones
Let e_ω=|ω|²/2. Rewrite the actual vorticity balance exactly as
 ∂_t e_ω+div(u e_ω−ν∇e_ω−(4/3)B(u−c))=C−ν|∇ω|².
For any smooth χ(t,x),
 d/dt ∫χ e_ω=∫χ(C−ν|∇ω|²)+∫e_ω D_tχ+ν∫e_ω ∆χ−(4/3)∫∇χ·B(u−c).
With material marker m, D_t m=0, activity mask b, use same four χ=(mb,m(1−b),(1−m)b,(1−m)(1−b)) from de7c6348. The sum of recruitment and boundary terms vanishes exactly. Each nonzero zone term depends on neighbors and actual geometry. It may have either sign. Keep all four zones; no extra reserve, no separate reuse of an already counted source. This divergence term is distinct from the antisymmetric strain-frame J exchanges; the latter rearrange directions at a point and sum zero, whereas this representation rearranges local spatial production accounting.

On an actual completed enstrophy doubling R→2R:
 ∫_{I_j} [4/Z ∫λ₂(−λ₁λ₃)−ν||∇ω||₂²/Z] dt = log 2,
including all decreases/returns. Full pressure remains in the evolution of S, not removed merely because it does not explicitly enter this global instantaneous identity. This is a shared signed quantity to connect with physical regeneration of the middle strain. Conditional simple classes: a full path with λ₂≤0 everywhere beyond some time cannot generate another higher record; if ∫||λ₂^+||∞ finite before a hypothetical finite T, P≤2||λ₂^+||∞ Z gives enstrophy control. These are trajectory criteria, not verified coverage of arbitrary initial data.

## 3. Full pressure changes the middle-strain scalar via a different local mechanism
For tracefree symmetric 3×3 S, cof S=S²−|S|² I/2 and cof S:S²=0 (tr S⁴=(tr S²)²/2). Also cof S:O²=|Sω|²/4, using O²=(ωωᵀ−|ω|²I)/4. From genuine D_t S=−S²−O²−H+ν∆S, H=∇²p:
 D_t C=|Sω|²+4 cof S:H−4ν cof S:∆S.
This identity is polynomial and gap-free; full pressure trace remains essential because cof S is not tracefree. Contrast D_t P_ω=|Sω|²−ω·Hω+ν(2∆ω·Sω+ω·∆Sω). The difference is precisely the evolution of the local Betchov divergence; not an unexplained additional source. Viscosity and pressure carry both representations. Both signs can coexist within the same field.

## 4. Exact control, local sign mismatch in the previously used genuine 3-coordinate field
Use u=(cos(y+z)+sin(x+y+z)+sin z, cos x+cos(y+z)−sin(x+y+z),−cos(y+z)). At the point (π/2,π/2,π), exact
 A=[[1,2,1],[-2,0,0],[0,-1,-1]],
 S=[[1,0,1/2],[0,0,-1/2],[1/2,-1/2,-1]],
 ω=(−1,1,−4).
 P_ω=−7 while C=−4det S=+1 and tr A³=−6, so exact signed divergence difference −8. A positive middle-strain production proxy locally coexists with negative actual vortex stretching. At (π/2,3π/2,0) on same field, P_ω=+9, C=+1, divergence difference +8. These are legal instantaneous local states of the same initial periodic full NS field, not two separately tuned pressure fields. The sign of C is not a local verdict.
At first point H=[[22/9,5/9,5/9],[5/9,16/9,16/9],[5/9,16/9,16/9]], trace 6, q=−6. Actual pressure effect on D_t P_ω is −196/9, while effect on D_t C is −16/3. These are two representations with linked spatial redistribution, not different pressures. Both exact from the canonical p of f86b8aa3. Broad compact curl cutoffs preserve strict local signs on legal R³ data (local jets exact, H perturbation O(L^-2)).

## Status
DOKAZANO: exact gap-free local-to-global relation and all material-zone boundary terms, stationary-drift neutrality, distinct pressure responses, strict legal local sign mismatch. The scalar global Betchov identity itself classical; the explicit signed 3D zone coupling is the research connection here. NUMERIČKI separate temporal controls in 3265f8d1. OTVORENO: how the same fluid regenerates the signed C and its true neighborhood flux through infinitely many records; neither instantaneous middle-strain signs nor one point's J ledger close A/B. ¾D₃ untouched.
