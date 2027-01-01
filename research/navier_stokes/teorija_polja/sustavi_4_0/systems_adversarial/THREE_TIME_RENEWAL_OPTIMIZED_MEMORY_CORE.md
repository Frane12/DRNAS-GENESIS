# CORE audit: three-time full-fluid renewal, shared spatial overlap and optimized memory
2027-01-01. Independent audit of Frane's attachment tri-smjera.html, compared with main 170445bf. Full smooth unforced incompressible R³ NS with ν>0; all actual returns retained. GLOBAL REGULARITY OPEN. ¾D₃ untouched.

## 1. Algebra and constants (DOKAZANO)
A=∇u, S=sym A, O=skew A, ω=curl u, F=Sω, H=∇²p, L=∂t+u·∇−νΔ. LS=−S²−O²−H, Lω=F; Oω=0 and the parabolic product rule give LF=G=−Hω−2νΣ(∂k S)∂kω. This is the G of the attachment, NOT gradient part (I−Π)F of 170445bf. For a PSD spectral partition B_i summing to I, Σ⟨B_iF,G⟩=⟨F,G⟩; differentiation of individual stored amounts requires moving-projector terms. Group eigenvalue collisions. Q'/2+ν||∇F||²=⟨F,G⟩. No independent sign on individual viscosity contributions.

At final ascent [a,b] of a complete first-hit record R→2R, δ=b−a, D=ν∫_a^b||∆u||², ∫P=R+D, Z∈[R,2R]. Before b, Z≤2R. Betchov by Piola: p_ω−C=4det A=(4/3)div[(cof A)^T u], C=−4det S. Since C≤2λ₂⁺|S|² (when λ₂≥0 use −λ₁λ₃≤|S|²/2; when λ₂<0, C≤0), and P=∫C, P≤2√(ZY), Y=∫(λ₂⁺)²|S|². Also P≤√(2Z Q_+) by discarding nonpositive stretching and CS; Q_+ uses positive eigenvalues only. Therefore some common time (or a limiting maximizer) has Q_+≥(R+D)²/(4Rδ²), Y≥(R+D)²/(8Rδ²). These are not a claim about the same point or the same eigenvector.

Pressure Hessian: q=tr A²=|S|²−|ω|²/2, ∫|q|≤2Z, H=pv(J*q)−qI/3, J=(3nnᵀ−I)/(4π|z|³), ||J||op=1/(2π|z|³). Shell angular mean vanishes, only degree 2 spherical harmonics contribute; subtracting q(x) in the near PV is legitimate. H_far≤2R/(πd³) on the extended window. The trace is retained and both signs permitted.

For the normalized ball convolution, ||∇1_{B_d}/|B_d|||_TV=3/d and ||cof A||_F≤|A|²/√3. By Sobolev with the nonoptimal constant 1 and interpolation ||A||_{12/5}≤||A||₂^{3/4}||∇A||₂^{1/4},
||bar p−bar C||₁≤4/(√3 d)(4R)^{5/4}||∆u||₂^{1/2}.
Hölder in time then maximization y^{1/4}/(1+y) at y=1/3, y=D/R, yield
∫_a^b||bar p−bar C||₁/(R+D)≤4^{5/4}3^{1/4} r_s/d,
r_s=(R²δ³/ν)^{1/4}.
Hence for d≥8r_s, ∫∫ min(bar p,bar C)≥(1−4^{5/4}3^{1/4}/16)(R+D)=0.53469757044895...(R+D). The positive part is at least this. Same balls / same times after averaging, not necessarily common point, particle, selected core, or common volume fraction.

## 2. New adjustable-memory version; improved threshold (DOKAZANO)
Take h>0 fixed and c=a−hδ≥0; for every late completed record c≥0 since δ≤m_j/R_j→0 and b→T>0. Let U(t,s) be the actual scalar advection-diffusion evolution acting componentwise, L² contractive (not necessarily preserving solenoidality). Two Duhamel steps with the exact semigroup give
 ω(t)=U(t,c)[ω(c)+(t−c)F(c)]+∫_c^t(t−s)U(t,s)G(s)ds.
Set
 ω(b)−(1+1/h)U(b,a)ω(a)+(1/h)U(b,c)ω(c)=∫_c^b K_h(s)U(b,s)G(s)ds,
 K_h=(s−c)/h on [c,a], b−s on [a,b], ∫K_h=(h+1)δ²/2.
With W_b=2√R and Ψ=U(b,s)*ω(b)/W_b, normalized signed work T_h(g)=W_b^{-1}∫K_h⟨Ψ,g⟩. Since ||ω(a)||/W_b=1/√2, ||ω(c)||/W_b≤1,
 T_h(G)≥γ_h:=1−1/√2−(1+1/√2)/h.
This eliminates the inherited F(c), not the preceding history of the same drift and source. No Galerkin-only assumption. Retain all actual signs.

For d=8max{r_s,r_p}, r_p=(Rδ²)^{1/3}, |T_h(g_far)|≤(h+1)/(512π), since ||Ψ||≤1, ||ω(s)||≤W_b. Therefore
 T_h(G_near+G_mixed)≥γ_h−(h+1)/(512π).
At h=8: 0.07390958019705966, reproducing the attachment.
At h=12: **0.14255223342735493** with 13δ memory, same d and same overlap bound.
This is nearly twice the original signed lower bound, but longer memory; compare like with like. To compare per unit kernel mass, maximize [γ_h/(h+1)−1/(512π)]; differentiating gives
 h_*=[b₀+√(b₀²+a₀b₀)]/a₀=12.13707118454...,
 a₀=1−1/√2, b₀=1+1/√2.
At h=12, lower bound per (h+1) is 0.0109655564 (h=8: 0.0082121756). No assertion that longer windows monotonically improve actual physical work. h fixed. A natural stronger pointwise necessary condition is ess sup ||G_near+G_mixed||₂≥2W_b[γ_h−(h+1)/(512π)]/[(h+1)δ²].
If d enlarged by (1+j)^β, β>1/3, far normalized errors are summable for either branch and d→0 since r_p³≤m_j²/R, r_s⁴≤m_j³/(νR). Keep same d in the spatial overlap estimate; its coefficient only improves. No assumption of identical selected material core.

## 3. Window overlaps rigorously controlled where justified
In A, sup X_j≤M, δ_j≤M ν³/R_j². The already proven classical comparison Z'≤Z³/(2^19ν³) yields each complete record length ≥196608 ν³/R_i² (even with returns). For any extended window [c_j,b_j] intersecting record I_i with i≤j−2, b_j−t_{i+1}≥|I_{i+1}|≥196608 ν³/R_{i+1}², yet b_j−c_j=(h+1)δ_j≤(h+1)Mν³/R_j². Hence 4^{j−i−1}≤(h+1)M/196608. Each A window crosses only a bounded number of earlier records (depending on h,M) and overlap multiplicity is uniformly bounded, except endpoints of zero measure. Thus integrable nonnegative physical densities can be summed across A windows at finite multiplicity, not disjointness. In B, this uniform proof fails; nevertheless c_j→T so a recursively chosen infinite subsequence of extended windows is disjoint. A positive signed lower bound on each such window does NOT itself give contradiction; an independent finite upper bound is required. Sparse-subsequence arguments must not be used to replace required long-block density in B.

## 4. Physical meaning and connection to 170445bf
The three-time combination tests the actual *fresh acceleration of vorticity*: the old transported ω(c) and linear-in-time F(c) contribution are algebraically removed. The near trace, near angular quadrupole, and mixed viscous term must together do positive signed terminal work. Partition at source time into three eigenspaces (and four actual material masks χ_a summing to 1): Σ_{a,i,ℓ}T_h(χ_a B_i g_ℓ)=T_h(G_near+G_mixed). This retains exactly the same fluid; the successful source row and receiver need not match. At receiver time the attachment's weighted square follows by CS with B_i^{1/2}; zero weights give zero pairing. Source and terminal decomposition differ because the drift transports orientations, plus diffusion. There is NO assertion the overlap in §1 occurs on the same core as positive T_h or that two lower bounds are independent energy costs. 170445bf's solenoidal usable F and gradient-to-solenoidal exchange are distinct from this test: Π does not commute with U(t,s), so deleting gradient forces here is invalid. The next physical target is a genuine bound on near quadrupole regeneration and signed exchange through the same actual adjoint, across A bounded-overlap or B chosen windows.

## 5. Status of the supplied periodic checks
The exact pressure/mixed/sign matrix and adjoint table in the attachment are reported NUMERICAL, not independently rerun here. Algebraic identities, constants, and continuum hypotheses in §§1–5 are independently checked above. For the reported periodic ball-average multiplier, convolution by the normalized ball has Fourier factor 3(sin z−z cos z)/z³; the harmonic mean-value argument gives the smooth far portion of the tracefree Euclidean Hessian after subtracting the near piece for d below the torus injectivity radius. No R³ decay claim is imported from finite periodic controls.

Neither A nor B is closed. No ¾D₃ spent.