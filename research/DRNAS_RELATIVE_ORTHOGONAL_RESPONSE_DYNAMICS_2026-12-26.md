# DRNAS — dynamic relative orthogonal response, without raw C4 upper
26 Dec 2026. **Exact signed relative law and one-sided derivative on the nonnegative-source regime.** No proof that reaction grows or takes over, no universal sign, no new physical dissipation. Full unforced smooth 3D incompressible NS, ν>0, fixed history. U=2E, Z=||Du||², A=||Lu||², B=||∇Lu||²; L=−Δ; N=−𝓟(u·∇u); P=<N,Lu>,GA=<N,L²u>,GB=<N,L³u>. G=UA−Z²,F=UB−ZA,ell=F/G,pi=(ZB−A²)/G, R=(L²−ell L+pi)u, S_o=<N,R>, ellP>0 (hence P>0 nondegenerate). All identities on smooth prefixes; nonzero R³ strict Gram, periodic degeneracy handled directly. No assumption raw fourth derivative moment uniformly bounded. 
## 1. Signed relative response and exact finite increment
r=−S_o/(ell P)=1−GA/(ellP)=1−G GA/(F P).
r may be negative (orthogonal feed), between0 and1 (partial reaction), or exceed1 (total net nonlinear source nonpositive), no imposed mode switching. 
r′=−GA′/(ellP)+(1−r)(ell′/ell+P′/P).
Equivalent r′=−G GA′/(F P)+(1−r)(F′/F+P′/P−G′/G).
For any s,t with nonzero denominators, exact signed finite increment avoiding rate derivatives:
 r(t)−r(s)=[G(s)GA(s) F(t)P(t)−G(t)GA(t)F(s)P(s)]/[F(t)P(t)F(s)P(s)].
This is computable from actual stored endpoint moments/inner products; sign at successive samples is numerical evidence, not proof of sign throughout. r≈.15008354808→.15056672495 on matched N384/N448 .08595→.08635; partial reaction increases ~0.32% relatively, total GA/A remains positive. Duration/sample mask explicit; no universal monotonicity.

## 2. Pressure, deformation and viscosity in P′, GA′, GB
Let D_t=∂t+u·∇, gradient matrix G_u=(∂_j u_i), S=sym G_u, Ω=skew G_u, ω=curl u, K=∇²p, pressure Poisson −Δp=tr(G_u²). Full material laws D_tω=Sω+νΔω, D_t S=−S²−Ω²−K+νΔS. Ωω=0 (skew from same vorticity). P=∫ωᵀSω. Whole-space transport cancels by div u; exact 
 P′=∫[|Sω|²−ωᵀKω] −2ν Σ_j∫(∂_jω)ᵀ S(∂_jω)−4ν Σ_j∫(∂_jω)ᵀ(∂_jS)ω.
All terms carry actual signs. Pressure is full Hessian, not an external forcing. 
For GA use exact local trilinear density Q=d_i[2 G_{j,k} H_{jk,i}+d_k G_{k,i}], d=Δu,H_{jk}=∂_{jk}u,G_j=∂_ju (G_{j,k}=∂_j u_k). GA=−∫Q; transport/pressure cancel only in original global GA inner product, not in derivative. Material derivative:
 D_tG_j=−∂_j∇p−G_j·∇u+νΔG_j;
 D_tH_{jk}=−∂_{jk}∇p−H_{jk}·∇u−G_j·∇G_k−G_k·∇G_j+νΔH_{jk};
 D_td=Σ_j D_t H_jj.
Differentiate Q using these equations and Leibniz. Exact pressure part substitutes first terms, deformation/redistribution part substitutes quadratic commutators, viscosity substitutes νΔ of each of the three tensor factors. For EVERY cubic contraction abc, sum of its three Laplacian contributions equals Δ(abc)−2[∇a·∇b c+∇a·∇c b+∇b·∇c a]. Whole-space integral of total Laplacian vanishes, so all actual GA′ viscous contractions involve derivatives of d,G,H only up to D³u, not raw fourth derivative norm. Pressure ∂jk∇p is full Poisson, accessible via L² multipliers (∇³p controlled by ∇tr(G_u²) on smooth prefixes), no L∞ Leray. Keep all signed contractions, no generic viscosity sign. This is a true lower-order material representation of GA′, independently check each contraction in implementation; no requirement that H³ remains uniformly bounded up to T*. 
GB=<N,L³u> can also be represented without raw C4 nonlinear norm: use multiindex |α|=3 with multinomial weights for ∇³ inner product. Full projection commutes, transport cancels ∫D^αu·(u·∇D^αu)=0, leaving exactly 
 GB=−Σ_|α|=3 (3!/α!) Σ_{0<β≤α} binom(α,β) ∫ D^αu·[(D^β u·∇)D^{α−β}u].
All nontrivial terms have derivatives ≤3 on each factor, no derivative D⁴ product after transport cancellation. These exact expressions do not by themselves imply their integrals bounded by known energy clock.

## 3. Combine viscosity in F′/F−G′/G before estimates
G′_nl=2U GA−4ZP, F′_nl=2U GB−2AP−2ZGA.
G′=G′_nl−2νF, F′=F′_nl−2ν(U C4−A²), where raw C4=||L²u||² is only an intermediate exact viscosity term, never assumed controlled. The two viscosity terms in logarithmic ell derivative combine into
 −2ν[(U C4−A²)/F−F/G]=−2ν U||R||²/F.
Proof: q=Lu−c u, s=L²u−(A/U)u. Gram ||q||²=G/U, ||s||²=(U C4−A²)/U, <q,s>=F/U. R=s−ell q. Therefore
 U||R||²=(U C4−A²)−F²/G≥0.
This is genuine existing orthogonal viscous response, not an extra payment. Substitution gives exact
 **r′=−GA′/(ell P)+(1−r)[P′/P+F′_nl/F−G′_nl/G−2νU||R||²/F].**
When GA≥0 (equiv r≤1 in positive-base sector), the final term is nonpositive. Drop ONLY this actual nonpositive term for upper derivative bound; then all remaining displayed contractions can be evaluated from the full material laws §2 with u derivatives ≤3 and full pressure, no raw C4 assumption. Does not imply r grows: true signed viscosity of ell may even diminish relative reaction. If r>1, sign switches and term is nonnegative, cannot drop for upper; may be dropped for lower. Lower bound on r on GA≥0 is not obtained (would require genuine control of preceding negative term). No hidden credit to J_E/A or ¾D3.
 
If avoiding raw higher derivative even as intermediate, use exact mild Duhamel u(t)=e^{-ν(t−s)L}u(s)+∫_s^t e^{-ν(t−q)L}N(q)dq; B(t)=||L^{3/2}u(t)||² written via squared thermal and signed cross with same source history plus square of source integral. This exists on smooth prefix from u H³,N H², no C4 upper needed; compute finite ratio increment using B(t), no fake derivative. Signed cross retained and no reset; not a new bounded global functional.

## 4. Fresh source-only relative gate, no assumed dominance
On ellP>0 with r≥1, GA/A≤0 and positive source zero. On 0≤r<1, GA/A=(1−r)ell P/A exactly. No-C4 energy orthogonality earlier gives
 (GA/A)_+/τ′ ≤ (1−r) K6 H^.75√z(√δ+v/√δ),
where τ′=M²/ν³,z=Z/M,H=ν⁴A/(M²Z),v=V/m,δ=Δ/m. This is more precise than dropping a negative S_o entirely, and may qualify for proven source-only clock/price gates depending on actual r; r never required to reach1. On r<0 or δ→0 without quantitative correlation no universal bound. Integrate exact same actual positive part only where true upper ≤ known weighted clocks; no new use of normalized or physical dissipation. 
Both grad channels J_E=AV+ZΔ², original common total GA/A and S_o/A are distinct signed observables; correlation of their time growth on saved numerical fields is not a theorem that one causes the other or dominance. Required uniform actual common source upper on fresh Ω_K>1 and original R_rem remain OPEN. 
