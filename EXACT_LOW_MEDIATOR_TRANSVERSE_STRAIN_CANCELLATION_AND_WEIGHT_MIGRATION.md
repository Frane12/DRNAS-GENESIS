# Low-mode mediator and actual transverse curvature: exact local strain cancellation and projected transfer gap

Status: PROVED exact same-order low-strain cancellation in augmented transverse equation; PROVED relative high-input unweighted rate and low-coefficient commutator estimate. OPEN cumulative critical W-weighted transverse curvature regeneration. No new J_E/A or 3D3/4. Donor energetics and geometric mediator influence distinguished.

Use earlier augmented projection note d21f8c38eac7c737c79dddcc201bb1dedbbd80b2: X=(ω,√a_*), r_*=|ω|²+a_*, fixed physical a_*>0, N=X/√r_*, Q_N=I−NNᵀ. H_i=(∂iω,0), H_ij=(∂ijω,0), α_i=N·H_i, α_ij=N·H_ij, Z_i=Q_N H_i, Z_ij=Q_N H_ij, F1=Σ|Z_i|²≤|∇ω|², F2=Σ|Z_ij|²≤|∇²ω|². Here Z_i are tensors, not global enstrophy Z. ℒ=D_t−νΔ with actual whole fluid u. All identities on smooth prefixes, positive regularizer fixed; no assumption of uniform future orientational derivatives.

## 1. Exact local cancellation of longitudinal-to-transverse same-order strain

Split u=u_D+u_other by actual Fourier donor/mediator selector, A=A_D+A_other, S=S_D+S_other. Every band solenoidal. q=Sω retains actual vector ω; pressure makes S_D evolve with the full other modes, not an independently specified strain. Augment S_D to 4×4 block diag(S_D,0)=tilde S_D. Since tilde S_D X=(S_D ω,0), the low stretching portion in ℒN is exactly N_D=Q_N tilde S_D N. The full material derivative includes full advection (do not separately add low advection as an independent production term).

In ℒH_ij, the direct low-gradient contribution is
 R_ij,D=tilde S_D H_ij+(∂i tilde S_D)H_j+(∂j tilde S_D)H_i+(∂ij tilde S_D)X
           −Σ_k[A_D,ki H_kj+A_D,kj H_ik+(∂ij u_D,k)H_k].
The exact unweighted transverse equation ℒF2 contains 2ΣZ·Q_N R−2Σα Z·ℒN plus projection-gradient and diffusion terms. Split H_ij=Z_ij+α_ij N. Then SAME-ORDER low stretching injection 2α_ij Z_ij·tilde S_D N cancels exactly against −2α_ij Z_ij·N_D. Also Hess index advection terms A_D,ki H_kj and A_D,kj H_ik lose all their longitudinal components upon contraction with Z_ij since Z_ij⊥N. Thus the exact same-order low contribution is
 2Σ Z_ij·tilde S_D Z_ij−2Σ_ijk[A_D,ki Z_ij·Z_kj+A_D,kj Z_ij·Z_ik].
It can have either sign but contains only transverse curvature at this derivative order. Low strain cannot be credited a separate leading conversion from longitudinal H to transverse in this local projector identity. The lower derivative terms explicitly remain:
 2Σ_ij Z_ij·[(∂i tilde S_D)H_j+(∂j tilde S_D)H_i+(∂ij tilde S_D)X−Σ_k(∂ij u_D,k)H_k].
They involve the full first derivative (including longitudinal) and ω, so not bounded solely by F1. The constant augmented fourth component does not contribute because all tilde S derivatives annihilate it. For F1 the identical same-order cancellation applies to ℒH_i=tilde S_D H_i+(∂i tilde S_D)X−Σ A_D,ki H_k in the low portion.

These are derivative equations for actual spatial orientation regardless whether energy passes BETWEEN donor and receiver. In particular zero aggregate nonlinear energy transfer from a low mediator does not imply these strain/phase contractions vanish. A pressure-dependent low strain can change vorticity geometry without monotone energy depletion of any donor.

## 2. Quantitative unweighted rate and separated high input

Pointwise/space-integrated low production bounds after the exact cancellation, by Cauchy and Bernstein for donor support |k|≤K_D (fixed constants absorb finite support factors):
 |P_D,2|≤C||∇u_D||∞ ∫F2+C||∇²u_D||∞ sqrt(∫F2 A)+C||∇³u_D||∞ sqrt(∫F2 Z)
        ≤C K_D^(5/2)√U [∫F2+K_D² A+K_D⁴ Z].
For F1 analog
 |P_D,1|≤C K_D^(5/2)√U [∫F1+K_D² Z].
Same-order rate coefficient K_D^(5/2)√U is integrable on finite T for the prior slowly adaptive cutoff (e.g. K_D^(5/2)≤C(1+Z/Z0), U≤U0). Lower derivative terms with A and Z are not automatically paid by that coefficient, and are not an assumed forcing bound for arbitrary K_D.

If the actual inputs are separated high modes ω_H support ≥K_H≥K_D then
 ||∇ω_H||₂≤K_H^-1||∇²ω_H||₂, ||ω_H||₂≤K_H^-2||∇²ω_H||₂.
Thus lower donor derivatives K_D^(7/2)√U and K_D^(9/2)√U with these high factors become an integrable K_D^(5/2)√U rate relative to total high Hess norm, not the transverse norm alone. This is compatible with prior exact high-receiver triad split (low+low cannot reach separated high, low mediator HH commutator finite coefficient, low donor/high mediator finite coefficient). It does not bound the high field or its centered pressure source.

## 3. Spectral projector commutators are physical terms, not hidden assumptions

For high projection P_H with smooth cutoff =I−χ(|k|/K_H), define H_H=P_H H,Z^H=Q_N H_H, α^H=N·H_H. Since P_H acts on space and Q_N on value at actual x, their order matters:
 [Q_N,P_H]f(x)=∫kernel(x−y)[Q_N(x)−Q_N(y)]f(y)dy
(with the identity distribution canceling). No uniform smallness follows without orientational variation estimates; N is not restricted to the low modes. Similarly in exact spectral low-strain portion
 P_H(tilde S_D H)=tilde S_D H_H+[P_H,tilde S_D]H,
 and likewise A_D index terms. Leading same-order transverse cancellation survives when projection applied consistently (low ℒN coupling uses α^H), but actual commutators remain. For smooth low-coefficient S_D with low Fourier support, kernel first moment yields
 ||[P_H,S_D]H||₂≤C K_H^-1||∇S_D||∞||H||₂
 ≤C K_D^(5/2)√U||H||₂
when K_H≥K_D. The Fourier commutator symbol difference vanishes if input/output both far below or both far above transition, given |p|≤K_D for coefficient mode; only transition-near inputs/outputs contribute. Same for A_D. This gives another finite unweighted rate, not a bound for [Q_N,P_H] or for W-weighted sign. A time-dependent P_H carries actual ∂t P_H term (both signs of K_H') and [u·∇,P_H] transport flux as previously derived; do not omit it in a spectral evolution.

## 4. F1→F2 exact transfer and actual weight migration

Earlier targeted physical transfer is retained, not duplicated:
 ℒF1=−2ν F2+R_⊥,
 R_⊥=2Σ_i Z_i·Q_N R_i−2Σ_iα_i Z_i·ℒN+4νΣ_il(Z_i·N_l)∂lα_i
       +4νΣ_ilα_i Z_il·N_l−2νΣ_ilα_i²|N_l|²−2νΣ_il(N_l·Z_i)².
All low and high projection sources here are actual. Exact ∂lZ_i=Z_il−α_i N_l−N(N_l·Z_i) generates this relation. For normalized f_i=F_i/Z, C_i=∫W f_i, prior C1'=-2ν C2+remaining signed projection/deformation/centered source is the corresponding high transverse V_h,⊥=2ν² C2 transfer. It is not a second viscosity budget beyond original F1 equation. The actual weighted high source includes longitudinal counterpart too, with their internal exchange canceling in sum. No nonnegative F_i weight can be inferred from signed C_i.

Let W=b−B, b=log(1+ρ/ε), B=∫ρb, v=log(ρ+ε). Actual full material derivative
 ℒW=ν|∇v|²+2g/(ρ+ε)−B',
 B'=−ν∫(2b'+ρb'')|∇ρ|²+2∫(b+ρb')g,
 g=f−k̄ρ true centered local net source. Thus low advection of W is already included in D_tW with full u; not an additional donor transfer term. Weighted F_i law uses D_tW+νΔW (same actual pressure/redistribution through g and S), plus exact normalization and moving mask derivatives from prior note. Neither ||W||∞ nor positive/negative cumulative sign is assumed.

To expose the sign issue without requiring regular levels, convex distribution chain gives
 ℒ W_+=1_{W>0}ℒW−ν μ_W,
 ℒ W_- =−1_{W<0}ℒW−ν μ_W,
where μ_W≥0 is common level diffusion measure from smooth convex approximation (as in enstrophy threshold note). For each F_i≥0, exact product
 ℒ(W±F_i)=W±ℒF_i+F_iℒW±−2ν∇W±·∇F_i.
In difference W+−W−, level measures cancel exactly, recovering original signed ledger. The two positive storages are not independently usable dissipations; each carries actual migration and mixed gradient terms. Signed C_i by itself cannot control ∫|W|F_i. This is the precise gap between integrable unweighted low-mediated Sobolev rate and critical centered orientation source.

## Conclusion

The new exact cancellation removes a potential same-order longitudinal→transverse low-strain injection in the true local augmented projection, while retaining actual lower derivative, pressure, phase and projection transfer. It explains why low energy donor suppression is insufficient to imply absence of geometric curvature regeneration: mediator strain and weight migration act in different terms, even when nonlinear energy transfer is zero. Separated high-input rate and low-coefficient commutator are genuine partial dynamic sectors; [Q_N,P_H], lower mixed terms and W-weighted signed covariance remain unbounded cumulatively by the present results. No universal compensating sign or I_b transfer proved. GLOBAL REGULARITY — OPEN.
