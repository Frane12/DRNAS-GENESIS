# Relative scale contraction: exact curvature and unconditional weighted variation
25 Dec 2026. Unforced smooth R³ incompressible NS, original trajectory, ν>0. Keep all existing source allocations and 3/4 D3 reserve. New actual uniform weighted scale contraction bound; unweighted critical pressure remainder still OPEN. To avoid collision with earlier adverse ratio χ_old=d Q^(3/2), denote requested relative curvature χ_rel.

## 1. Exact signed σ and χ_rel from full NS
Use Z=||∇u||₂², A=A2=||Δu||₂², A3=||∇Δu||₂², M=max_{[0,t]}Z, a=A/M², d²=D=1/A+1/(ZM²). Zero trajectory trivial. Smooth positive strip; on smooth record branches m=M′/M, p=A′/A, q=Z′/Z+2m. Let w=(1/A)/D=Z/(Z+a), v=1−w=(1/(ZM²))/D. Then
σ=−d′/d=(w p+v q)/2, w′=wv(q−p).
σ′=(w p′+v q′−wv(p−q)²)/2.
χ_rel=(d″/d)/σ² on σ≠0; σ′=(1−χ_rel)σ² exactly, or universally σ′=σ²−d″/d without singular quotient. Reciprocal (1/σ)′=χ_rel−1 on intervals away from zero.
Here Z′=2(P−νA), A′=2(N2−νA3), N2=−⟨Δu,(Δu·∇)u+2Σ_i(∂i u·∇)∂i u⟩. The transport u·∇Δu and pressure contribution vanish globally by incompressibility and solenoidal Δu. Pressure feedback is retained through actual velocity jets. U=u_t=−P_Leray(u·∇u)+νΔu; V=u_tt=−P_Leray(U·∇u+u·∇U)+νΔU. Z″=2||∇U||²+2⟨∇u,∇V⟩; A″=2||ΔU||²+2⟨Δu,ΔV⟩. Full −Δp_phys=∂i∂j(u_i u_j) and its differentiated form determine U,V automatically. Thus p′=A″/A−p² and q′=Z″/Z−(Z′/Z)²+2m′. The rate-mixture variance term is exact NONPOSITIVE in σ′, but it does not fix total curvature because signed physical second derivatives remain.
At increasing record m=Z′/Z, otherwise m=0. On each branch let γ=3 or 1 respectively. Then σ=w(N2−νA3)/A+vγ(P−νA)/Z. Explicit direct viscosity enters σ negatively (tends to widen d), not as a new independent energy sink. At actual switches m may jump, so Δσ=v Δm. No globally classical χ at switches. Integrate first weak derivative or piecewise signed rates; any curvature formula used across a switch must retain these jumps; σ=0 handled by nonsingular identity.

## 2. NEW unconditional physical energy bound for weighted contraction
First establish two genuine derivative bounds for the same A, without assuming its finiteness at a potential singular time. On compact smooth prefixes:
|P|≤C||∇u||₃³≤C Z^(3/4) A^(3/4).
Young against νA in exact Z′ gives (Z′/Z)_+≤C_ν Z². Therefore q_+≤3C_ν Z² since m≤(Z′/Z)_+.
The full H² commutator satisfies BOTH
|N2|≤C||∇u||∞ A≤C A^(5/4) A3^(1/4),
|N2|≤C||∇u||₂ ||∇²u||₄²≤C Z^(1/2) A^(1/4) A3^(3/4).
The first uses homogeneous Agmon on ∇u (Fourier split H¹,H²); the second follows term by term from L²,L⁴,L⁴ Hölder and GN ||∇²u||₄≤C A^(1/8)A3^(3/8). All ∇²u norms are bounded/equal up to fixed constants by A on R³. Optimizing each separately against the *same actual* −νA3 in A′ yields
(A′/A)_+≤C_ν min(A^(2/3),Z²)
(with Cν including ν^-1/3 and ν^-3). These are alternative upper bounds of the SAME time derivative, not two dissipative expenditures. Neither allocates any D3.
Multiply σ_+≤(w p_++v q_+)/2 by d^(2/3). Since d²≥1/A and d²≥1/(ZM²),
d^(2/3) w min(A^(2/3),Z²)
 = d^(-4/3) A^-1 min(A^(2/3),Z²)
 ≤ min(A^(1/3),Z² A^-1/3)≤Z.
d^(2/3) v Z²=d^(-4/3) Z/M²≤Z^(5/3)M^(-2/3)≤Z.
Therefore, on the full same trajectory, almost everywhere including arbitrary reactivations and nonmonotone regimes,
                 d^(2/3) σ_+ ≤ C_ν Z.
Integrating the known energy budget yields ∫_0^t d^(2/3) σ_+ ≤ C_ν E0/ν, uniform over smooth prefixes, all resolutions in the continuum estimate, and every number of episodes. No assumption of χ sign, bounded amplitudes, monotone record recovery, or global smoothness.
For fixed cap D_max>0 and W=min(d^(2/3),D_max^(2/3)), W is locally AC and (−W′)_+≤(2/3) Cν Z. On every prefix, total negative variation V_- ≤ (2/3) Cν E0/ν and total positive variation V_+=W(t)−W(0)+V_-≤D_max^(2/3)+V_-; full variation ≤D_max^(2/3)+(4/3) Cν E0/ν. This rigorously controls clipped moving geometry whose boundary coefficient has the required d^(2/3) weight. It need not bound arbitrary critical boundary coefficients.
Related pointwise estimate d^(4/3)σ_+≤Cν (from first Agmon bound alone) follows from d^(-2/3)A^-1/3≤1 and d^(-2/3) Z/M²≤(Z/M)^(4/3)≤1. This is weaker at small d; retain as independent check.

## 3. Exact threshold χ_rel=1/3 on records; what does it actually prove?
F=σ d^(2/3) has nonsingular branch derivative F′=d^(2/3)[σ²/3−d″/d]=(1/3−χ_rel)σ²d^(2/3) for σ≠0. At a record jump ΔF=d^(2/3)v Δm. This identity does not require σ>0. Full energy estimate just proved F_+≤Cν Z, so its integrated exposure is finite.
On a smooth *increasing-record* contracting interval [s,t] with χ_rel≥1/3, F nonincreasing, and d^-2/3=(M² Za/(Z+a))^(1/3)≤Z as M=Z. Thus
  log(d(s)/d(t))=∫_s^t σ ≤ F(s)∫_s^t Z ≤ F(s)(E(s)−E(t))/ν.
This is a genuine conditional contraction cost on that interval; it need not hold on off-record intervals without the ratio correction. More generally (Z/M)^(2/3)d^-2/3≤Z on all branches; the ratio multiplies the scale clock rather than supplying physical dissipation. Summing unlimited intervals requires control of their entry factors F(s) or other cancellation; the unconditional temporal L¹(F_+) bound is not a uniform endpoint bound. Do not equate finite weighted variation to finite unweighted log contraction. For χ_rel≤1−ε and σ>0, 1/σ(t)≤1/σ(s)−ε(t−s); smooth maintenance of this regime therefore cannot last more than 1/(εσ(s)), but it might end at loss of smoothness rather than favorable recovery. No assumption is made of eventual χ>1.

## 4. Relation to actual middle scalar pressure and limits
Use joint caps L=L_*s_j^δ e, k_+=K_*s_j^-δ/e on the active matched band, e=max(Q^-3/2,d). When e=d, their log rates are −σ and +σ. When e is record floor, use exact −3m/2 and +3m/2 instead. Pair cap has its respective branches. The transport terms from z/d,y/d,kd and moving physical boundaries remain signed. A term of the form C(t)d^(2/3) σ can use the new energy-paid contraction bound when C(t) uniformly bounded, with signed accounting and full variation handling expansion. But the actual critical pressure receiver has amplitude/phase correlations, other moving masks and kernel weights; these need not have this coefficient. Do not drop them or replace actual R_rem by a geometric cost. The bounded dyadic input/receiver subshares (ba362b... and 17b43a...) are disjoint, do not address comparable diagonal. The remaining exact full scalar pairing includes −3⟨h,Tg⟩−⟨g,[Dh,T]u⟩; the R³ seed a55b9... shows universal instantaneous diagonal zero fails. 
For a scalar-budget obstruction only, set M=Z=Q=(1−t)^−α, A=Q³, a=Q and E(t)=E0−ν∫Z (choose E0 large enough). ∫Z and ∫a finite for α<1; d=√2(1−t)^(3α/2), σ=3α/[2(1−t)], χ_rel=1−2/(3α). α=3/5 gives χ_rel=−1/9; α=4/5 gives χ_rel=1/6. Both obey the new weighted contraction bound in scaling, but ∫σ diverges and d→0. This verifies why known clocks + new weighted variation cannot alone rule out indefinite contraction. These scalar functions are NOT NS trajectories, not a proof of singularity or a counterexample to the actual PDE. Any proof must use additional exact coupled dynamics of the actual residual, rather than rename this missing step as a proved lemma.
Uniform global bound on critical R_rem is not yet demonstrated. Existing 3/4 D3 remains untouched.

## 5. Evidence and reproducible audit
Rational audit (256 algebraic branch jets, 255 nonzero σ, 3711 checks) verifies rate mixture, curvature, reciprocal law, nonsingular F derivative, cubed inequalities of the scale bounds, and the two scalar-clock relaxation exponents. This is regression, not PDE proof.
Actual full native Fourier jets (45643522... and a7219ad...) give active-record (σ,χ_rel) at axial .5615 (1.928664,.354908), axial .600 (2.015053,.489054), expansion .72625 (2.192541,.555297), extreme .07305 (32.653914,.878596). Frozen-branch alternatives .371618,.509733,.599896,.878604. All four full fields have H,H′>0 and (log d)″<0, so positive d″ does not mean relative contraction slows. All measured branches presently lie in (1/3,1), no future sign conclusion. Of 1535 separate trace-derived estimates, 1382 χ<0 and 153 in [0,1), none χ≥1; not instantaneous derivative certification. Exact CORE panel 196 H>0 and raw pair Bp>0 states all χ_rel<0, archive 02c02f5...; no claim finite-panel absence of other regimes is universal. Actual raw pair source is not the full matched middle scalar force. No new D3 expenditure.
