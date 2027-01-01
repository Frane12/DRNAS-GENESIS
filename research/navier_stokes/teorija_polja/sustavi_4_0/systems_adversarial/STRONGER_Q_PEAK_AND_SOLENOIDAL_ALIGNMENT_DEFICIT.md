# Stronger exact Q peak, independent audit and solenoidal/helicity alignment deficit
2027-01-01. Full unforced smooth finite-energy incompressible R³ NS. User's uploaded DRNAS_Jaci_vrh_Q_i_viskoznost(1).md independently checked, extended below. Connect cd5a9000, f7fcf481, 4691f5b8. ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Independent audit: full record weight improves B1
F=Sω, Q=||F||₂², Z=||ω||₂²/2, P=⟨ω,F⟩, D=||∇ω||₂². Actual Z'=P−νD. For first-hit doubling R_j→2R_j with m_j=∫Z on I_j, define
 L_j=(3/2)∫ sqrt(Z)[νD+sqrt(2ZQ)−P]≥0.
Then exact chain rule, no monotonicity:
 (2sqrt(2)−1)R_j^(3/2)+L_j =(3/sqrt(2))∫ Z sqrt(Q).
Peak at true s_j∈I_j obeys
 Q(s_j) ≥ [2/(9m_j²)] [(2sqrt(2)−1)R_j^(3/2)+L_j]²
          ≥ c₀ R_j³/m_j², c₀=2(2sqrt(2)−1)²/9≈.74292127789.    (P1)
All signed endpoints valid. This calculation uses weight Z, exactly ordinary kinetic energy. With X_j=R_jm_j/ν³ and previous cd5a9000 B1 lower, ratio new/old ≥3c₀ X_j/2^19. From audited Z'≤Z³/(2^19ν³), integrate Z'/Z², X_j≥2^18, ratio≥1.11438. No use of old constant in new proof.

Logarithmic exact F square gives at same peak (fixed physical m_*, Q_*):
 ∫[||P_grad T_F||²/(4ν)−ν||∇F−P_grad T_F/(2ν)||²]/(Q+Q_*) 
 ≥ (3/2)j log2+log(m_*/m_j)+log(1+L_j/((2sqrt2−1)R_j^(3/2)))−C.
For A, ≥(5/2)j log2−C_M; for B strictly improved slope over B3 at sufficiently expensive records. Far split cd5a9000 is done in LINEAR signed pressure work, before forming square to retain cross terms. No upper at that slope proved.

## 2. Independent explicit higher-viscosity witness: every expression checked
Uploaded example on period 2π torus, spatial normalized averages, g=3−3cos4x+cos8x, u=(b sin z,sin2x,g sin y), div u=0. q=tr A²=2b cosz siny g'(x), with canonical p=2b cosz siny[(12/18)sin4x−(8/66)sin8x]. Full F as stated:
 (2b cos2x cosz, 2cos2x g cosy, b cosz g cosy).
Independent trig orthogonality: ⟨g²⟩=14, ⟨g'²⟩=104, ⟨cos4x g²⟩=−21/2, cos2x*g=1.5cos2x−cos6x+.5cos10x gives ||(cos2x*g)'||²=35.
Thus Q=(7+9b²)/2, ||∇F||²=147/2+38b². Direct mixed ∇F:C has only surviving row 2 upon y,z averaging, equal to ⟨2cos²2x(g g')'−4cos2x sin2x g g'⟩=−4⟨cos4x g²⟩=42 exactly. P=0 by parity. Every H_ij pressure contraction F_i H_ij ω_j has odd y or z parity (or zero) on full domain, hence −⟨F,Hω⟩=0, despite ||∇p||²=148b²/33>0 for b≠0. D=||∆u||²=1719+b²/2. For b=1/2, Q=37/8, ½Q'=ν(84−83)=ν, Z'=−13753ν/8. CORE PASS. Actual smooth 3-coordinate periodic NS trajectory has strict Q growth and Z drop initially. No claim of continuing Q growth or infinite records. Standard expanding compact curl cutoff preserves signs of dominant full viscosity and total derivatives for ν fixed and sufficiently broad plateau (pressure Hessian pairing limit follows finite nonzero Fourier carrier multipliers; q mean zero for this periodic field, so no leading low q term). Thus also valid strict-sign R³ example; don't claim pressure work exactly zero after cutoff.

## 3. New stronger Cauchy deficit: two physical orthogonal restrictions at once
Write X=2Z, E=||u||₂²/2, H_c=⟨u,ω⟩ (helicity). Because F=(ω·∇)u and div ω=0,
 ⟨u,F⟩=∫ω·∇(|u|²/2)=0.
Vorticity solenoidal, and u also solenoidal. Let F_g=(I−Π)F. Then
 P=⟨ΠF, ω−H_c u/(2E)⟩
 ≤sqrt[(Q−||F_g||²)(X−H_c²/(2E))].                    (P2)
These are distinct simultaneous projections of the same single Cauchy pairing, not two independent energy costs. For Q,X,E>0 define η=H_c²/(2EX), ζ=||F_g||²/Q, both in [0,1]. Then
 sqrt(XQ)−P ≥ sqrt(XQ)[1−sqrt((1−η)(1−ζ))]
            ≥ sqrt(XQ)(η+ζ)/2.                        (P3)
At Q=0 the work is zero; use undivided inequality. No assumption of positive lower fraction ζ or η for general fields. The pressure projection here acts on F; it is NOT automatically the pressure-visible G in 4691f5b8.

Define a_j(t)=sqrt((1−η)(1−ζ))∈[0,1] and μ_j=m_j^(-1)∫_I Z a_j dt, taking a=0 at Q=0 if desired or any compatible bound. From actual chain rule and P2,
 (2sqrt2−1)R_j^(3/2)+L^ν_j ≤ (3/sqrt2) sqrt(Q_max) m_j μ_j,
 L^ν_j=(3/2)ν∫sqrt Z D.
Thus strengthened record peak
 Q_max≥ (2/9)[(2sqrt2−1)R_j^(3/2)+L^ν_j]²/(m_j² μ_j²).  (P4)
If μ_j=0, no completed record. Retain the full original L_j identity P1; P4 is alternative sharper explicit lower when only viscous loss and projected coherence are known. Do not double-add projection deficit to L_j since L_j already contains the full true Cauchy mismatch. Extra log cost −log μ_j plus actual normalized viscosity; even if some times are negative, same integrals and mask choices. Any stronger proof of μ_j→0 on a relevant series of records would sharply raise the needed common logarithmic source.

## 4. Independent algebraic control on previous exact full 3D field
Original four-carrier field f86b8aa3: exact Q=5, X=7, P=−1/4, H_c=0. Gaussian integer convolution with F coefficients and exact Fourier row divergence gives ||(I−Π)F||²=2.24722222222=809/360, ζ≈.449444444444. Ordinary Cauchy capacity sqrt35=5.91608 reduces to sqrt(7*(5−809/360))=4.38970 by solenoidal compatibility; helicity zero here. This measures a genuine unavailable part of the global stretching response for DIRECT enstrophy production. No universal fraction inferred; local pressures can still affect F through dynamics. 

DOKAZANO: user supplement independent CORE PASS, stronger peak P1 and exact solenoidal-helicity deficit P2–P4, legal visco-growth witness. UVJETNO: additional weighted projected coherence constraints provide sharper threshold. OTVORENO: near pressure/viscous compatible Q upper of required order, actual dynamics of μ_j; global regularity. ¾D₃ unchanged.
