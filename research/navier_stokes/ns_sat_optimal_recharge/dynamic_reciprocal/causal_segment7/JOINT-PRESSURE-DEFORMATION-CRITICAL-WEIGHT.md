# Joint pressure–deformation: actual critical weight and two alternative exact ledgers
25 December 2026. Preserve all prior closed sectors and 3/4 D3. This audit is of the reflection-invariant axis inside full 3D periodic unforced NS, not a proof of the general R^3 remainder.

## Independent pressure tangent
Archive cbf43aa76502cf861396ef61f092df00e17f1eef uses full generated Fourier p_t and exact chord integration at 0.43, 0.44, 0.5615. All corresponding field/pair SHA match the accepted native checkpoints or exact half-step replay. For a=avg K^0_11,
a'=avg ∂tK^0_11 + avg(u1∂1K^0_11)+Cov(s,K^0_11).
At the three times respectively the terms are (−25.210671,+19.281262,+3.284211), (−26.227824,+20.091882,+3.356969), (−37.820088,+30.211619,+3.907810).
If A=(avg |K^0|²)^1/2, c=a/A, A′>0 at all three times. The exact product terms A′c are +1.50879,+1.41470,+.21389; Ac′ are −4.15399,−4.19368,−3.91455. There is NO axis rotation. This is redistribution of signed spatial Hessian values (k changes sign along the chord), not decay of tensor RMS. The pressure covariance −2Cov(s,K11) dominates Var′ negative at the three sampled times. This does not imply positive or negative universal covariance.

## Critical weight and joint net ledgers
Let U,V denote positive endpoint longitudinal velocities with V>U, g=V−U=ρb, M=U+V, h(s)=s³/(s+1) for the frozen regularization cap 1, Ce=(h(V)−h(U))/g, k=13/4. Use Q=.5Var(s)+(1/6)avg(g2−g3)², a=avg K^0_11, v=νavgΔg1, Fp=ρ(b²/2+Q−a), Fv=ρv, F=Fp+Fv. Then ρ′=−ρb, b′=b²/2+a−Q−v.
Zc=ρb²/2, W=2k Ce/ρ² and S=W Zc. Exact Zc′=ρb(a−Q−v), W′=2k/ρ²(Ce′+2bCe). Thus
S′=2bS + (k b²/ρ)Ce′_p + (k b²/ρ)Ce′_ν
       + (2k Ce b/ρ)a − (2k Ce b/ρ)Q − (2k Ce b/ρ)v.
This is decomposition A. It includes the exact cancellation of one radial bS term against the compulsory isotropic half-b². The other radial source and derivative of Ce must remain. The weight derivative is a genuine change of critical storage, not a physical dissipation.
For pressure or viscosity acceleration pair (A_U,A_V), use F_j=A_U−A_V, A_j=2(U A_U+V A_V)=material derivative of pair kinetic sum under j. Ce′_j=(h′(V)A_V−h′(U)A_U+Ce F_j)/g. G=Ce+mean(h′)−g Δh′/(2M)≥Ce (h′≥0, Δh′≥0, g≤M).
The equivalent decomposition B is
S′= k b/ρ² [Δh′/(2M)](A_p+A_ν)
      + k b/ρ [(3Ce−G/2)b² −G Q+G a−G v].
Each decomposition is of the IDENTICAL total, not two distinct sources or two dissipative reserves. Do not spend the Q or v contribution twice. Neither uses D3. The code checks both formulas on 512 rational input tuples (3072 exact assertions). 
An equivalent exact prefix telescope on compression intervals connects past and present: (sqrt(ρ)b)′=sqrt(ρ)(a−Q−v). Hence integrating the actual critical multiplier produces S(t)−S(0) with the full W′Zc endpoint/weight contribution; it does not yield a bound from the unweighted kinetic cost. If b crosses zero the positive-part squared Zc is C^1 and derivative remains ρ b_+(a−Q−v). No division by b at zero is needed for Zc; the specialized endpoints Ce may be extended by divided difference.

## Global pressure-work account, not free energy
For any smooth compactly supported weight C in pair space before degeneration, K=|u(x)|²+|u(y)|², D=∂t+u(x)·∇x+u(y)·∇y, A_p=−2[u(x)·∇p(x)+u(y)·∇p(y)]. Incompressibility yields exactly A_p=−2 div_{x,y}(p(x)u(x),p(y)u(y)). Thus
∫ C A_p=2∫ [p(x)u(x)·∇x C+p(y)u(y)·∇y C].
D K=A_p+ν Δ_{x,y}K−2ν(|∇u(x)|²+|∇u(y)|²).
Consequently d/dt ∫CK=∫K DC+2∫p u·∇C+ν∫K ΔC−2ν∫C(|∇u(x)|²+|∇u(y)|²), with the two coordinate contributions understood. All signed fluxes retained, including derivatives of smooth moving cutoffs. The specialized axial coefficient k b Δh′/(2Mρ²) cannot be extended to arbitrary pair geometry without deriving its full vector replacement. Pressure exchange vanishes for suitable constant weight on finite volume, not automatically for critical C. Neither weighted pressure cost nor W′Zc is bounded by the ordinary energy equality alone. These are exact reasons not to infer global R_rem closure from the axial audit.

## 78 actual field rows
Source 42863c72b8b5d1d4353af95f24b3ac80d81f85a6; independently unified kinetic identity 2a1edf333818c509ef0ecd83121750628d0d10c9. 70 native checkpoints + 8 replay rows. This archive computes two ledgers for ALL 78 fields. Stock residual ≤5.33e−15; rate algebra+reconstructed chord residual ≤4.84e−12 (A), ≤4.61e−12 (B); W' split≤1.43e−14. These are floating-point diagnostics; exact algebra separately checked. Max scaled common-time spatial discrepancy N32/N48 half ≤2.35e−4 for individual weighted contributions, temporal dt/2 ≤2.26e−6, not certified continuum error. Chord tangent p_t fully reconstructed at three actual fields only.
N48-half adaptive through N128, 0.4→0.5615: W end/start=1.73117, Zc end/start=1.156575. Sparse checkpoint trapezoidal A=[+5.421673,+2.393150,+.0019999,+6.116272,−4.141505,−.011676], B=[+2.359881,+.001421,+5.555538,−3.933749,+5.807919,−.011097], ΔS=9.77248548, quadrature defect +.00742826 (stride-two +.01245005). Different decomposition, same net. Integrals approximate, not interval-certified; no mixing sparse with denser kinetic-only traces or claiming algebraic defect is time error.
The independently reconstructed anisotropic derivative actually grows at t0 on a CORE axial field abc=(2,−2,2,2),h=3 for all 0<ν<16/273 with H>0 (exact Machin enclosures, bd3076c5b5ad24492869b455513d59feeb22a34b). So neither decay of a nor increase of Q alone can serve as universal brake. New trajectory tests must use the actual full 3D field, preserve phase, projection, viscosity, and resolution gates. Frozen raw pressure forecast fe7260fa8dbe4b94115bbd0ec99768acafdce6ed unchanged; no forced crossing, no claim of S or H crossing.

R_rem remains open; 3/4 D3 untouched. Uniform cumulative bound to potential singular time still requires a genuine bound on net production beyond the closed sectors. A signed identity or conditional endpoint cannot be substituted for that bound.
