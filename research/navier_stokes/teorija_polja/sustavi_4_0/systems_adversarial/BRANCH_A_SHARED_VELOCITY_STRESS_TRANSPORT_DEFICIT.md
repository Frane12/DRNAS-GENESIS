# Branch A — the actual common velocity-stress transport share forces spectral deformation

Continuation of dbfb940e (incompatible-vortex lower bound) and 6602a336 (D9 exact joint deficit). Full unforced incompressible R³ NS, one actual fluid and pressure, all returns. No new energy reserve and no use of ¾D₃. The result below gives another independently controlled part of the existing D9 deficit, and an exact restriction on available transport. GLOBAL REGULARITY OPEN.

## 1. Independent exact link from real enstrophy production to a spectral defect

Let L=−Δ and N=−Π div(u⊗u) the actual solenoidal nonlinear acceleration, where Π is the ordinary Leray projection. Then u_t=N−νLu; the true pressure is fixed by the same nonlinearity. Define

    X=||ω||₂²=2Z, w=ω/√X, α=P/X,
    K=||∇ω||₂²/X, d=ν(Δ+K)w,
    C=L^(-1) curl N.

Here C is NOT the instantaneous active core or plane strain from the earlier documents. The sign of N is as in the actual velocity equation. Incompressibility and finite energy give ⟨u,N⟩=0, whereas enstrophy production P=⟨Lu,N⟩. Since ω=curl u and curl is self-adjoint in the whole-space integral,

    ⟨ω,C⟩=⟨u,N⟩=0,
    ⟨Lω,C⟩=⟨Lu,N⟩=P.

These facts hold on smooth prefixes, or directly by Fourier since both u,N are solenoidal. In particular C is L² whenever u⊗u is L², as shown below. Subtract the K multiple of the vanishing first pairing:

    P=⟨(L−K)ω,C⟩=−√X ⟨d,C⟩/ν,
    α=−⟨d,C⟩/(ν√X).                               (T1)

This uses real kinetic-energy neutrality, not any spectral approximation or closure of a high-mode subsystem. A precisely monochromatic normalized vortex distribution has d=0 and therefore cannot produce enstrophy. More generally growth requires the correct signed overlap of the actual spectral residual and the actual nonlinear velocity response. With

    λ=||C||₂²/(ν² X),

one has the exact orthogonal split when C≠0,

    ||d||₂²=α²/λ+||d+ν√X α C/||C||₂²||₂²,
    α²≤λ ||d||₂².                                 (T2)

When C=0, α=0 and there is no quotient; the entire ||d||² is retained. The negative term −2||d||² in the shared Q of D9 is already present; this identity splits it once.

## 2. Pressure and transport are complementary parts of ONE quadratic velocity stress

Let T=u⊗u, T^o=T−tr(T) I/3, and for each nonzero Fourier frequency n=k/|k|, P_n=I−n⊗n. This is a linear algebra decomposition on Fourier tensors, not a local partition of the fluid. With Â=hat(T^o), write a=nᵀÂ n, v=P_n Â n. Orthogonal components are

    A_H=(3/2)a(n⊗n−I/3),
    A_V=n⊗v+v⊗n,
    A_P=P_n Â P_n+(a/2)P_n.

These sum to Â and are orthogonal with the complex Frobenius inner product. Their squared norms are (3/2)|a|², 2|v|², and ||A_P||_F², respectively. Denote the planar projector by Π_plane (different from Π_H and Π). The actual Fourier multiplier for C is k×(hat T k)/|k|² with the above sign of N; it has norm |v|, since the trace and the axial part do not produce a transverse response. Canonical pressure satisfies hat p=−nᵀ hat T n; hence a is the Fourier coefficient of −p−|u|²/3. Plancherel and |T^o|²=(2/3)|u|⁴ give the exact common source balance on R³:

    (2/3)||u||₄⁴
      = (3/2)||p+|u|²/3||₂²
        +2||C||₂² + ||Π_plane T^o||₂².              (T3)

In particular

    ||C||₂²=||u||₄⁴/3
              −(3/4)||p+|u|²/3||₂²
              −(1/2)||Π_plane T^o||₂².              (T4)

This does NOT imply that the full pressure amplitude is a separate energy cost; p in T3 is a compatible scalar projection of the SAME velocity stress. Neither the pressure nor the transport part can be independently maximized at fixed T^o norm. On a torus, the zero Fourier mode of T^o is a separate nonnegative term in T3 and p+|u|²/3 is replaced by its zero-mean part. On R³ there is no zero-mode atom.

Combining T1–T4 gives an exact competition between real production, actual transport share and available quadratic stress:

    α² ≤ [||u||₄⁴/3−(3/4)||p+|u|²/3||₂²
                      −(1/2)||Π_plane T^o||₂²] ||d||₂²/(ν² X). (T5)

The RHS is the true transverse projection, not the difference of guessed norm bounds. The pressure term retains the canonical trace convention. In particular a state with near-vanishing transverse share cannot maintain bounded d and prescribed nonzero α. A large pressure by itself does not have a definite sign of its future work. This identity concerns the quadratic velocity source, distinct from the pressure-Hessian and vortex-tensor projection in P3–P5. They must not be added as independent energy ledgers.

## 3. Uniform control of the transport share on actual late A records

Use the improved C_B,c,D_M,L_M,H_time,h_i from the earlier reports. In A, R_i m_i/ν³≤M, X∈[2R_i/L_M,4R_i], and |I_i|≤H_time h_i, h_i=ν³/R_i². The derivative estimate C5 in dbfb940e gives in the natural rescaled units (ν=1, R_i=1) for every sufficiently late I_i

    sup Ytilde= sup ||ΔU||₂² ≤ Y_M,
    ∫_(I_i) Btilde dτ=∫||ΔΩ||₂² dτ ≤ B_M^sharp.

Here U=ℓ_i u/ν, Ω=h_iω, ℓ_i=ν²/R_i, τ=(t−t_i)/h_i. This is derived from a bounded past record, not from an assumed smooth terminal trace. Returning to physical units, ||Δu||₂²≤Y_M R_i³/ν⁴, and Agmon gives

    ||u||∞ ≤ C_Ag ||∇u||₂^(1/2)||Δu||₂^(1/2)
          ≤ U_M R_i/ν, U_M=C_Ag(4Y_M)^(1/4).

The real N therefore satisfies ||N||₂≤||u||∞||∇u||₂≤2U_M R_i^(3/2)/ν on every late record. We now derive the required L⁴ bound independently using the actual full heat Duhamel formula from some fixed regular time a at the start of the late tail:

    u(t)=e^(ν(t−a)Δ)u(a)+∫_a^t e^(ν(t−s)Δ) N(s)ds.

The pressure remains included via Π in N. The heat L²→L⁴ bound C_h[ν(t−s)]^(−3/8) follows from the Gaussian kernel and Young convolution. For a time t∈I_k, the entire contribution from any completed or partial I_i, i≤k, is bounded in L⁴ by

    (16/5) C_h U_M H_time^(5/8) ν^(1/2) R_i^(1/4),

because ∫_(I_i∩[a,t])(t−s)^(-3/8)≤(8/5)|I_i|^(5/8). Summing those geometric powers and absorbing the fixed initial L⁴ norm into ν^(1/2)R_k^(1/4) for all sufficiently late k yields

    ||u(t)||₄≤C_u(M) ν^(1/2) R_k^(1/4),
    C_u=1+16 C_h U_M H_time^(5/8)/[5(1−2^(-1/4))].

Thus from the *same* velocity-stress balance T4,

    0≤λ(t)≤λ_M=C_u(M)^4 L_M/6                       (T6)

on all sufficiently late A records. Constants need not be small. Their dependence only on fixed M after finitely many initial records is enough for the subsequent lower bound. No uniform assertion for B.

## 4. An independently positive second part of the SAME cumulative D9 deficit

On a block from s_j to t=t_(j+L), previous A8b proves for every full interior record i=j+1,...,j+L−2

    ∫_(I_i)(t−r) α² dr ≥ δ_M
      =3(l+b_M)²/(4096 c² M²)>0,
    l=(log2)/2.

This was a Cauchy estimate from the genuine signed integral ∫α=l+β, the upper duration and at least one later actual full record. It retained every negative return. Use T2,T6 pointwise including α=0:

    4∫_(I_i)(t−r)||d||₂² dr ≥ 4 δ_M/λ_M
                               = δ_spec(M)>0.      (T7)

This is the actual spectral-variance part of D9 already present, and is distinct from the pressure-vortex square in C8 of dbfb940e. Therefore we can add these lower bounds for two *distinct summands of the existing D9*, not as a second debit to ordinary kinetic energy:

    Deficit ≥ (L−2)[δ_perp(M)+δ_spec(M)].             (T8)

Both also have a common productive-time support if desired: on E_good in C7, αtilde≥a_M and the incompatibility is bounded below; T2,T6 yield ||dtilde||₂²≥a_M²/λ_M on those very same times. No selecting disjoint acceleration and geometry events.

Substitution into D11 yields the sharpened necessary mean for the SAME Available numerator,

    Available ≥ L[θ_M+δ_perp+δ_spec−C_old64^(-m)−C_farΛ^(-3)]
               −C_edge−2(δ_perp+δ_spec).             (T9)

The new independent δ_spec is not an adjustment of the original α² loss: that loss is outside ℛ in A8b, whereas T7 controls the separately present negative spectral variance −2||d||² INSIDE ℛ. Both are exactly accounted in the original equation for Q. θ_M still denotes log2+4b_M+δ_M. The independent upper for Available below this strengthened threshold remains OPEN.

## 5. Exclude a specific physical mode of attempted compensation

The actual rescaled variation of d satisfies, by C5,

    ∫_(I_i rescaled)||dtilde||₂² dτ
      ≤(L_M/2)B_M^sharp=D_d,M,

using ||dtilde||²=||Δwtilde||²−Ktilde²≤||ΔΩ||²/Xtilde. λ is scale-invariant, and αtilde=h_i α. T2 and ordinary Cauchy on the actual signed integral imply

    ∫_(I_i rescaled) λ dτ ≥ (l+b_M)²/D_d,M >0.        (T10)

In particular no hypothetical A path can have a subsequence of complete increasingly late records with *vanishing normalized transverse transport share*. The conclusion also holds on the common E_good from C7: ∫_(E_good) λ ≥ (a_M e_M/2)²/D_d,M >0. This forbids allowing the axial pressure/planar stress parts in T3 to consume all of the actual available quadratic stress on those productive times; the genuine transverse response must be replenished as well.

This is a physical restriction on the permitted configuration of the quadratic stress, independent of any postulated pressure sign or causal direction, but not a proof that the simultaneously required positive transverse response cannot exist. The still-permitted class has sustained nonvanishing true transverse share as well as recurrent incompatible vortex deficit and spectral variance. To close A, compare their complete signed Available under the same propagation, not a separate maximum of each channel.

Four material/active zones remain as D9–D11: whole true fields first, then partition signed responses and quadratic defects; pressure is global. Fourier projectors are nonlocal; do not identify their output with autonomous masked zone dynamics. If one reports receiver-zone pieces of the velocity stress squares, include all cross terms before summation. No second charge to energy, no change to ¾D₃.

## 6. NEMESIS: actual archived fields with full pressure and nonlinear transport

Full Fourier polynomials from the previously measured stress trajectory, reconstructed with n=4Kcut+2 padding so the quadratic tensor and its integrated squared norms are represented without aliasing. The nonlinear tangent calculated independently by the full Leray projection of (u·∇)u, and P directly from S,ω. Periodic spatial averages with separate mean-mode term; no R³ Sobolev constant applied to those averages. This is an instantaneous diagnostic, not a certified continuum trajectory.

| Field | axial pressure share | transverse share | planar share | d² | required d²=α²/λ | signed d–C efficiency |
|---|---:|---:|---:|---:|---:|---:|
| n80half/initial.f64 | 0.268086 | 0.220522 | 0.50906 | 0.00944465 | 0.00199821 | 0.459968 |
| n80half/record_1.f64 | 0.377975 | 0.116834 | 0.504001 | 0.488646 | 0.00458726 | 0.0968901 |
| n96/record_1.f64 | 0.377911 | 0.116798 | 0.5041 | 0.609685 | 0.0046163 | 0.087015 |
| n96/end.f64 | 0.360596 | 0.113248 | 0.524732 | 1.62727 | 0.00519569 | 0.0565055 |

Max abs P direct-vs-tangent 5.82e-11; max abs stress orthogonal split error 1.02e-09; max transverse-projection norm disagreement 0. The zero-mode share (0.12–0.23%) is retained separately in results.json.

On the actual first record the transverse share drops from 22.05% to 11.68% while the axial pressure-related share increases. The signed overlap efficiency −⟨d,C⟩/(||d||||C||) falls from 0.460 initially to 0.0870 on the N96 record and 0.0565 at its spectral-warning endpoint. The actual d² is far larger than the minimal required projection component. This is a physical diagnostic of the declining effectiveness of the same nonlinear production pathway, not a universal sign or proof of its eventual impossibility. The retained spectral warning remains REFINE.

DOKAZANO: (T1)–(T10), including the explicit independent second deficit and forbidden vanishing-transverse-share A class, under stated assumptions. NUMERIČKI: four actual instantaneous diagnostics. OPEN: independent upper on the same Available below the enlarged threshold; full A and B remain open. No double-counting, ¾D₃ untouched.
