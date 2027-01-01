# Full pressure trace and genuine joint block-capacity deficit in A

Continuation of 0e5f9ae1, f18ad6b9, a241c5aa, 3aff9234 and 6602a336. Full unforced incompressible R³ NS, canonical full pressure, actual material/active zones and all returns. No new reserve, no use of ¾D₃. We target the exact signed net response and θ_M; the general strict upper below that threshold remains open.

## 1. Full orthogonal decomposition INCLUDING the trace

Let T=u⊗u, k=|u|² (k denotes the kinetic square in this section, not Fourier wavenumber). For every nonzero spatial Fourier vector ξ and n=ξ/|ξ|, P_n=I−n⊗n, define from the full symmetric Fourier tensor A=hat T,

    a=nᵀ A n, v=P_n A n, b=tr A−a.

The four mutually orthogonal pieces are

    A_L=a n⊗n,
    A_V=n⊗v+v⊗n,
    A_T=(b/2)P_n,
    A_P=P_n A P_n−(b/2)P_n.                       (F1)

Their squared Frobenius norms are |a|², 2|v|², |b|²/2 and ||A_P||_F². This is the entire six-dimensional symmetric tensor (1+2+1+2 complex dimensions at each ξ), not just its tracefree part. The actual pressure Poisson equation gives a=−hat p, b=hat(k+p). The true nonlinear acceleration N=−Π div T and its curl-inverse C=L^(-1)curl N have |hat C|=|v|. A_P is the transverse planar tracefree part, identical to the one retained in T3. Plancherel and |u⊗u|²=|u|⁴ give

    ||u||₄⁴=||p||₂²+(1/2)||p+|u|²||₂²
                      +2||C||₂²+||Π_plane T^o||₂².  (F2)

This is the desired full pressure/current source identity. The two scalar terms can also be combined as (3/2)||p+k/3||²+||k||²/3, giving VC1 plus the actual trace. No pressure trace is omitted. On a torus use zero-mean p and p+k−mean k, and keep the entire tensor mean as a separate nonnegative squared norm; R³ has no Fourier atom at zero.

## 2. Full signed pressure-current bound with the actual geometric receiver

For any real L² current f of zero net mass with legitimate pressure pairing define actual voltage-driven work P_f=⟨p,f⟩ and K_f=⟨|u|²,f⟩. The exact complementary transverse-trace pairing is P_f+K_f; both use the same current and the same fluid. By F2,

    [P_f²+(P_f+K_f)²/2]/||f||₂² +2||C||₂²+||Π_plane T^o||₂²
        ≤ ||u||₄⁴.                                  (F3)

The actual enstrophy production obeys P=−√X⟨d,C⟩/ν and α=P/X, with d=ν(Δ+K)w, w=ω/√X. For D=||d||²>0 we can replace ||C||² in the left side by ν² X α²/D. The case D=0 forces α=0; zero-denominator pairings are omitted, not divided by zero. No pressure work is inferred from the sign of α.

In our exact normalized shape equation use f=f_w=−divdiv(w⊗w)=−tr((∇w)²). Then P_f=p_w=−⟨H,w⊗w⟩ is precisely the FULL signed Hessian work, including trace. With smooth actual four-zone weights χ_i as before, f_i=−divdiv(χ_i w⊗w) and Σf_i=f_w; actual zone pressure works are P_i=−⟨H,χ_i w⊗w⟩. The mask derivatives belong to these currents. For the physical kinetic-power zone currents use f_i=u·∇χ_i instead; they are different current tests of the same p. Apply F3 to ANY actual linear combination of the family, retaining all cross terms. No autonomous region pressure, no pseudoinverse bound at a change of rank. Sharp interfaces require distributional integration or controlled smooth approximation; no L² bound on a delta surface is assumed. The actual four-zone membership/transport decomposition of VC7 remains valid.

## 3. Exact cumulative projection residuals (not separate reserves)

For the block [s_j,t], t=t_(j+L), use the actual normalized rescaled fields in each true record i: viscosity 1, ℓ_i=ν²/R_i, h_i=ν³/R_i², τ=(r−t_i)/h_i. Write U,p,w,d,α,X for the rescaled fields in formulas below. Define a_i=(t−r)/h_i≥0, g_i=a_i f_w. The Hilbert space is the direct sum of the actual rescaled time-space L² spaces on these partial/full records. Write ||·||_H, ⟨·,·⟩_H for its norm/pairing. Set

    k=|U|², g=(g_i), F_test=||g||_H²,
    P_blk=⟨p,g⟩_H, K_blk=⟨k,g⟩_H,
    A_prod=Σ∫ α dτ, D_X=Σ∫ ||d||₂²/X dτ,
    Plane=Σ∫||Π_plane T^o||₂² dτ,
    Credit=Σ∫||U||₄⁴ dτ.

All signed contributions are taken before squaring. In particular P_blk=∫_(s_j)^t(t−r)p_w(r)dr in original variables, because the exact rate-squared p_w scales by h_i^(-2). The same actual pressure receiver is being integrated; multiplication of the test by the terminal kernel is not an independently chosen time weight for the stress. The unweighted production pairing is A_prod=−⟨C,d/√X⟩_H (viscosity 1), including returns.

For F_test,D_X>0 orthogonal projection onto the exact space-time test g and onto d/√X gives a nonnegative residual

    Res = ||p−(P_blk/F_test)g||_H²
        +(1/2)||p+k−[(P_blk+K_blk)/F_test]g||_H²
        +2||C+(A_prod/D_X)d/√X||_H².

Thus the FULL exact block common source identity is

    [P_blk²+(P_blk+K_blk)²/2]/F_test +2A_prod²/D_X
                      +Plane+Res = Credit.          (F4)

If a test is zero, omit its projection (keep the full norm as residual). This keeps the geometric test, its signed trace correction, and true transport in a single identity. It is not a new loss deducted from kinetic energy or D9. It furnishes an additional upper on the same pressure receiver, not an additive bound to U7.

For any proved lower Res≥r₀≥0, put B=Credit−Plane−2A_prod²/D_X−r₀. Then F4 and the elementary quadratic identity P²+(P+K)²/2=(3/2)(P+K/3)²+K²/3 give

    P_blk≤[-K_blk+√(6 F_test B−2 K_blk²)]/3.          (F5)

If the radicand is negative, the supposed data are inconsistent. The full actual K_blk is signed; no hypothetical favorable trace sign is imposed.

## 4. A strict additional full-pressure residual on actual A blocks

We prove a useful dichotomy: either the pressure receiver is small in the block or a strictly positive linear part of this FULL scalar capacity cannot align with it. This is independent of the earlier lower growth requirement used to derive θ_M.

Use late A constants from C5–C7 and VC8–VC11. Credit≤C_C L with C_C=C_u(M)^4 H_time; a_i≤H_time. On the productive E_good of C7 in every complete interior record, measure ≥e_M/2 in rescaled time, λ=||C||²/X≥λ_min and X≥2/L_M (VC8). Hence

    ||k||₂²=||U||₄⁴≥3||C||₂²≥6λ_min/L_M,
    k_min=√(6λ_min/L_M)>0.                         (F6)

First establish a local geometric property of the real vortex current f_w. The actual regular-prefix A estimates bound uniformly ||f_w||₁≤||∇w||₂², ||f_w||₂, and its Lipschitz norm on late rescaled records. For the last bound, here are details of the extra past smoothing rather than an invented hypothesis. C5 and VC11 give uniform derivatives through order 3 of U and an integrated squared order-4 bound on the preceding record, in the current normalized units (fixed rescaling factors). In particular ||∇U||∞ is bounded by the homogeneous Agmon inequality applied to ∇U. For integer m≥4, differentiating the actual NS and cancelling pure transport gives

    (||∇^m U||₂²)' + ||∇^(m+1)U||₂²
          ≤ C_m ||∇U||∞ ||∇^m U||₂².

For completeness the remaining Leibniz terms pair ∇^mU with products ∇^(a)∇U and ∇^(b)∇U, a+b=m−1. Gagliardo–Nirenberg between ||∇U||∞ and ||∇^mU||₂ with exponents a/(m−1), b/(m−1) puts the products in L² and gives the displayed right side. The pressure projection vanishes against the solenoidal derivatives. Choose a real point of bounded order-4 norm in the first half of the preceding full record by its integral; integrate the m=4 inequality to bound order 4 and its integrated order 5. Choose a point in the second half of the preceding record for order 5 and propagate with m=5. The preceding record has a uniform positive duration and the time to the end of the current record is uniformly bounded in these units. Thus derivatives of U of orders 4 and 5 are bounded throughout the current late record. Agmon on ∇²U and ∇³U gives uniform ∇w and ∇²w in L∞ using X≥2/L_M. Consequently the claimed Lipschitz bound for f_w=−tr((∇w)²) holds. Only genuine past regular values have been used.

Here is an elementary **two-sign lemma** for this actual f. Fix any f₀>0. If ||f||₂≥f₀, its uniform L¹ bound implies sup|f|≥f₀²/||f||₁, so there is a point where |f|≥a₀>0 (take half that bound). Its Lipschitz bound gives a ball of fixed radius r₀>0 on which f has one sign and amplitude ≥a₀/2. This yields a fixed signed mass m₀>0. For a smooth cutoff φ_R equal to one on the ball of radius R about that point, zero outside radius 2R, 0≤φ_R≤1,

    |∫ f φ_R|=|−∫ (w⊗w):∇²φ_R|≤C/R²

because ||w||₂=1 and f=−divdiv(w⊗w). Choose R≥r₀ sufficiently large that C/R²≤m₀/2. Then the opposite sign has mass ≥m₀/2 in the support of φ_R. By Cauchy both sign parts have positive uniform L² lower bounds. With the uniform L² upper of f, this gives ε_f(M,f₀)>0 such that

    min(||f_+||₂²,||f_-||₂²)≥ε_f ||f||₂².
    For every nonnegative k and any real c,
    ||k−c f||₂² ≥ ε_f ||k||₂².                     (F7)

The second follows by projecting k onto f: |⟨k,f⟩|≤||k||₂ max(||f_+||₂,||f_-||₂). The sign lemma uses the actual differential structure of the vortex current and its real normalized smoothness, not a generic assertion about arbitrary zero-mean scalars. No finite global L² bound of normalized U is assumed.

Now fix any ε₀>0 and consider the TRUE block test g=a_i f. If F_test<ε₀ L, Cauchy and F2 give the direct small-current alternative

    |P_blk|≤√(F_test Credit)≤ L√(ε₀ C_C).            (F8)

If instead F_test≥ε₀ L, the common block projection coefficient β=K_blk/F_test satisfies |β|≤√(C_C/ε₀)=B_β from ||k||_H²=Credit. On E_good select f₀=k_min/(2 B_β H_time). If ||f||₂<f₀ then ||β g||₂≤k_min/2, so ||k−β g||₂≥k_min/2. If ||f||₂≥f₀, F7 and F6 give ||k−β g||₂²≥ε_f k_min². This holds at every actual E_good, even if a_i=0. On all other times the squared residual is nonnegative. Summing over the interior full records gives

    ||k−(K_blk/F_test)g||_H² ≥ δ_k(M,ε₀)(L−2),
    δ_k=(e_M/2) k_min² min(1/4,ε_f)>0.

If the large-current case of F7 never occurs, take the first alternative and the corresponding positive constant. The pressure parts of Res in F4 obey exactly, with perpendicular denoting orthogonal removal of the shared block test g,

    ||p_perp||²+(1/2)||p_perp+k_perp||²
      =(3/2)||p_perp+k_perp/3||²+(1/3)||k_perp||².

Hence in this second block alternative

    Res≥ (δ_k/3)(L−2).                              (F9)

This is a new strictly positive, independent cumulative residual of the FULL pressure/kinetic-trace/current alignment. It is obtained on the SAME genuinely productive records as the geometric and spectral deficits, not from separate worst-case alignment tests. It cannot be added to D9 as a new physical dissipation; it lowers the actual available full pressure capacity in F4–F5 instead.

In addition, the actual signed production and C5 give A_prod≥(L−1)(l+b_M), D_X≤D_X,M L (VC11). The incomplete first record starting at s_j contributes nonnegatively. Thus in the non-small-current case the exact B in F5 may be upper bounded by

    B ≤ Credit−Plane−2(l+b_M)² (L−1)²/(D_X,M L)
                     −(δ_k/3)(L−2).                (F10)

Both deductions are genuinely linear for any fixed M and ε₀. They arise from distinct components of the same full orthogonal tensor capacity, not from independent dissipations.

## 5. Attack the strict θ_M comparison without changing the numerator

The exact full signed response in A8b is

    ℛ = ||r||₂² + p_w−α²/2+2νc_comp−2D.

Set G_signed=2Σ∫ a_i (||r||₂²−α²/2+2c_comp−2D) dτ in normalized variables. This retains all actual geometric and spectral terms with the same signs, not just favorable events. Then the SAME necessary block response is

    2∫_(s_j)^t (t−r)ℛ dr = G_signed+2 P_blk
                           ≥ θ_M L−C_edge.         (F11)

F5 and F8–F10 prove the independent upper

    G_signed+2P_blk
       ≤ G_signed+2 L√(ε₀ C_C)       for small current,
       ≤ G_signed+(2/3)[−K_blk+√(6 F_test B−2 K_blk²)]
                                            otherwise. (F12)

In the second line use the upper B of F10 or the stronger measured residual/transport/plane values. F_test and Credit are O_M(L) by VC11 and the actual A derivative bounds. This gives another finite linear upper with a genuine strict pressure-capacity deduction. It is valid to independently use U7 with its compatible/incompatible pressure square and take the smaller of the two upper bounds for the same F11. It is NOT valid to add D9 losses again to these pressure-current upper bounds, since F11 already incorporates the very same full pressure work.

To finish A it remains to show that one of these upper expressions, including the actual trace cross term K_blk and G_signed, has liminf divided by L strictly below θ_M on common growing late blocks (or some sufficiently long block with the edge constant allowed for). The F9 residual is positive but its size relative to the required total is not established. In the first alternative the small pressure channel cannot supply order-one large compensation, but the remaining signed geometry can still supply it. In the second the finite source capacity is reduced, but the unclosed behavior of Credit, K_blk and G_signed cannot be replaced by assumed signs. This is now a precise independent inequality, not a proof of full A exclusion.

## 6. NEMESIS: actual archived full-field snapshots

Four actual saved periodic trigonometric full fields, padded above 4K. Recompute the complete pressure, actual independent Leray nonlinear acceleration, exact vortex current and full orthogonal tensor shares. The trace and deviatoric zero mode together are retained separately in periodic spatial averages. This is not a continuum time integration or an application of R³ constants to a torus.

| Field | full p share | transverse trace share | actual full p_w | G signed instant | exact ℛ | upper using full cap |
|---|---:|---:|---:|---:|---:|---:|
| n80half/initial.f64 | 0.12331 | 0.355558 | -89.3658 | 3378.16 | 3288.79 | 10898 |
| n80half/record_1.f64 | 0.235868 | 0.324655 | -7870.28 | 8101.07 | 230.795 | 35574.8 |
| n96/record_1.f64 | 0.235843 | 0.324641 | -7867.71 | 8102.91 | 235.199 | 35749.9 |
| n96/end.f64 | 0.23116 | 0.318085 | -9127.11 | 9673.87 | 546.761 | 49507.1 |

Max abs full stress split error 1.06e-09; max abs full orthogonal residual identity error 1.22e-09; max abs pressure current vs Hessian 3.64e-12. Full raw values and residuals in results.json.

For the actual N96 first record the full pressure share is 23.58%, transverse trace share 32.46%, and p_w≈−7867.71, but the other signed geometric terms total +8102.91 so ℛ≈+235.20. Even a strongly negative pressure channel does not guarantee a negative common response. The full norm-based upper remains much larger than the actual signed response, which explains why this upper alone cannot close θ_M. Its value is not a prediction. The N96 warning remains REFINE.

DOKAZANO: F1–F12, the full trace decomposition, exact joint block identity, small-current or strictly positive residual dichotomy in A, and the independent signed upper with actual trace and transport. NUMERIČKI: four actual instantaneous diagnostics. OPEN: independent strict mean below θ_M for the entire still-permitted class of A, and B. ¾D₃ untouched.
