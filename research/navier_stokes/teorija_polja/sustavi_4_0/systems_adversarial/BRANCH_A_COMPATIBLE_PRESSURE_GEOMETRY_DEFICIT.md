# Branch A — joint pressure/geometric deficit with exact finite temporal and spatial memory

Continuation of 23056923 and the user's DRNAS_Globalni_smjer_tlak_i_cestice(1).pdf, especially its physical distance and material-history discussion. The full unforced R³ 3DNS, with one canonical pressure and all returns. No new field evolution, no arbitrary independent forcing, no use of ¾D₃. All claims below are on smooth prefixes; the A-specific bound is necessary for a hypothetical A path. GLOBAL REGULARITY OPEN.

## 1. Integrate the actual tangent *before* estimating it

Use the notation of BRANCH_A_FINITE_MEMORY_JOINT_RESPONSE and BRANCH_A_PRESSURE_COMPATIBLE_PROJECTION_AND_TANGENT. X=2Z, w=ω/√X, α=P/X, K=||∇w||₂², b=α−νK, Q=(α+νK)', r=(S−αI)w, d=ν(Δ+K)w. The signed spatial compression is c_comp. Let a=χᵀSχ, ξ=P_perp Sχ, C₀ the tracefree planar restriction, with χ=ω/|ω| where nonzero; ⟨f⟩_w=∫|w|²f. Write h=νχ·Δω/|ω|, g=νP_perp Δω/|ω| (zero-weight extension as in the earlier reports), M_mix=Σ_l (∂l S)(∂l w).

Define the nonnegative geometric storage F and signed concentration term V by

    F=(3/2)||r||₂²+Bperp/6+Cplane/3,
    V=∫|ω|⁴/X,
    B=F−V/6+Dp,
    ℛ=Q+α²/2=B+2νc_comp−2||d||₂².

Here Dp=−⟨H^o,(ω⊗ω)^o⟩/X, H^o=H+qI/3, q=−Δp. Let A(z,r)=[X(z)/X(r)]² exp(−2ν∫_z^r K) be the actual scalar propagator of (M3), not a new selected time weight. The tangent in (P9) satisfies

    −⟨u_t,Π L_resp⟩+α Dp = Dp'/2+(α+b)Dp.

Consequently, exactly for every source cutoff s≤r,

    2∫_s^r A(z,r)[−⟨u_t,Π L_resp⟩+α Dp](z) dz
       = Dp(r)−A(s,r)Dp(s).                       (D1)

No positivity or norm bound for the velocity tangent was required. The actual Navier–Stokes tangent, cubic, transport and viscosity terms are therefore absorbed by the identical endpoint pressure response, with the old endpoint retained.

Likewise from the material amplitude equation,

    V'/2+(α+b)V=⟨(2a+α+2h)|ω|²⟩_w.

Undo the signed concentration term in U=F−V/6 at the same time. The exact geometric equation is

    F'/2+(α+b)F = S_F,
    S_F = G_F −(3/2)ν||∇r||₂² −⟨H,T_shape⟩,        (D2)
    G_F = ⟨(α−a)|ξ|²/6+(2a+α)|C₀|²/3−ξᵀC₀ξ⟩_w
        −3ν⟨r,M_mix⟩
        +⟨ξ·[(C−aI)g+νΔSχ]+h|ξ|²⟩_w/6
        +⟨−2ξᵀC₀g+ν C₀:ΔS+h|C₀|²⟩_w/3,
    T_shape=(3/2)sym(r⊗w)+|w|²[sym(ξ⊗χ)/6+C₀/3].

C is the plane strain restriction. The homogeneous factor is the same A, even across a negative return. Thus F(r)=A(s,r)F(s)+2∫_s^r A(z,r)S_F(z)dz. This is equivalent to integrating (M2) with (D1); no recharging or dropping the tangent.

## 2. One exact pressure-concentration square, including the compatible part

Set O=(ω⊗ω)^o. Since ||O||₂²=(2/3)∫|ω|⁴,

    Dp−V/6 = ||H^o||₂²/X − ||O+2H^o||₂²/(4X).     (D3)

This coefficient is forced by the existing −V/6 in the shared Q. No new arbitrary weight. For the projector Π_H=(3/2)M* M of (P3), H^o is in its range; hence

    ||O+2H^o||₂² = ||(I−Π_H)O||₂²
                        + ||Π_H O+2H^o||₂².       (D4)

The second is a genuine mismatch of the *compatible* vorticity tensor and actual pressure Hessian, not an independently chosen Hessian. The first is the part of vortex geometry with which no Hessian can cancel. More explicitly write η=||Π_H O||₂/||O||₂, γ=−⟨Π_H O,H^o⟩/(||Π_H O||₂||H^o||₂) when defined:

    ||O+2H^o||₂²/(4X)
      = (1−η²)V/6
        + (||Π_H O||₂−2||H^o||₂)²/(4X)
        + (||Π_H O||₂||H^o||₂/X)(1−γ).             (D5)

At zero norm the corresponding cross term is zero. This separates incompatible geometry, amplitude mismatch and signed directional mismatch, but their sum is exactly one square. The same relation holds for any other compatible deviatoric Hessian used below. It does NOT prove that Dp−V/6 is always negative, nor pay for these squares a second time from kinetic energy. Full H in D2 retains its trace −qI/3.

## 3. Finite physical pressure radius, with full trace retained

The supplied PDF treats the physical distance from a receiver to the source. We can remove distant *deviatoric* contributions here with explicit errors in A, after D1, without bounding the absolute tangent terms.

For each source time z in record I_i and length scale ℓ_i=ν²/R_i, set B_i=Λℓ_i, Λ>0 fixed. Let H_far^o(z) be convolution of q(z) with the actual deviatoric Newtonian Hessian kernel restricted to |y|>B_i. It is itself Hessian-compatible: the Newtonian potential of uniform density on the ball of radius B_i is

    Φ_B(r)=1/(4πr) outside,
           3/(8π B)−r²/(8π B³) inside.

Φ_B and its first derivative match across the boundary, and its inside Hessian is isotropic. Therefore H_far^o=(∇²(Φ_B*q))^o has exactly the stated kernel. Define H_near^o=H^o−H_far^o and H_loc=H_near^o−qI/3. Then H=H_loc+H_far^o; H_loc need not itself be a full Hessian, but preserves the entire actual pressure trace. Both deviatoric pieces lie in the same Hessian-compatible subspace. Radius is constant within each record; no derivative of this split is taken, and no jump term enters D1–D2.

Since ||q||₁≤||S||₂²+||ω||₂²/2=X and the far kernel Frobenius norm is √6/(4π |y|³),

    ||H_far^o(z)||_∞ ≤ √6 X/(4π B_i³)
                    ≤ C_f Λ^(−3) h_i^(−2),        (D6)
    C_f=√6/π, h_i=ν³/R_i², X≤4R_i.

Here the ∞ norm uses the matrix Frobenius norm. In particular |Dp_far|≤C_f Λ^(−3) h_i^(−2) since ||w||₂²=1. Write Dp_near=−⟨H_near^o,O⟩/X and complete (D3) using H_near^o; Dp_far is included as a separately bounded signed error. This bounds only the direct distant source contribution. Its earlier effects are retained in the actual u, w, S, g, h and all other terms.

## 4. Explicit uniform cumulative error from old memory and far pressure

In A use the improved constants of (P10)–(P12): C_B=C_S^(3/2)/(3√3), c=C_S⁶/6912, D_M=C_B(8M)^(1/4) for bound R_i m_i/ν³≤M. Put L_M=1/2+8cM, H_time=16cM², K_M=64cD_M⁴/3 as in M4–M8, with s_i the actual anchor in the last upcross of each record. Then X∈[2R_i/L_M,4R_i] on I_i, ν∫_I_i K≤D_M⁴, and T−t_i≤H_time h_i. All signs and all returns allowed.

Because F≤⟨|S|²⟩_w (expand |S|²), Sobolev and ||∇S||₂²=XK/2 give

    0≤F≤(C_S³/2) X K^(3/2).
    F(s_i)≤F_anchor h_i^(−2), F_anchor=2 C_S³ K_M^(3/2).

For r∈I_k, s=s_(k−m), M6 therefore supplies a smaller old-F bound

    0≤A(s_(k−m),r)F(s_(k−m))
      ≤4 L_M² F_anchor 64^(−m) h_k^(−2).

Next, by Cauchy applied to the three nonnegative terms defining F and the tensor norms, ||T_shape||₁≤√(2F)≤C_S^(3/2)√X K^(3/4). Temporal Hölder with ∫_I_i X²≤8Mν³ gives

    ∫_I_i ||T_shape||₁≤T_M,
    T_M=C_S^(3/2)(8M)^(1/4)D_M³.

Consequently

    ∫_I_i |⟨H_far^o,T_shape⟩|
       ≤ C_f T_M Λ^(−3) h_i^(−2).                 (D7)

The same true propagator A(z,r) between source record i and receiver k≥i is bounded by 4L_M² 4^(−(k−i)), even if the flow returns below its prior record. Since h_i^(−2)/h_k^(−2)=16^(−(k−i)), summing this signed-work error uses the convergent geometric series Σ_(d≥0)64^(−d)=64/63. For a late block of L records ending at t=t_(j+L), receiver times r in J_k=I_k∩[s_j,t], the factors t−r and |J_k| are each at most H_time h_k. Thus

    E_old = 2Σ_k∫_J_k (t−r)A(s_(k−m),r)F(s_(k−m)) dr,
    0≤E_old≤C_old L 64^(−m),
    C_old=8 H_time² L_M² F_anchor,

    |E_far|≤C_far L Λ^(−3),
    C_far=H_time² C_f [2+16 L_M² T_M(64/63)].        (D8)

The first component of E_far is the direct receiver term 2∫(t−r)Dp_far; the second is 4Σ∫(t−r)∫ A(−⟨H_far^o,T_shape⟩). Both actual signs retained until taking this final error bound. No uniform bound on the instantaneous tangent or positive part of the full source was needed.

## 5. The cumulative pressure/geometric deficit with one compatible square

Use ∫∫ for Σ_(k=j)^(j+L−1)∫_(J_k) (t−r)∫_(s_(k−m))^r A(z,r)(·)(z) dz dr, and ∫_block for ∫_(s_j)^t (t−r)(·)(r) dr. The signed available work and the nonnegative deficit are

    Available = 4∫∫ [G_F−⟨H_loc,T_shape⟩]
                   +2∫_block [||H_near^o||₂²/X+2νc_comp],

    Deficit = 6ν∫∫ ||∇r||₂²
                   +∫_block ||O+2H_near^o||₂²/(2X)
                   +4∫_block ||d||₂².              (D9)

The square may be split exactly as (D4),(D5) for H_near^o. Diffusion-mixed terms in G_F remain signed; no double counting of this square, d or ∇r. By D1–D3 and the Duhamel formula for F,

    2∫_block ℛ=Available−Deficit+E_old+E_far.         (D10)

Combining (A8b) with the explicit errors proves the desired *necessary cumulative inequality on any hypothetical A path*, θ_M=log 2+4b_M+δ_M with the improved constants:

    Available−Deficit ≥ L[θ_M−C_old64^(−m)−C_farΛ^(−3)]
                       −C_edge,
    C_edge=B_M+log 2+4b_M+2δ_M.                    (D11)

Equivalently Deficit≤Available−that same necessary lower. This is not a universal upper on Available−Deficit; the required **independent upper** strictly below the threshold is still OPEN. For any positive margin, m and Λ can both be fixed (depending on M and the margin), independently of the late block. There is no need to control distant pressure or arbitrarily old tangent histories at the same time as the critical source. The physically local joint deficit now has three explicitly visible nonnegative components.

## 6. Four real material/active zones: square before partition, no lost cross terms

At every actual time use the four disjoint indicators (C and M instantaneous core and transported label): CM, C(1−M), (1−C)M, (1−C)(1−M). Fractional numerical weights use the same products and sum to one. Partition all spatial densities in G_F, the actual pressure contractions, compression and squares only after forming the true fields. In particular H_near^o=sum_i H_near^o[q_i] with q_i=χ_i q; keep the entire tensor sum inside |O+2Σ_i H_near^o[q_i]|² before summing over receivers χ_j. Cross terms are retained; no isolated subfluid or masked Poisson evolution. D4 is a global L² orthogonality identity. If the projected pieces are separately reported within a zone, their local cross term has to remain (it sums to zero over all four zones). The partition itself is not differentiated; no material-boundary terms are silently omitted.

The PDF's material variation identity (7) concerns ||D_tω|| and follows actual particle labels. It is a useful independent diagnostic of recruitment and returns; it cannot be added to D9 as a second paid loss. In particular dynamic core membership is not a fixed material label. The PDF's shell-averaged H and inverse-energy clock (5) use a different numerator and clock, not identified with the A-specific D11. The finite-distance result above uses the common physical idea with the exact numerator of this work.

## 7. Numerical recombination of existing full-pressure fields (not a new simulation)

The archived alpha_K_shape/results.json (db713f8d; four selected N96 and N80half record snapshots, normalized periodic spatial averages) includes V, q norm, Dp and the dual norm. From them compute the **full** Hessian version of D3–D5 (Λ=∞) by exact algebra. These are pointwise-in-time recombinations of measured tensors, not a new direct quadrature of the time-block D9.

| Field | Hessian credit ||H^o||²/X | incompatible loss | compatible loss | Dp−V/6 |
|---|---:|---:|---:|---:|
| n80half/record_1.f64 | 32498.07613 | 32752.48521 | 21098.88639 | -21353.29547 |
| n96/initial.f64 | 17012.14580 | 14787.57709 | 7016.39063 | -4791.82192 |
| n96/transition_1.f64 | 19955.43234 | 16631.68080 | 8268.12023 | -4944.36869 |
| n96/record_1.f64 | 32483.77793 | 32724.35505 | 21123.97089 | -21364.54801 |
| n96/end.f64 | 31139.44588 | 35087.99797 | 22241.30333 | -26189.85541 |

The incompatible and compatible losses both grow on this stress trajectory; the actual pressure-concentration pair is strongly negative at the first record and still more negative at the N96 spectral-warning endpoint. This does not make the entire Q negative: the positive deformation components of F can compensate. The decisive comparison in D11 includes that actual geometry, trace work and signed compression. No numerical claim about arbitrary A or B.

DOKAZANO: D1–D11 under scope, compatible square and two quantitative tail errors, retaining all four zones. NUMERIČKI: recombination only of archived full-field snapshots. OPEN: independent upper of the exact Available−Deficit below θ_M on at least one sufficiently long late block of any A path. GLOBAL REGULARITY OPEN; ¾D₃ untouched.
