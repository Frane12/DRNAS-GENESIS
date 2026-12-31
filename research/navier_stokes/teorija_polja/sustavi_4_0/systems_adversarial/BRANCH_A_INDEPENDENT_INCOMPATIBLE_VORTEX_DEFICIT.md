# Branch A — an independent positive incompatible-vortex deficit per complete interior record

Continuation of BRANCH_A_COMPATIBLE_PRESSURE_GEOMETRY_DEFICIT.md at 6602a336. Full unforced incompressible R³ NS, real smooth prefixes, true canonical pressure, no additional forcing or reserve. The result below gives a genuine independent lower bound on ONE existing component of the negative square in D9, not a second loss. GLOBAL REGULARITY OPEN.

## 1. Differential compatibility of a rank-one vortex tensor

Let ω=curl u, div ω=0, X=||ω||₂², and O=(ω⊗ω)^o=ω⊗ω−|ω|² I/3. Superscript o denotes tracefree part. As in P3, Π_H=(3/2)M* M is the orthogonal projection of symmetric tracefree matrix fields onto the deviatoric Hessian-compatible subspace, where M has symbol k⊗k/|k|²−I/3. Put O_perp=(I−Π_H)O.

For a symmetric tracefree tensor D define the first order compatibility operator

    K(D)_(kij) = ∂k D_ij−∂i D_kj
              +(δij ∂l D_kl−δkj ∂l D_il)/2.         (C1)

For D=(∇²φ)^o, the first two derivatives give −(δij∂kΔφ−δkj∂iΔφ)/3 and div D=(2/3)∇Δφ. Hence K(D)=0. Thus K(O)=K(O_perp) in distributions. This holds for the actual pressure Hessian-compatible range by Fourier multiplier directly as well.

For the special rank-one O and div ω=0, expand (C1):

    K(O)_(kij)=∂k(ω_i ω_j)−∂i(ω_k ω_j)
                 +δij β_k−δkj β_i,
    β_k=((ω·∇)ω_k−∂k|ω|²)/2.

In a fixed orthonormal frame chosen at a nonzero point so ω=(R,0,0), R=|ω|, write A_ij=∂jω_i. Then

    K_(231)=R(A_32−A_23),
    2K_(311)=2R A_13−R A_31,
   −2K_(211)=R A_21−2R A_12.

These are precisely the three components of curl(|ω|ω) in that frame. The differentiation is in a fixed frame at the point, NOT a changing eigenframe. At ω=0 the derivative of the C¹ map ω↦|ω|ω vanishes, and ∇O=0 there. Hence the invariant pointwise inequality is

    |curl(|ω|ω)| ≤ 2 |K(O)|.                        (C2)

This is the key additional geometric constraint. If O were exactly compatible, curl(|ω|ω)=0. Testing against the actual velocity,

    ∫|ω|³ = ⟨curl u,|ω|ω⟩
            = ⟨u,curl(|ω|ω)⟩ = 0.

On smooth finite-energy decaying fields the integration by parts is justified by cutoffs and Hölder (u∈L⁶, |ω|ω∈L^(6/5), its derivative in L^(6/5)); it also extends under these integrability assumptions. Thus nonzero ω cannot have a completely compatible O. An exactly compatible rank-one tensor is not merely disfavored in measured fields: it is forbidden for actual nonzero solenoidal vorticity on R³.

## 2. A quantitative gap that uses the actual finite spatial derivatives

The incompatibility norm has a positive quantitative lower bound in the presence of bounded derivatives and nonzero L³ vorticity. By Frobenius triangle/Cauchy, |K(D)|≤5|∇D|: each of the two direct terms costs |∇D|; the divergence term costs at most √3|div D|≤3|∇D|. Also |∇O|≤2|ω||∇ω| by orthogonal trace removal. Thus

    ||K(O)||₁ ≤10||ω||₂||∇ω||₂,
    ||K(O)||₂=||K(O_perp)||₂
            ≤5||∇O_perp||₂
            ≤5||O_perp||₂^(1/2)||ΔO||₂^(1/2).

The last step is Plancherel/Cauchy plus commutation of Π_H with derivatives and its norm ≤1. Interpolation gives

    ||K(O)||_(6/5) ≤ ||K(O)||₁^(2/3)||K(O)||₂^(1/3).

Since ||u||₆≤C_S||ω||₂ by solenoidality and Sobolev, (C2) yields

    ||ω||₃³ ≤ C_* ||ω||₂^(5/3)||∇ω||₂^(2/3)
                    ||O_perp||₂^(1/6)||ΔO||₂^(1/6),
    C_*=2 C_S 10^(2/3)5^(1/3).                     (C3)

Equivalently, on nonzero sufficiently regular fields,

    ||O_perp||₂ ≥
      ||ω||₃^18 / [C_*^6 ||ω||₂^10 ||∇ω||₂^4 ||ΔO||₂]. (C4)

A vanishing denominator with nonzero numerator is excluded by C3. C3 follows from homogeneous R³ Sobolev and elementary interpolation; no nonlocal projection L¹ estimate is assumed. The norms in the denominator are actual spatial derivatives, not arbitrary independently chosen amplitudes.

### Important adversarial limit: no uniform gap for arbitrary initial geometry alone

One cannot discard the derivative factors and claim a universal fixed fraction. Here is a smooth legal R³ counterfamily. Choose nonzero real compact smooth scalar f(x₁), g(x₂,x₃), and f_L(x)=f(x₁)g(x₂/L,x₃/L). Take a mean-zero smooth periodic scalar σ with σ² as close to 1 in periodic L² as desired (smooth approximation of equal-duration +1 and −1); choose its periodic primitive h. For n large put

    ω_(n,L)=curl(e₃ f_L(x) h(nx₂)/n)
       = (f_L σ(nx₂)+n^(-1)∂₂f_L h(nx₂),
                       −n^(-1)∂₁f_L h(nx₂),0).

Each is smooth, compactly supported, exactly divergence-free, and is the curl of a legitimate smooth finite-energy velocity u=curl(−Δ)^(-1)ω; low-frequency integrability follows in particular from the compact curl representation. For fixed L and σ, the n^(-1) corrections vanish in L⁴ and oscillatory averaging makes the relative L² error of O from f_L²(e₁⊗e₁−I/3) as small as the chosen periodic σ²−1 error. Meanwhile the latter tensor's Fourier mass has transverse frequency scale L^(-1); after change of variables, for almost every k₁≠0 the Fourier direction tends to ±e₁. Dominated convergence for the bounded projector gives

    ||(I−Π_H)[f_L²(e₁⊗e₁−I/3)]||₂ / ||f_L²(e₁⊗e₁−I/3)||₂ →0.

A diagonal choice of L, σ and n therefore gives ||O_perp||₂/||O||₂→0 despite exact solenoidality and smooth finite-energy velocities. These are allowed *initial fields*, not a claimed singular trajectory or a pressure-cancellation example. The extra derivative control at the genuine record scale is essential. C4 is consistent with the rapidly oscillating derivatives of this family.

## 3. Use the actual branch A past to obtain uniform control at productive times

All constants below depend only on the late A bound M and the universal Sobolev/Agmon constants. Use the improved c=C_S⁶/6912, C_B=C_S^(3/2)/(3√3), D_M=C_B(8M)^(1/4) from P10–P12. In A, R_i m_i/ν³≤M, L_M=1/2+8cM, H_time=16cM², h_i=ν³/R_i², and

    R_i/L_M≤Z≤2R_i,  ν∫_I_i K≤D_M⁴,
    3h_i/(64c)≤|I_i|≤T−t_i≤H_time h_i.

These were derived with all returns. For any late record i, rescale ONLY the diagnostic coordinates by ℓ_i=ν²/R_i and h_i=ℓ_i²/ν; U(y,τ)=ℓ_i u(x₀+ℓ_i y,t_i+h_iτ)/ν, Ω=curl_y U=h_i ω, viscosity 1. This is the actual full solution under the exact NS invariance, no truncation/alteration. Write Xtilde=||Ω||₂²=X/R_i, Ytilde=||ΔU||₂²=||∇Ω||₂², Btilde=||∇ΔU||₂²=||ΔΩ||₂². The preceding record and I_i in these units have Xtilde≤4, current I_i has Xtilde≥2/L_M, and their total time length is ≤4 H_time. The previous record has length ≥3/(16c) in these same units; on it ∫Ktilde dτ=ν∫K≤D_M⁴ and ∫Ytilde≤4D_M⁴.

Here is an elementary derivative bound from the full NS, avoiding an assumption of uniformly smooth normalized endpoints. Choose a real point in the preceding record with Ytilde≤Y_0:=64 cD_M⁴/3 by mean value. Differentiate the squared ΔU norm. Pressure drops against the solenoidal ΔU; expansion of Δ(U·∇U) retains the two derivative cross terms, while the pure advection integrates to zero. Consequently

    (1/2)Ytilde' + Btilde ≤ C∫|∇U||∇²U|²
                         ≤ C Xtilde^(1/2)Ytilde^(1/4)Btilde^(3/4)
                         ≤ Btilde/2+C' Xtilde² Ytilde.

The interpolation uses ||∇²U||₄²≤C_S^(3/2)||∇²U||₂^(1/2)||∇³U||₂^(3/2), and Young's inequality. Thus for a universal C₁,

    Ytilde'+Btilde≤C₁ Xtilde² Ytilde≤g₀ Ytilde, g₀=16 C₁.

Gronwall on the real interval from the preceding chosen point to the end of I_i gives

    sup_(I_i)Ytilde ≤Y_M=Y_0 exp(4g₀ H_time),
    ∫_(I_i)Btilde ≤ B_M^sharp=Y_0+4g₀ H_time Y_M.    (C5)

All these constants finite for fixed M; their numerical optimality not claimed. In particular no need to assume pointwise higher derivatives at every time or at the hypothetical first breakdown.

Let l=(log2)/2. The actual signed log balance gives ∫_(I_i)αtilde dτ=l+β_i≥l, with αtilde=h_i α. On the whole I_i, Ktilde≤L_M Y_M/2, hence |αtilde|≤A_M=2 C_B(L_M Y_M/2)^(3/4) by P10. Choose

    a_M=l/(2 H_time),   E={τ∈I_i: αtilde≥a_M}.
    |E|≥e_M=l/(2 A_M)>0.                              (C6)

Indeed the complement contributes at most l/2 including all negative returns, so ∫_E αtilde≥l/2. If any of these constants degenerate to zero, the required positive log growth is already impossible.

On E the true vortex stretching production is Xtilde αtilde. By Hölder and ||S_U||₃≤C_S^(1/2)Y_M^(1/4)=S_M,

    ||Ω||₃² ≥ Xtilde αtilde / ||S_U||₃ ≥ 2a_M/(L_M S_M).

By C5 and Markov, remove only times of unusually large Btilde: E_good=E∩{Btilde≤B_*}, B_*=2 B_M^sharp/e_M, has measure at least e_M/2. On these same real times, for Otilde=(Ω⊗Ω)^o,

    ||ΔOtilde||₂ ≤ 2||Ω||∞||ΔΩ||₂+2||∇Ω||₄²
                 ≤ L_O=2(C_Ag+C_S^(3/2))Y_M^(1/4)B_*^(3/4),

where ||Ω||∞≤C_Ag||∇Ω||₂^(1/2)||ΔΩ||₂^(1/2) is the homogeneous Agmon inequality, obtained by splitting the Fourier integral at a radius (low frequencies use |k|^(-2), high |k|^(-4)). With ||Ω||₂≤2, ||∇Ω||₂²≤Y_M, C4 gives uniformly on E_good

    ||(I−Π_H)Otilde||₂ ≥ κ_M>0,
    κ_M = (2a_M/(L_M S_M))^9
           / [C_*^6 2^10 Y_M² L_O].                 (C7)

This uses a genuine productive subset of every completed record, not hypothetical separate favorable times for pressure, shape and derivative bounds. The subgroup with rapidly oscillating direction needed for the static counterfamily cannot remove this bound while remaining in the same physically controlled A record regime. The constants can be extremely small, but strict positivity independent of i is enough for the qualitative result.

## 4. Independent cumulative lower bound for the EXISTING deficit D9

At every receiver time r, the near pressure Hessian used in D9 is Hessian-compatible (section 3 of 6602a336). Thus

    ||O+2H_near^o||₂²/(2X) ≥ ||O_perp||₂²/(2X).

This is a loss already in D9, not another kinetic price and not an additional negative square stacked on it. The actual dimensionless ratio transforms as ||O_perp||₂²/(2X)=h_i^(-2)||Otilde_perp||₂²/(2 Xtilde). For each full interior record i=j+1,...,j+L−2 in a block from s_j to t=t_(j+L), t−r≥|I_(i+1)|≥3h_i/(256c). On the good times above their actual measure is ≥(e_M/2)h_i and Xtilde≤4. Therefore

    ∫_(I_i)(t−r)||O_perp||₂²/(2X)dr
      ≥ δ_perp(M):=3 e_M κ_M²/(4096c)>0.            (C8)

The incomplete first receiver interval and final record are not required. Since all three components of D9 are nonnegative, the exact lower bound on that same D9 is

    Deficit ≥ (L−2) δ_perp(M),  L≥2.                (C9)

This is an independently proved *linear cumulative geometric deficit* on any hypothetical A trajectory. In particular it diverges along arbitrarily long late blocks. It is not inferred from a simulation, from the desired regularity, or from the earlier necessary log-growth threshold. The gap comes from solenoidality and compatible Hessian differential geometry, actual past smoothing on the natural A scale, and positive signed stretching over the true record.

Combining C9 with the previously proved D11 for fixed integers m≥1 and Λ>0 gives

    Available ≥ L[θ_M+δ_perp(M)
                     −C_old64^(−m)−C_farΛ^(−3)]
                   −C_edge−2δ_perp(M).             (C10)

Here θ_M=log 2+4b_M+δ_M from A8b. Choose m,Λ so that the two explicit errors are smaller than, for example, δ_perp/2. An independent upper mean for the SAME Available strictly below the new necessary threshold would exclude A. Neither C9 nor C10 proves that full deformation/trace/transport work cannot compensate this loss; that is the remaining OPEN step. Constants depend only on the fixed A bound, and can diverge if it is removed, so no extrapolation to B.

Four-zone accounting remains exactly as D9–D11: use the real pressure and full O+2H_near^o first, then partition by active/material membership and all cross terms. The incompatibility lower bound is global; it may not be independently charged in each zone. No assumption that any particular material group persists or has a favorable sign. The additional angular path cost in the supplied PDF is not added to C9. ¾D₃ untouched.

DOKAZANO: (C1)–(C10) in the stated scope; explicit static counterfamily rules out a sign/ratio-only universal gap, but actual A record scales force a uniform positive normalized lower. OPEN: independent upper of Available and therefore full A; B not excluded. GLOBAL REGULARITY OPEN.
