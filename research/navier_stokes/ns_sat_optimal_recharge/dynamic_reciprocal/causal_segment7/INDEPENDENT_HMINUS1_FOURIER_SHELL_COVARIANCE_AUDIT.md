# Independent centered H^-1 Fourier shell and spectral covariance audit

27 Dec 2026. **DOKAZANO**: exact shared shell covariance and root moment identities, normalized low/high constraints including stronger adverse-drift coexistence bounds, full signed physical shell evolution with moving boundary, and conditional exclusion of fixed absolute low-frequency domination. **OTVORENO**: actual cumulative transfer/phase restriction and global regularity. No additional J_E/A or reserved ¾D3 is spent.

Notation from prior centered mean and actual all-mask variance audits. Use real unforced R³ NS on every smooth nonzero preterminal compact prefix. U=||u||², Z=||ω||², A=||∇ω||², c=Z/U, K=UA/Z²≥1, p=P/Z, χ=UY/(νZ²), Y=P−νA=Z′/2, q=Sω, v=q−pω, V=||v||², L=−Δ, z=L^(−1)ω, G=∇z. Define

    C=⟨z,q⟩, C_v=C−pU, a=C/U, β=C_v/U=a−p,
    Ctilde=C/(νZ), δ=C_v/(νZ)=Ctilde−K−χ,
    G_q=∇L^(−1)q, H=G_q−aG=∇L^(−1)w, w=q−aω=v−βω,
    M_H=||H||², D_H=||∇H||², μ_H=D_H/M_H where M_H>0,
    d0=U²/(2ν²Z³), ζ=d0 V, η_H=cd0 M_H, r=UZ/ν⁴ actual.

Use unitary Fourier c0=(2π)^(-3/2). G∈L² and ||G||²=U. Although separate potentials need not be in L² at zero frequency, these gradients and all indicated homogeneous H^-1 pairings are meaningful: q=div(u⊗ω), and u⊗ω∈L² on each smooth compact prefix. In particular ⟨H,G⟩=0 EXACTLY. Since w=v−βω and v⊥ω in L²,

    D_H=||w||²=V+β² Z,   d0D_H=ζ+δ²/2,
    μ_H/c=(ζ+δ²/2)/η_H when η_H>0.

If η_H=0, then w=0 and ζ=δ=0; use the undivided identities rather than define a ratio.

## 1. Exact shell covariance and root inequalities

For a measurable spectral shell S (the same shell for all fields), write moments j=0,1,2 when finite,

    U_j(S)=∫_S |k|^(2j−2)|ωhat|²,
    Q_j(S)=∫_S |k|^(2j−2)|qhat|²,
    C_j(S)=Re∫_S |k|^(2j−2) qhat·conj ωhat,
    H_j(S)=∫_S |k|^(2j−2)|qhat−a ωhat|².

Then EXACTLY

    H_j(S)=Q_j(S)−2a C_j(S)+a² U_j(S),
    |sqrt(Q_j(S))−|a|sqrt(U_j(S))|≤sqrt(H_j(S))
       ≤sqrt(Q_j(S))+|a|sqrt(U_j(S)).

Both bounds are elementary triangle/reverse triangle in the same weighted shell Hilbert space; retain the signed covariance C_j in any sharper evaluation. The same actual mean a=C/U is used in every shell. Re-centering each shell at its own mean would change the field and loses its transfer. In particular U_0=U, U_1=Z, U_2=A globally, H_0=M_H, H_1=D_H. The j=2 statement requires its actual finite moment; this is valid on sufficiently smooth compact prefixes but not assumed uniform.

For low/high split |k|≤Λ=ρ sqrt c, normalized η_L/H=cd0 H_0(L/H), u_L/H=U_0(L/H)/U, so η_L+η_High=η_H and u_L+u_High=1. Use D_L/H=H_1(L/H). Then

    d0 D_High ≥ (ζ+δ²/2−ρ² η_L)_+
              ≥ (ζ+δ²/2−ρ² η_H)_+,
    η_High≤(ζ+δ²/2)/ρ².

If N_H=H_2(total) finite, the high-shell Cauchy inequality supplies lower high mass as well:

    μ_H/c ≤ρ²(1−f_H)+sqrt[f_H N_H/(c² M_H)],
    f_H=H_0(High)/M_H=η_High/η_H.

No missing fourth H moment may be assumed bounded. In particular if μ_H/c is large, an actual high-gradient cost is forced; it is not paid by the original energy integral alone.

## 2. Exact centered mean covariance with the kinetic spectral spread

Because H⊥G,

    ⟨H,(L−c)G⟩=⟨w,ω⟩=−β Z,
    ||(L−c)G||²=A−2cZ+c²U=(K−1)Z²/U.

Using β=νcδ, Cauchy gives the strong undivided constraint

    δ² ≤ 2(K−1) η_H.

This is stronger than treating C_v as an arbitrary H^-1 projection when K approaches 1. For a common countable spectral partition with actual shell energy, set

    κ_S=(1/U)∫_S (|k|²/c−1)² |uhat|²,
    η_S=cd0 H_0(S).

The exact signed mean pairing is the sum of shell pairings, so

    |δ|/sqrt2 ≤ Σ_S sqrt(η_S κ_S),
    Σ_S κ_S=K−1,  Σ_S η_S=η_H.

These retain the actual covariance distribution. For the low/high split, if μ_H/c≤ε and η_H>0, then in particular

    |δ|/sqrt(2η_H)≤sqrt[(η_L/η_H)κ_L]+sqrt(ε κ_High)/ρ.

This need not be saturated by a single field; it is a necessary bound, not a fictional independent choice of shell phases. The kinetic mean/variance also gives K≥(1−ρ²u_L)²/u_High when ρ²u_L≤1 and u_High>0, by Cauchy on the high part; if u_High=0 keep the undivided inequality. A fixed positive low kinetic fraction at ρ→0 forces separation of K from 1, but not a universal bound on K.

## 3. Nash-type common Fourier cap (exact optimizer and dimensions)

Since q=div(u⊗ω), G_q is minus the row-gradient projection of u⊗ω. Pointwise Fourier multiplier is a contraction, so

    |G_qhat(k)|≤c0 ||u⊗ω||₁≤c0 sqrt(UZ).

Split at Λ>0, use the cap on the low ball and Parseval gradient on the high:

    ||G_q||²≤ C_0 B Λ³ + ||q||²/Λ²,
    B=UZ, C_0=4πc0²/3=1/(6π²).

Optimizing gives Λ⁵=2||q||²/(3 C_0 B) in the nonzero case (zero case separate) and

    ||G_q||²≤ C_N B^(2/5)||q||^(6/5),
    C_N=C_0^(2/5)[(2/3)^(3/5)+(3/2)^(2/5)].

Normalize using cd0||G_q||²=η_H+Ctilde²/2 (global orthogonality) and d0||q||²=ζ+(K+χ)²/2. With C_Nd=2^(−2/5) C_N,

    M=η_H+Ctilde²/2 ≤ C_Nd r^(1/5) J^(3/5),
    J=ζ+(K+χ)²/2.

The exact global root inequality from q=w+aω is

    sqrt J ≤ sqrt(ζ+δ²/2)+|Ctilde|/sqrt2.

If μ_H/c≤ε, this implies sqrt J≤sqrt(εη_H)+sqrt(M−η_H)≤sqrt[(1+ε)M], hence

    M≤ C_Nd^(5/2)(1+ε)^(3/2) sqrt r.                    (1)

The independent Gram bound is M≤C sqrt(rK) from ||u⊗ω||²≤C_u Z^(3/2)A^(1/2), with C=C_u/2. All quantities dimensionless after normalization.

An adverse H drift 4+K+δ<0 would force δ<−(K+4). With μ_H/c≤ε and the exact centered covariance of §2,

    η_H > (K+4)²/[2 min(ε,K−1)].

If min is zero, these conditions are impossible. Otherwise (1) gives necessary coexistence

    r > (K+4)^4/[4 min(ε,K−1)² C_Nd^5 (1+ε)^3].

This improves the Gram coexistence bound r>(K+4)^4/[4 C² min(ε,K−1)² K], but neither contradicts bounded K with r→∞. Do not equate adverse drift with a proof of singularity or a mandatory mode transition.

## 4. Strong common low/high covariance, absolute-frequency and moving-scale consequence

At Λ=ρ sqrt c, define ℓ_q=cd0||G_q,L||². The Fourier cap yields

    ℓ_q≤ C_L sqrt r ρ³,   C_L=C_0/2=1/(12π²).

The exact signed identity ⟨H_L,G_L⟩=−⟨H_High,G_High⟩ and G_q,L=H_L+aG_L imply

    (|Ctilde|/sqrt2) u_L
       ≤ sqrt(ℓ_q u_L)+sqrt(η_High u_High).

Thus, without dividing by u_High,

    [|Ctilde|u_L/sqrt2−sqrt(ℓ_q u_L)]_+²
       ≤η_High u_High ≤u_High(ζ+δ²/2)/ρ².

A stronger mass transfer bound is obtained by decomposing H_L orthogonally to the single vector G_L when u_L>0. Its perpendicular component equals the perpendicular part of G_q,L and has normalized squared norm≤ℓ_q. Its parallel norm squared is controlled by |⟨H_High,G_High⟩|²/||G_L||², normalized to at most η_High u_High/u_L. Therefore

    u_L η_L ≤ u_L ℓ_q + u_High η_High,
    η_High ≥ u_L(η_H−ℓ_q),
    η_L ≤ u_High η_H+u_Lℓ_q.

These undivided conclusions also hold for u_L=0, and do not require a separate mean parameter on the shell.

For fixed absolute Λ, ℓ_q≤C_L U²Λ³/(ν² Z)→0 along Z→∞ with bounded U. If a genuine fixed low-frequency kinetic fraction u_L≥m>0 is available (e.g. the previously rigorously proved fixed low-frequency energy floor for nonzero impulse, using U≤U0), then low absolute H mass domination η_L/η_H→1 is impossible along any η_H→∞, Z→∞ sequence. Indeed η_High≥m(η_H−ℓ_q). This does NOT give the same conclusion for low relative bands with arbitrary moving physical scales.

To keep ℓ_q of order one choose Λ³ of order ν² Z/U², equivalently ρ of order r^(−1/6); the absolute radius still grows as Z→∞, even though its relative scale can tend zero. A sharper actual implication in the presence of the same low kinetic fraction is obtained by taking

    ρ³=η_H/(2 C_L sqrt r),    Λ³=η_H ν² Z/(2 C_L U²).

Then ℓ_q≤η_H/2 and, whenever Λ≥the specified fixed low-frequency radius, u_L≥m. Covariance forces η_High≥m η_H/2, so

    μ_H/c≥m ρ²/2,
    η_H ≤ D_m sqrt r (μ_H/c)^(3/2),
    D_m=2 C_L(2/m)^(3/2).                                (2)

Along sequences with Z→∞ and η_H bounded below, the chosen Λ tends to infinity by U≤U0, so that threshold radius condition eventually holds. Combine adverse drift and μ_H/c≤ε to get

    r>(K+4)^4/[4 D_m² min(ε,K−1)² ε³],

an actual sharpened necessary coexistence constraint under the stated kinetic low-fraction hypothesis. For ε≤K−1 this scales as ε^(−5) rather than ε^(−2). No uniform low kinetic fraction is inferred merely from positive limiting U; the prior impulse sector or actual verified low mass is necessary. Even (2) permits r→∞ with bounded K. No universal exclusion follows.

## 5. Full physical shell evolution, with shared mean and moving boundary

The full material equation for w=q−aω is

    D_t w=−div F−a w−(a²+a′)ω−ν Lw,

where F is the actual common tensor of earlier audits, F=∇π⊗ω+2νΣ_j∂_j u⊗∂_jω, and primes here physical time. Let P_S be a fixed orthogonal Fourier shell projection, H_S=∇L^−1 P_S w, G_S=P_SG, M_S=||H_S||², D_S=||∇H_S||². Define the actual shell covariance γ_S=⟨H_S,G_S⟩ and signed transport T_S=⟨u·∇ L^−1 P_S w,w⟩. The latter includes its self contribution ⟨H_S S,H_S⟩ and all cross-shell contributions from w−P_Sw. Here S in the tensor denotes actual strain, not the spectral shell. Test the full w equation with L^−1 P_S w and integrate incompressible transport by parts:

    M_S′/2+aM_S+νD_S
      =⟨H_S,F_⊥⟩+T_S+[⟨F,G⟩/U−(a²+a′)]γ_S.

The term ⟨F,G⟩/U restores the shared mean component deleted by the global projection F_⊥: individual γ_S are generally NONZERO, while Σγ_S=0. Cross-shell H^-1 transport is not simply antisymmetric due L^-1; only the full sum ΣT_S=⟨HS,H⟩ (by full material integration) may be used. No omission of shell mean or transport terms allowed.

For η_S=cd0 M_S, the exact normalized law is

    η_S,s+(1+3χ+K+δ)η_S+d0 D_S
      =(d0/ν)[⟨H_S,F_⊥⟩+T_S+(⟨F,G⟩/U−a²−a′)γ_S].

Multiplication by r³ cancels the 3χ drift, leaving 4+K+δ as in the actual all-space process. For a moving smooth real spectral multiplier ψ_s(k) in [0,1] define M_ψ=∫ψ_s|Hhat|² and analogous weighted gradient, covariance, forcing and transport using test L^-1 P_ψ w. The normalized evolution has the additional exact moving term cd0∫(∂_sψ_s)|Hhat|². If ψ_s(k)=ψ(|k|²/c(s)), then ∂_s ψ_s=−(1+χ)yψ′(y), y=|k|²/c, since c_s=(1+χ)c. On χ>1 a decreasing low mask gains nonnegative moving mass and its high complement loses precisely the same term. Sum over full partition to cancel moving and mean terms; this is not physical dissipation. Sharp moving boundaries require a justified limit/measure; no unproved ordinary derivative for their discontinuous masks asserted.

## 6. Receiving frequencies, bounded-K renewal band and remaining gap

For Λ>0, Fourier convolution of the exact u⊗ω tensor has receiving frequencies >Λ only if at least one source frequency exceeds Λ/2. Split the disjoint product as u_{>Λ/2}⊗ω + u_{≤Λ/2}⊗ω_{>Λ/2} after applying the receiving projection, and use the exact row projection bound for G_q. With ε_h=Z_{>Λ/2}/Z≤min{1,4Kc/Λ²}, Sobolev and Hölder give

    ||(G_q)_{>Λ}||₂≤sqrt(C_u) Z^(3/4) A^(1/4)
                          (sqrt ε_h+ε_h^(1/4)).

Subtract the actual common mean aG, preserving the exact covariance in §1 (triangle only for upper bound). Since |Ctilde|≤sqrt(C_u)(rK)^(1/4),

    sqrt(η_High)≤sqrt(C_u/2)(rK)^(1/4)
                 [sqrt ε_h+ε_h^(1/4)+sqrt(u_High)].

Here u_High≤min(1,c/Λ²,K c²/Λ⁴) by original kinetic moments. With bounded K, the elementary estimate becomes small only sufficiently far above the kinetic shell (for example Λ²/c≫r K² suffices via the displayed terms). It does not say that the centered H field is confined to the previously analyzed bounded-K HHHH renewal band |k|²∈[c/2,4K*c], since quadratic output can be below or above its two input scales. Nor does it bound actual renewal over a full sequence of bands in time. A conditional high-gradient criterion would require the actual integral of d0D_High (and low η_H weighted by ρ²); e.g. ζ+δ²/2≤ρ²η_H+d0 D_High. The original ∫Zdt does not alone give that high H moment cost. The exact shell transfer law retains common phase/covariance and the still open physical source.

**GLOBAL REGULARITY — OPEN.** None of the derived coexistence constraints excludes all unbounded r or all bounded-K histories. No extra dissipation budget or universal low energy floor assumed.
