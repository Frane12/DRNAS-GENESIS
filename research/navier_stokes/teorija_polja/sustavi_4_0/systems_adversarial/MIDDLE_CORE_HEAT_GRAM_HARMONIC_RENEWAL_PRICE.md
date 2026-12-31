# DRNAS — srednja jezgra: zajednička toplinska Gramova cijena stvarne obnove
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up ONLY to [MID-RENEWAL](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md). Main new result: the existing ordinary-energy H^(-3/2) force action controls a harmonic-weighted sum of actual fresh donor endpoint amplitudes over all growing records, EVEN with overlapping ancestor windows. The proof uses the actual moving donor mask incidence, not assumed time separation or a new reserve. It rules out a particular persistent low-end renewal mechanism, but not all signed work. Protected ¾D₃ untouched.

## 1. Exact heat-aligned projection, at one physical endpoint
Let F=−Π div(u⊗u) be the actual nonlinear Leray acceleration on a smooth unforced R³ history. Use the existing P_mid(t), ancestor s(t) and f(t)=∫_s^t e^{ν(t−v)Δ}P_mid(t)F(v)dv; fix the current mask for that identity. For every admitted ξ≠0 and interval ℓ=t−s>0, write k=|ξ|,
    a_t(ξ,v)=k exp[−νk²(t−v)] 1_{[s,t]}(v),
    g_t(ξ)=widehat(Λf(t))(ξ)=∫ a_t(ξ,v) Fhat(v,ξ) dv,
    D_t(ξ)=∫ a_t² dv=(1−exp(−2νk²ℓ))/(2ν).             (1)
Set a,g=0 outside the actual donor mask. For zero-length windows the fresh field is zero; omit zero denominators. The exact Hilbert projection in time is F_align(v,ξ)=a_t(ξ,v)g_t(ξ)/D_t(ξ). Its residual is orthogonal to a_t. In each admitted Fourier mode,
    ∫_s^t |Fhat|² dv = |g_t|²/D_t + ∫_s^t |Fhat−F_align|² dv.  (2)
This respects solenoidality and reality. Multiplying by k^(−3) and integrating also gives the identical decomposition of the homogeneous H^(−3/2) squared action on the admitted modes. The ratio of aligned action to total action is in [0,1] and is measurable on a true replay. It measures amplitude delivery, NOT the sign of the physical pressure/strain/commutator work. The residual is invisible to this endpoint only; it may affect any other endpoint. No replacement of actual F by F_align in the NS dynamics.

## 2. For multiple endpoints take the Gram, not separate payments
For any finite family of actual endpoints t_i, with corresponding frozen masks and ancestors s_i, at each ξ let a_i be the zero-extended kernel in (1), including its mask; g_i=∫a_i Fhat. Their Gram matrix is G_ij=∫a_i a_j. If both frequencies are admitted and their intervals intersect with b=min(t_i,t_j)>c=max(s_i,s_j),
    G_ij = exp(−νk²|t_i−t_j|) [1−exp(−2νk²(b−c))]/(2ν);  (3)
otherwise G_ij=0. Projection onto their joint span is exact:
    ∫_{union intervals} |Fhat|² dv =
              Σ_component g* G^+ g + ∫ |Fhat−F_span|² dv,    (4)
where the pseudoinverse is on the Gram range, and outside masking intervals the source may be left in the residual. Here F_span=Σ_i a_i (G^+g)_i componentwise. Integrating k^(−3) gives a joint minimum action with no duplicate payment on overlap. Degenerate, identical or zero kernels are allowed; g is in the range because it comes from the same actual source. A pair with full overlapping windows is not two independent budgets. If endpoints are separated by a fixed heat-time gap νk²(t_{i+1}−t_i)≥c₀, a simple row-sum bound would give ||G||≤coth(c₀/2)/(2ν); we do NOT assume such separation. The following universal weighted bound does not require it.

## 3. Finite ordinary-energy price and uniform log-level incidence
The known full-source action is finite on every prefix, uniformly up to a finite maximal time:
    A_F = ∫ ||Λ^(−3/2)F||₂² dv
        ≤ C∫ ||u||₂² ||∇u||₂² dv
        ≤ C E(a)²/ν.                                  (5)
Indeed the Leray-divergence multiplier maps dot H^(−1/2) tensor to dot H^(−3/2) vector; dual Sobolev dot H^(1/2)→L³ and L³ interpolation give ||u⊗u||_{dot H^(−1/2)}≤C||u||₃²≤C||u||₂||∇u||₂. With E=||u||₂²/2,Z=||∇u||₂²/2 and E′=−2νZ, ∫ EZ≤E(a)²/(4ν). This is the ordinary energy source estimate already in use, not a second budget.

Put Z_R(t)=max_{a≤v≤t} Z(v), ρ=log(Z_R/Z(a)). At each first-passage level ρ choose its earliest time t(ρ); for reached levels Z(t)=Z_R(t)=Z(a)e^ρ. t(ρ) is a monotone measurable function, including possible stationary or tangent level crossings. Restrict if desired to any measurable subset of levels, particularly advancing active J_R levels. No additional dynamics between them is assumed. The actual mid donor support from earlier reports obeys
    c₁ exp(3ρ/10) ≤ k ≤ c₂ exp(ρ),                      (6)
with positive fixed dimensional constants (from K∝(1+Z/Z_ref)^(3/10), M≤C(1+Z/Z_ref), including dyadic edges). For a fixed ξ, possible ρ values in (6) lie in
    max(0,log(k/c₂)) ≤ ρ ≤ (10/3)log(k/c₁).
Thus, uniformly in k,
    ∫_{ρ≥0} 1_{ξ in P_mid(t(ρ))} dρ/(1+ρ) ≤ C_inc.       (7)
If the interval is empty the integral is zero. On bounded k this follows from a bounded upper endpoint; as k→∞ the ratio of 1+upper to 1+lower tends to 10/3. The exact masks can only reduce the incidence. This is a geometric incidence bound on the same fluid's advancing record levels, not a bound on the absolute count of all temporal returns.

For each endpoint (2) implies |g|²/D≤∫_{s(t)}^t |Fhat(v,ξ)|² dv on its admitted modes. Use Tonelli on these NONNEGATIVE amplitudes, the actual ancestor interval indicator ≤1, and (7). For any reached log-level range,
    ∫ dρ/(1+ρ) ∫ k^(−3) |g_{t(ρ)}(ξ)|² / D_{t(ρ)}(ξ) dξ
          ≤ C_inc A_F ≤ C_data E(a)²/ν.                 (8)
In particular since D≤1/(2ν),
    2ν ∫ dρ/(1+ρ) ∫ k^(−3) |g_{t(ρ)}(ξ)|² dξ ≤ C_inc A_F.
This holds through arbitrary overlapping heat windows, exact pressure, and arbitrary earlier returns. It bounds a weighted FIRST-PASSAGE subset, NOT the sum over all extra endpoint choices at the same level. Equivalently for first doublings ρ_j=j log 2, replace the level integral by Σ_j 1/(1+j), since the same interval incidence is harmonic-summable uniformly in k. The discrete statement does not require extrapolation from sampled continuous levels.

## 4. A genuinely excluded persistent low-end renewal mechanism
For any fixed dimensional B>0 define the measured actual fresh middle enstrophy fraction below scale B Z_R^(1/3) on the first-passage level:
    η_B(ρ)= ||Λ P_{k≤B Z_R^(1/3)} f(t(ρ))||₂²/(2 Z_R).
No assumption that this fraction is bounded by 1; f is an increment, not a new normalized full fluid. The weighted integrand in (8) satisfies
    ∫ k^(−3)|g|² / D dξ ≥ 2ν/(B³ Z_R) * 2 Z_R η_B
                         = 4ν η_B/B³.
Consequently
    ∫ η_B(ρ) dρ/(1+ρ) ≤ (B³ C_inc/(4ν)) A_F <∞.         (9)
If ρ→∞ on a putative singular history, every fixed δ>0 has
    ∫_{η_B≥δ} dρ/(1+ρ) <∞.
In particular a fixed positive fraction of fresh donor gradient energy cannot remain in k≤B Z_R^(1/3) at ALL sufficiently late record levels, or even on a subset of divergent harmonic weight. The complement retains divergent weight dρ/[(2+ρ)log(2+ρ)], because the removed set has finite harmonic measure. This is a true universal exclusion of that mechanism, independent of how often the same donor or time samples reappear. At actual large record levels the old mid gradient o is negligible compared with √Z_R by MID-RENEWAL (on the clipped ancestor branch use t≥a+δ and K→∞). Thus replacing f by u_mid in the vanishing-fraction statement is legitimate with a vanishing error; for a quantitative integral estimate the old term is exponentially or power-small in ρ and integrable. This does NOT concern all lower modes outside the mid donor mask, and does not exclude fresh work by modes with tiny gradient fraction but large leverage or higher frequency.

For higher bands k∼Z_R^p, p>1/3, the same amplitude price per record can instead be of order Z_R^(1−3p) for a fixed energy fraction. That decays geometrically in j and is compatible with (8). This gives the precise gap rather than silently concluding a global source bound. Actual q-dependent signed T contractions and the pressure-linked commutator may still be large in that escaping sector. The finite action in (5) may NOT be added to previously used energy as independent dissipation.

## 5. Relation to the sole remaining signed work; validation instructions
Retain exactly R_fresh from MID-RENEWAL: fresh two-time strain/pressure donor terms with actual receiver masks, linear commutator term, full −σ_mid² and remaining negative curvature/orthogonal squares. Equations (1)–(9) estimate heat-aligned amplitude production along the same history; they do not supply a sign for B_t(f,f). In particular (9) is not a bound on the net signed work of all medium donors. The sufficient target remains
    ∫_{J_R} R_fresh/μ dt ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on the stipulated divergent-weight first-front set, or its currently active component excess with exact bookkeeping of completed components. **OPEN.** The next step is to show whether the upper sign work of the escaping k>Z_R^(1/3) regeneration compensates the existing losses; no new spatial cutoff, no further reserve.

CORE audit: elementary orthogonal time projection (1)–(4), modewise Cauchy/Tonelli (7)–(8) and factor 4ν in (9); verify actual donor support constants, not mask fit after the fact. NEMESIS: at actual first-passage endpoints and an independently chosen return, use full replay source samples and matching native pressure projection; compute g/D, residual, aligned ratio and original signed R_fresh/μ separately. For any multi-window comparison use (3)–(4) or the stated harmonic incidence, not one charge per reused sample. Refine temporal and spatial gates before validating a continuum claim. No new replay or numerical PASS claimed here. ¾D₃ netaknuto.
