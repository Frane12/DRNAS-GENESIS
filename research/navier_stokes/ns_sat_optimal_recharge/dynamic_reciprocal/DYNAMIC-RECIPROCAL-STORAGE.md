# Dynamic reciprocal feedback: nonlinear-output storage and actual witness evolution
24 December 2026. **Exact identities for smooth full-space or periodic prefixes; numerical experiment on T³ only.** No proof of the generic active HF remainder or global regularity.

## Exact coupled storage, no reuse of dissipation
Let A=−Δ, a=Au, b=ℙ(u×ω), W_b=||b||²/2, w=u_t=b−νa, W=||w||²/2. Define \(T=\mathbb P\sum_j \partial_j u\times\partial_j\omega\). For smooth solenoidal u, by differentiating the actual nonlinear field (full pressure represented by ℙ):

    b_t = N'[u] b + ν Δb − 2νT,
    N'[u] v = ℙ(v×ω + u×curl v),
    W_b' = −∫b·Sb − ν||∇b||² − 2ν⟨b,T⟩.

The nonlinear pairing is exact: in convective form N'[u]b=−ℙ[(u·∇)b+(b·∇)u], so transport integrates to zero and only signed deformation remains. The Laplacian product term gives the actual mixed commutator; it CANNOT be dropped. Also

    P'_N = ||∇b||² + ⟨a,N'[u]b⟩,
    P'_ν = −2ν T1,  T1=∑_j ∫ (∂_jω)·S(∂_jω),
    P' + W_b'/ν = R_b,
    R_b = ⟨a,N'[u]b⟩ − ν^−1∫ b·Sb − 2νT1 − 2⟨b,T⟩.

The positive self term ||∇b||² in the reciprocal quartic source CANCELS EXACTLY with the nonlinear-output viscous response when put into the joint storage. This is not a claim that R_b is negative, integrable, or already controlled. In particular ν^−1 multiplies the signed b-strain term and must be retained. No assumption of monotone b or eventual dissipation.

For record cumulative ledger use the same signed w_t(s)=(M(s)^−2−M(t)^−2)/4 (here lowercase w_t is the scalar kernel, not u_t), −dw_t=dμ, μ=dL/(2M²). The exact existing identity is J_r+∫D dμ=w_t(0)P(0)+∫w_t P' ds. Integrating the new storage once by parts gives the ALTERNATIVE exact complete ledger

    J_r + ∫[D + W_b/ν] dμ
       = w_t(0)[P(0)+W_b(0)/ν] + ∫w_t R_b ds .

By previous square completion H=B/(4ν)−ν Z²/(2E)−L_gap, B=||b||², L_gap=ν||a−(Z/(2E))u−b/(2ν)||²≥0,

    W_b/ν = 2H + ν Z²/E + 2L_gap,
    3 J_r + ∫[D + ν Z²/E + 2L_gap] dμ
       = w_t(0)[P(0)+W_b(0)/ν] + ∫w_t R_b ds .

All left-side debits nonnegative. However this is the SAME budget in different variables: do NOT add this debit to the already allocated triadic ledger as another physical reserve. Indeed the exact identity

    νH + W = W_b − (ν/2)D

(and its derivative) explicitly relates this storage to the previous YOYO u_t-storage. Thus the factor 3 is an exact algebraic combination, not triple physical dissipation. The old signed triadic allocations remain intact; this alternative ledger is useful for tracking the remaining reciprocal dynamics, not yet a new cumulative bound. A future use must control R_b after the common cancellations in the corresponding allocation; merely renaming that integral an open lemma would not be progress.

## Exact output-resolved reciprocal production
Grouping all generated outputs before signs are separated gives

    P'_N = Σ_c Re[b̂(c)* · (|c|² b̂(c)+[ω×a + curl(a×u)]̂(c))].

The b pairing removes pressure gradient work but b itself is the FULL Leray projection. The identity follows by moving the curl in ⟨a,u×curl b⟩ and using ⟨a,b×ω⟩=⟨b,ω×a⟩. The positive self term is b-gradient and the other term is signed coupled geometric feedback; shell values group reciprocal channels through the same generated c, not individual pairwise helicity-resolved flows. All generated quadratic modes, including those outside the retained evolution support, enter this diagnostic on each saved field. It is an instantaneous continuum polynomial-field reconstruction, not a continuum trajectory error certificate.

## Experiment protocol
Exact nonplanar periodic initial witness from RECIPROCAL-DIAGONAL-RECORD-CLOSURE: ν=10^−8, four conjugate mode pairs, fixed initial Fourier coefficients. Full dealiased Fourier-Galerkin RK4, no forcing. Spherical retained band |k|≤floor(N/3)−1 (strict alias margin). Same stage-tail stopping threshold 10^−4 of D-weighted tail |k|≥0.8 cutoff, prospective RK stages rejected, not a physical singularity or physical braking. Compare N32/N48/N64, dt 5e−5, N48 dt/2; N64/N96 continuation from the same N64 t=.012 checkpoint, N96 exact zero padding (NOT a full N96 rerun from t=0). Diagnostics padded to fast-length >=4 cutoff+2, enough for full quadratic nonlinear outputs and the tested integrated quartic expressions. Parseval normalization is volume-average on T³. J_r trapezoidal at accepted timesteps, uniform record interpolation only (not interval certification).

Initial values reproduce rational witness E=50.005008, Z=1348.250064, H=120.95980693749744, P'_N=325233.6114283643 and H'=325233.6112880508 to roundoff. At t=.012 N64 E=50.0050078361621, Z=1398.0070038229, H=4028.3074258189, H'=326849.9734067664. Pressure contribution +159273.5683 -> +153052.7011 (still positive); strain +165960.0431 -> +173797.2777. Positive b-gradient term 734042.7611 -> 749508.8768. Total b storage B 29358.7612 -> 29390.8659; W_b' changes from −1596.6942 to +4284.0143, showing that even this auxiliary storage cannot be assumed monotonically decreasing. The integrated P'_N changes +325233.6114 -> +326849.9789; generated-output shell [2,4) becomes −13865.4065 from −33.1768; [4,8) drops +325146.1218 -> +318356.4504; [8,16) rises +120.6665 -> +22357.8655. This is a genuine transfer through the source channels, NOT a proof of later dissipation dominance. D tiny (ν fixed at 10^−8).

The N48 dt/2 H values agree at .012 to <3e−10 absolute, J_r difference about 5e−6 relative (quadrature); spatial N48/N64 H difference ≈0.00204 at .012, H' diff ≈0.2033. N32 stopped at t=.0036; N48 continuation stopped at t=.0129 because prospective spectral tail exceeded threshold. No singularity inferred, no under-resolved continuation. Initial N64 t=.012 tail=3.00e−7 and full nonlinear b-out fraction 7.29e−10. Direct independently reconstructed pressure/strain/viscosity H′ identity residual is near floating-point precision at each sample. Direct nonlinear-output storage audit also checks W_b′ against full differentiated tangent, W′, the redundant storage relation and the scaled square identity. At ν=10^−8, R_b is large; compare its residual RELATIVELY (small absolute roundoff amplified by 1/ν), not to a fake zero tolerance.

No local observed decline in C or eventual brake claimed in accepted first segment. Further N64/N96 and half-timestep checks pending at the time of this initial archive. Finite periodic evolution and exact local identities are separate evidence; the open continuum cumulative R_b/active-sector contribution remains open.

N64 continuation reached t=.02375 and was rejected at the next prospective stage-2 tail check. Accepted H=7933.714624, H'=341817.572936, C=0.000158296667, pressure still +141000.25454, strain +200817.33177, b-gradient 803850.97397, W_b'=+10272.66231. Signed P'_N output [2,4) −45659.87947; [4,8) +295726.45419; [8,16) +91614.29149; [16,32) +136.72010. The decline in one parent output is more than outweighed by newly generated positive channels. No physical shutdown was reached. N96 and N64 half-step control continue from the identical t=.012 checkpoint; no final convergence claim for the late N64 endpoint yet.

N96 zero-padded continuation of N64's accepted t=.012 field reached t=.024. N96/N64 common samples through .023: max relative H difference 4.93e−7, H′ 7.73e−7, pressure 8.41e−7, Z 9.44e−9. N64 step-halving from same t=.012 checkpoint through .020: max relative H 2.67e−14, H′ 2.11e−14, Jr 3.13e−7 (quadrature). These are empirical matched prefix tests, not certified continuum error bars. At N96 t=.024, H=8019.25190, H′=342439.49803, pressure +140762.72987, strain +201676.78176, W_b′=+10407.06602, C=0.000162465541; tail 8.94e−8; b-out fraction 4.57e−11. No physical crossover, no record saturation, still advancing. The next paired N96 continuation begins at exactly this checkpoint with maximum dt=.0002 and .0001, conservative spectral L¹ CFL cap 0.2, stage-tail guard unchanged (T target .06 or earlier gate). This is one trajectory, not additional new initial conditions.

## Terminal matched N96 result (15:12 CET)
Both adaptive N96 continuations from the exact t=.024 anchor stopped at the SAME physical resolution gate, not a physical brake: primary t=.03836824397 (prospective stage 2), half step t=.0384 (stage 4). Accepted D-tail 9.68575e−5 and 9.79559e−5 respectively. At 15 common samples through t=.038, maximum relative H difference 1.49e−11, H′ 1.85e−11, pressure 2.61e−11, Z 4.35e−12, J_r 1.95e−6 (record quadrature). Both retain positive H,H′,C increases. Primary final H=13361.65017, H′=414473.29170, C=.00045712469, total E loss less than 6e−7. Pressure +135645.35588, strain +278827.97022, b-gradient 964941.39897, W_b′=+19470.87106. Dissipation still far too small to enforce total turnover in this accepted time window. The subsequent trajectory needs spatial refinement; no continuation beyond rejected stages is claimed.

The audit of the EXACT original reciprocal pair channels at the two initial diagonals c=(3,±4,0) separately projects both output helicities and both reciprocal directions, retaining their true signs. On the base two-pair field the sum matches the full exact 325140.48. On the actual full 3D witness it contributes 325140.48 initially, 298238.32237 at .012, 232337.62193 at .024, 138478.56019 at .038368 (−57.41%), half-step final 138283.08284. Meanwhile full P′_N rose from 325233.61143 to 414473.32610. This is a genuine weakening of the original interacting helical pair with new modes replacing its action, NOT a global cumulative brake. Positive total growth persists. The source pair diagnostic is on full saved snapshots, not unsaved intermediate times. The independent storage direct-vs-reduced checks on both final full fields give relative R_b residual <4e−15; the derivative redundancy identity residual <3e−11. All 212 previous exact static algebraic checks preserved; new full-field consistency is numerical, not counted as additional rational certificates.

Additional alias-control check: the direct W_b′ and W′ storage terms are quintic in the base velocity, so the strict primitive padding for those diagnostics is >5 cutoff (not merely the >4 cutoff required for P′, D′, H′ and quartic output partitions). `audit_storage_dealias5.py` reran the original and selected full endpoints at that enlarged padding. It confirms the same W_b′ values/signs to roundoff, relative R_b residual <1e−14, and derivative redundancy residual <1.5e−11. No change to prior reported numerical conclusions. The earlier smaller-padding residual alone would not have certified these quintic products as alias-free.
