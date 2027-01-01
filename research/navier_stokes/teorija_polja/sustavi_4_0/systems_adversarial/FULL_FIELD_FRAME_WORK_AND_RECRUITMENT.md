# Full-field three-axis frame work: physical pressure, viscous strain and four evolving zones
2027-01-01. Exact for smooth full unforced incompressible NS (R³ with sufficient decay, or T³); finite T³ tests separately labeled NUMERICAL. Follows 953bdf55925d0c488b3bbd1ab14c2046d7f2b842 and independent Codex main 1e21363005f587ee5e74a9b0c955e4ea5945e86f. No expenditure of ¾D₃. GLOBAL REGULARITY OPEN.

## 1. Exact local causal split, including moving strain frame

Write m=|ω|², F=Sω, P=ω·F, Q=|F|², α=P/m when m>0, d=ν∆ω, D=ν∆S. Material equations:
  D_t ω=F+d,
  D_t S=B=−S²−O²−H+D,
  O=(∇u−∇uᵀ)/2=[ω]_×/2, H=D²p (full trace included).

The three distinct contributions from changing vortex magnitude and direction are
  M=2α(P+ω·d), T_s=2(Q−αP), T_d=2(F·d−α ω·d).
They sum to 2Q+2F·d. At m=0 use their zero extension: the products are bounded by O(m) or O(sqrt(m)|d|) locally. T_s≥0 follows from Cauchy, and equals twice m times the squared intrinsic turning speed |(I−ξξᵀ)Sξ|².
The full balance is D_t P=M+T_s+T_d+ωᵀBω. The O² total is zero and the −S² total is −Q. This is equivalent to D_t P=Q−ωᵀHω+ωᵀDω+2F·d.

For distinct eigenvalues λ_i, use e_i and w_i=ω·e_i. Moving eigenframe work of a symmetric component B_r of B on P_i=λ_i w_i² is
  ∑_{j≠i} 2λ_i w_iw_j (e_jᵀB_r e_i)/(λ_i−λ_j).
Pair i,j BEFORE taking magnitudes. Its sum is simply 2 w_iw_j e_jᵀB_r e_i. This follows directly by differentiating the eigenvector equation. All three pairs (01,12,02) are retained; the gap cancels. For Q_i=λ_i²w_i², the analogous pair is multiplied by λ_i+λ_j; no universal sign transferred to Q.

For a partition into spectral clusters C (whole eigenspaces near collisions), let Π_C be the orthogonal projectors, ω_C=Π_Cω, and define the cross-block orthogonal projection
  X(M)=M−∑_C Π_C M Π_C,
  G=X(ω⊗ω).
The frame work from B_r in P is exactly B_r:G; within-cluster shape work is B_r:(ω⊗ω−G). This block convention is invariant under bases within a cluster and avoids division by gaps in total pair work. For a fixed separated exact cluster it corresponds to intercluster eigenframe turning; in the finite threshold diagnostic it is only a grouped measurement, not an assertion of differentiability at switches or individual axes inside the cluster. Add both parts to recover continuous full contraction independent of grouping. At ω=0 all P work vanishes.

## 2. New exact shared three-axis square

Oω=0 and −O²=(mI−ω⊗ω)/4. Therefore in every partition,
  (−O²):G=−||G||_F²/4,
  (−O²):(ω⊗ω−G)=+||G||_F²/4.
This is transfer between the two descriptions, not extra physical dissipation. Also (−S²):G=0.
Let J=X(H−D). Combine full pressure and viscous strain BEFORE modulus:
  W_frame= (−O²−H+D):G
         =−J:G−||G||_F²/4
         =||J||_F²−||G+2J||_F²/4.                         (1)
Here J is a cross-block Hessian/viscous-strain tensor, not the deformation gradient of earlier reports. Trace pressure is absent only from this cross-block term; it remains exactly in within-block pressure. The geometry is exact:
  ||G||²=m²−∑_C |ω_C|⁴≤2m²/3.
Thus a nonnegative frame contribution with G≠0 requires ||J||≥||G||/4; positive total W_frame is not guaranteed by capacity alone. The negative square and positive within-block rotation have to stay in one common ledger. This is not a bound for P or all growth, particularly not a global regularity proof.

## 3. Full field four-zone temporal balance (DOKAZANO)

Use four smooth weights of intensity m, not fixed neighborhoods, with c=(.25²,.5²,.75²)*25 and h_c=m/(m+c). χ=(1−h_low,h_low−h_mid,h_mid−h_high,h_high), ∑χ=1. These are overlapping soft bands, not the four hard spatial regions of previous reports; no independent energy reservoirs. In the actual periodic or decaying field,
  d/dt ∫ χ_i(m)P = ∫ χ_i D_tP + ∫ χ_i'(m) (D_tm)P,
  D_tm=2ω·(F+d).
The second term is exact changing membership (recruitment); it sums to zero over all four bands. Transport is removed by divergence-free integration on the entire domain, not ignored on a moving mask. This is a true temporal balance, not an isolated particle replay. In a finite Galerkin run include r=actual acceleration minus full pointwise acceleration, so D_tω includes curl r and D_t S includes sym∇r; code records the correction 2F·curl r + ωᵀ(sym∇r)ω, and uses the corrected D_tm in recruitment. Every reported source is a volume mean on [0,2π)^3.

## 4. NEMESIS numerical controls (NUMERICAL ONLY)

Six new actual full 3D runs, same reference initial fields as LOCAL_THREE_AXIS_EXCITATION_AND_RESULTANT_REPORT: irregular N32, N48 and N48 dt/2; pulse N48; smooth near-affine linear N48 and N64. ν=.02, t=0:.025:.2, RK4 dt=.0025 / .00125, exact Fourier projection, padded full canonical pressure (PN=42,63,88 respectively for N32,48,64). Source arrays span every padded grid point. Sup of pointwise material P closure over six runs 1.43e−12; exact rotation formula and shared square ≤1.0e−13. Independent Eulerian zone balance max residual irregular N32 1.091e−5 -> N48 4.735e−7 (nonpolynomial mask quadrature); linear N48 2.843e−7 -> N64 2.623e−9. Irregular temporal Simpson endpoint closure ≤6.8e−9; linear ≤1.2e−7. N48 dt/2 stable to quoted precision. Grid maximum is just sampled, not optimized maximum.

Irregular N48 signed integrals (0≤t≤.2), from all actual points:
| intensity band | Δ∫χP | pressure frame | whole pressure | joint frame W | recruitment | material subtotal |
|---|---:|---:|---:|---:|---:|---:|
|0 low|+.00959563|+.00763839|+.00629035|−.00047327|−.00381722|+.01341283|
|1|+.00654775|+.00750013|+.00013723|−.00577277|−.00194215|+.00848991|
|2|+.00333219|+.00469239|−.00278974|−.00620993|+.00023781|+.00309438|
|3 high|+.00686903|+.00934957|−.01153897|−.01784659|+.00552156|+.00134747|

The strongest band gains P, but ≈80.4% of its gain is recruitment rather than its weighted material subtotal. The same full pressure feeds frame turning while its overall work is negative there. The joint frame capacity .00739662 is overtaken by square .02524321, leaving −.01784659. **This does not prohibit observed growth:** the other channels and membership change carry it. All three pressure frame pair integrals summed over the four zones: 01 +.00551796, 12 +.01107685, 02 +.01258567. N32 signs agree, N48 dt/2 agrees; numbers are finite periodic data.

Contrasts:
- Pulse N48 high-band ΔP=−.00306357, joint frame −.00276099, net pressure −.00430082. Its lowest band has POSITIVE joint frame +.00203493, so a universal negative frame statement is false even in these actual runs. Its global P increases by .00151061 while high band declines.
- Linear N64 high-band ΔP=+.04667411, joint frame −.01161458, net pressure +.00357666, recruitment +.01299846. Thus even the sign of total pressure differs from irregular, while joint frame in the high band is negative in both. N48→64 high-band total P and pressure signs agree.
- None of these 0.2-time windows certifies infinite recurrence; no forced fields or artificial rescaling between samples.

Code and raw data in `full_zone_frame`. Reproduce with `OPENBLAS_NUM_THREADS=1 python frame.py --N 48 --dt .0025 --sample .025 --case irregular --out irregular.json`. Summary uses scipy.integrate.simpson over actual nine uniform samples. Source self/rotation/pressure/viscosity pair contributions are stored separately and not added again to the full balance.

## 5. Relation to latest Codex and external candidate
Codex main 1e21363005f587ee5e74a9b0c955e4ea5945e86f implements the earlier three-factor split on material labels with cluster/zero safeguards. It reports mixed global P growth +.0983 while chosen particle loses −1.3152, principally orientation −1.2546. This is consistent with the distinction above but is a different field and sample; do not identify their measurements. In the separate Codex session finished at 04:37 CET, 60 new initial-field tests, 89.2% migration along the least-curvature axis in one example, three competitors predicting 55/64 handoffs plus one false alarm, and a delayed switch example were reported. Its artifacts are local/unpublished; no independent reproduction yet.

For hypothetical self-similar/periodic similarity profiles h=T−t, y=(x−x*)/sqrt(h), u=h^(-1/2)U(y,s), S scales h^(-1), ω scales h^(-1), H and ν∆S scale h^(-2), G scales h^(-2). Consequently (1) is exactly scale compatible (all its terms h^(-4)), not an exclusion of a similarity profile. The profile of Alpöge–Buckmaster is an important adversary: [authors' 31 Dec 2026 repository](https://github.com/tristanbuckmaster/navier-stokes/commit/04d6f97e4a3092e2ab0f210a319eb97b551068ee) reports numerical certificate PASS; formalization conditional on certificate, 1.4 TB dataset, patched Lean package not rebuilt when assembled. [Certificate README](https://github.com/tristanbuckmaster/navier-stokes/blob/04d6f97e4a3092e2ab0f210a319eb97b551068ee/certificate/README.md) locates DATA/orbit/fields; this cloud check could not access the dataset file listing. No profile values or external verification invented. A future feasible coefficient extract would test (1) and the true signed three-axis balances on the actual profile, including far field and similarity drift.

Next: prove a same-trajectory cumulative bound which includes actual recruitment and material work, not just frame negativity; control physical spatial zones around competing migrating cores. The algebra and finite controls are not a universal bound, and GLOBAL REGULARITY remains OPEN.
