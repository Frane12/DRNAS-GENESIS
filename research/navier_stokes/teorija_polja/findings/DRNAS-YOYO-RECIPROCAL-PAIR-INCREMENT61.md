# P0 YO-YO — reciprocal pair cancellation and increment/viscosity gate (61)
18 Dec 2026. Start and prewrite main 3779a0eaebe907769dca8a75d1712437e55add22. Canonical directive, RECORD60, latest #416/7827723396, /7827833045, /7828004087 and #300/7791056260, RHYTHM50/51 read. Distinct from further Young allocation on individual directed positive pairs: cancel the reciprocal pair BEFORE taking positive part. Research only; no claim of literature novelty.

## Exact R3 regular-prefix identity
Use RECORD60 notation E=||u||2²/2, Y=||omega||2², X=||grad omega||2², P=int omega.S omega, c=3/(4pi). For x,y with w=|omega(x)|>0, z=|omega(y)|>0, e=omega(x)/w, f=omega(y)/z, n=(x-y)/r, r=|x-y|, T=(n cross e).f, D=- (e.n)T, D_reverse=(f.n)T. Define the symmetric signed coefficient
Q=-( (omega(x)-omega(y)).n ) T/(w+z).
Then w² z D + z² w D_reverse = wz(w+z)Q exactly. On ANY swap-invariant measurable pair domain A (including H x H and distance cutoff), the signed stretching integral is therefore
P_A=c/2 int_A wz(w+z) Q/r³ dxdy = c int_A w²z Q/r³ dxdy.
This uses the directed D convention in RECORD60; same sign as original P. Do not symmetrize after taking directed positive parts or on an asymmetric bad mask. With zero endpoints the weighted contribution is zero. Q is a weighted average of D,D_reverse, |Q|<=1/2. If longitudinal vorticity projections agree then Q=0 even when directed D is positive. Example omega(x)=(1,1,0), omega(y)=(1,0,1), n=(1,0,0): D=-1/(2sqrt2), D_reverse=+1/(2sqrt2), Q=0. Algebraic pair control, not a DNS trajectory.

Writing delta=omega(x)-omega(y), s=|delta|/(w+z), we have s²>=sin²(theta/2) because 4wz/(w+z)²<=1. Thus |T|<=sin(theta)<=2s, and |Q|<=2s². This gives on any such A with r<R:
|P_A| <= c int_A wz/(w+z) |delta|²/r³ <= c/2 int_A w |delta|²/r³.
This quadratic increment depletion includes amplitude AND direction, and is distinct from a pointwise angular sign or coherence assumption.

## Explicit viscosity gate
Let M=||omega||infty and I_R=int_{|h|<R} ||omega(.+h)-omega||2²/|h|³ dh. Translation and Cauchy along the segment give ||delta_h omega||2² <= ||h.grad omega||2². Spherical integration yields I_R<= (2pi/3)R² X. Therefore for every symmetric A contained in r<R,
|P_A| <= c M I_R/2 <= M R² X/4.
All quantities evaluated at the same time; no monotonicity assumed. Exact Fourier multiplier for I_R under unitary convention is 8pi int_0^R [1-sin(|k|r)/(|k|r)] dr/r. It is nonnegative, bounded by (2pi/3)R²|k|². This lets actual spectral increments improve the coarse R² estimate without counting physical dissipation twice.

## Conditional late-record consequence
Use RECORD60's actual final dyadic ascents J_n, symmetric HH-near mask and rho_n, H, d(t), L0, Lambda=1/[sqrt(L0 d) log(e/d)], R_bad=L0 d log(e/d)²/4. Put R_n=min(rho_n,R_bad). Split HH-near by r<R_n versus remaining r>=R_n BEFORE sign clipping. When the remaining region exists r>=R_bad, every directed D_+<=Lambda sqrt(r) there, so RECORD60's good-pair HLS estimate applies to that entire remaining region. Preserve all negative terms in the actual signed identity; upper estimates may discard them. Use beta nu X for the earlier low-amplitude gate, eta nu X for outer good region, and exactly (1-beta-eta) nu X for the inner symmetric region. Far and good/low remainder doses vanish along late J_n as in 57–60. Thus for fixed beta,eta>0, beta+eta<1,
log(2)/2 <= o(1) + int_J [(c M I_Rn/(2 nu X))-(1-beta-eta)] nu X/Y dt.
In particular a uniform strict late gap limsup_n esssup_J [M R_n²/(4nu)]<1 excludes infinitely many completed records: fix beta+eta smaller than the gap, inner production paid by remaining viscosity, contradiction. Conversely hypothetical infinite records require
liminf_n esssup_J [c M I_Rn/(2 nu X)] >= 1,
and hence liminf_n esssup_J [M R_n²/nu] >= 4.
Proof: if infinitely many blocks have essential sup below 1-epsilon choose beta+eta<epsilon, contradict exact log2/2 on these blocks. The actual signed inner pair integral could give a stronger gate. This is a necessary condition/conditional continuation route, not a proof of universal gap. The radius is retrospective; not a forecast. Units I_R=Y, M=T^-1, X=L/T², M R²/nu dimensionless. Scaling invariant. No R3 periodic constant transfer. Finite energy alone does not bound M R_n²/nu. No equality with B_hi or extra pressure payment. K signed traction and energy clock identities unchanged; pressure affects omega trajectory, not separate curl budget.

## Executed checks and provenance
Local Python: 50,000 seeded vector-pair checks max absolute identity residual 7.106e-15, all quadratic bounds satisfied; explicit reciprocal cancellation control above; 80 radial Fourier multiplier quadratures for kR=.001..100, max ratio to quadratic upper bound .9999999735. These are algebra/static checks, not evolved grid/dt checks or independent NHC. Public geometric-depletion background https://doi.org/10.3934/cpaa.2006.5.907; no novelty claim.
Priority runs 49648202110/49648784770/49649696068/49654108754/49660793690: same 14/10/17/12/1 successful jobs and 54 artifact IDs, none expired; 50194620391 (three success, one skipped, four artifacts) and 50195476214 (one success, two artifacts) unchanged vs RECORD60; no repeat of prior audited bytes/logs. Latest 50 run listing, active and queued zero, HEAD run list empty. No new run/job/artifact IDs identified in scope. Parallel N112 ledger: full tangent .204=-.01368877 versus N96 -.03314018; difference .01945141 exceeds N112 sign margin, local dt refinement 2.617e-8, pressure positive, actual vorticity rising. Raw binary local/not uploaded per ledger, not independently reverified. RHYTHM50/51 distinct far-pressure conditional gates, not repeated. Historical matched-Re CLOCK inventory remains incomplete, no new compatible raw paths established. No new DNS or native CORE/NEMESIS/NHC (NOT_RUN), no new campaign, no proof-memory edits. R3 OPEN.
Next single priority: evaluate symmetric inner signed pair dose and Fourier I_R on genuine resolved final enstrophy ascents; compare to the viscous threshold with independent spatial/dt refinement. If unavailable, establish a fixed-data upper gap or document why energy and static geometry cannot provide it.
