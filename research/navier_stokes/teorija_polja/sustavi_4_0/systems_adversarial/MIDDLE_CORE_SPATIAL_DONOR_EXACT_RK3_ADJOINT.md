# DRNAS — egzaktni vremenski obračun prostorne obnove, puni tlak i korekcija granice
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Follow-up to [MID-ZONES](MIDDLE_CORE_MATERIAL_ZONE_SOURCE_REPLAY.md). On the same actual TG path, the joint response of the old material zone and its complement regenerates high enstrophy; a second exact source partition shows why a large negative stress cross-term must NOT be interpreted automatically as physical braking. No new reserve. Protected ¾D₃ untouched.

## 1. Exact distinction between two spatially partitioned actual sources (R³)
Write the actual projected force F=−Π div(u⊗u)=−div(u⊗u)−∇p. Let χ be the actual material marker, D_tχ=0, 0≤χ≤1. Both of the following split the SAME full F exactly:
    F_A^s=−Π div(χ u⊗u),       F_B^s=−Π div((1−χ)u⊗u),
    F_A^d=Π(χ F),              F_B^d=Π((1−χ)F).
Here s means stress-location partition and d means direct full-force-location partition, not a new independent fluid. Their difference is the exact total interface stress:
    F_A^s−F_A^d = −Π[(u⊗u+pI)∇χ],                     (1)
    F_B^s−F_B^d = +(Π[(u⊗u+pI)∇χ]).
Indeed Π(χ∇p)=−Π(p∇χ); apply the product rule to the stress, preserving pressure. On a smooth material marker the exact localized projected momentum also obeys
    (∂_t−νΔ)Π(χ u)
      = F_A^s + Π(p∇χ) − νΠ[2Σ_j (∂_jχ)(∂_j u)+uΔχ].  (2)
The complement has opposite interface corrections. Derive by product rule using D_tχ=0 and the full NS equation. Equations (1)–(2) are full-pressure identities, not an assertion that any individual interface is a dissipative reserve.

Apply the same actual causal heat window and current P_mid to those source pairs. Let f^s_A,f^s_B and f^d_A,f^d_B be their responses (sum=f in both cases). Put I=f^s_A−f^d_A, so f^s_B=f^d_B−I. In any fixed positive quadratic response norm with inner product (·,·)_Q,
    (f^s_A,f^s_B)_Q
      = (f^d_A,f^d_B)_Q + (I,f^d_B−f^d_A)_Q − ||I||_Q². (3)
Thus a large negative cross from the stress split can be caused by its opposite interface terms, not by true net physical braking. For the actual signed R_fresh B_t and ell_t the four cross terms must all be retained; the common total and negative D_0 do not depend on the split. The historical adjoint in MID-ZONES (2) evaluates the individual source allocations, which may depend on the convention, and the total is invariant. This is a necessary audit BEFORE interpreting any negative cross as universal self-braking.

## 2. Native exact-time heat adjoint, not interpolation of source snapshots
Resume the same three byte-verified TG octant MAC fields at t0=35.09538550185524 to t1=38.935385501855386, ν=.002, 96³,128³,160³, physical Fourier |k|≥16, original dt/2. Source archive SHA-256 47c06230cad7415051aa03497a2a2847349b9e1c3bbf9142fa4550d4a5b02fb6. The existing byte checks at all three checkpoints retained. Instrument tg_stages.cpp only to save each of the 128 actual SSPRK3 steps' two internal velocity stages and all three true pressures (384 stages per mesh). All three replays exit 0. No modified physical initial data or equation.

Write L=−Δ_h the actual MAC Laplacian, A=I−νL dt. The exact algebra of the native SSPRK3 step (from its three actual stages involving projected nonlinear F_i) gives
    u_next = R u + dt (A² F_0/6 + A F_1/6 + 2 F_2/3),
    R=I−νLdt + (νLdt)²/2−(νLdt)³/6.
The factors follow by substituting the two actual stages a=A u+dt F_0, b=.75u+.25(Aa+dt F_1) into next=(u+2(Ab+dt F_2))/3. This is the EXACT DISCRETE heat response, not an identity replacing R by an exponential. In the actual orthonormal MAC modal basis (DST-I normal faces, DCT-II tangent centers), L has eigenvalue q_d=Σ(2sin(k_j dx/2)/dx)². Full high-band cutoff in physical |k|, as in MID-ZONES. R positive on these actual grids/time steps (min about .8454,.7415,.6253 respectively). The discrete Leray eigenbasis projects the same source, and pressure explicitly included in the replay stages. For continuous-semigroup comparison Z_old with exp heat is reported separately (e.g. at 96, 1.8786956492e−5 vs discrete 1.8786939111e−5).

Let o=(∏R_j)P_H u(t0) and f=P_H u(t1)−o. The two fixed endpoint tests are w_C=L o (old–fresh cross) and w_F=L f/2 (fresh square). Propagate backwards by the later R factors and their three actual stage weights dt(A²/6,A/6,2I/3). Testing each native F_i with that solenoidal adjoint gives the exactly accumulated contribution to
    cross=〈Lo,f〉,  Z_f=〈Lf,f〉/2.
No fitted interpolation or quadrature between measured sources. The integrated adjoint stage stress and actual pressure terms are spatially allocated by the conservative flux-location convention of MID-ZONES, including the boundary face terms at symmetry walls. 20% initial high-e_H marker from actual t0 advected with SSPRK3 and the true stage velocities; minmod plus upwind control N128. Maximum material label mass defect ≤2.78e−17, roundoff-only overshoot (≤4.1e−14). This is a numerical marker, not a certified continuum material map.

## 3. Exact discrete accounting (spatial means)
|N|old heat loss Z_o−Z_H(t0)|fresh square Z_f|old–fresh cross|net ΔZ_H|
|---:|---:|---:|---:|---:|
|96|−0.00181009152|0.00287412437|+0.00016262576|+0.00122665861|
|128|−0.00175479423|0.00199085243|+0.00003489737|+0.00027095557|
|160|−0.00151931263|0.00187874942|+0.00008907856|+0.00044851536|

For all three, exact stage adjoint sum matches each endpoint target to ≤8.68e−19; maximum absolute global pressure contraction within any weighted stage ≤1.64e−19 (adjoint discrete div RMS ≤3.0e−12). The signed local pressures are nonzero and opposite in the complement. Discrete projected stress-split vectors independently reconstructed by modal source integration, without relying on the endpoint scalar adjoint: relative gradient residual ≤1.60e−12. This is a strong *discrete closure*, not a space/time continuum gate. Fresh total stress-location work from A and B:
|N|A|B|B share|
|---:|---:|---:|---:|
|96|0.00163373242|0.00140301772|46.20%|
|128|0.00125037260|0.00077537719|38.28%|
|160|0.00142396436|0.00054386363|27.64%|
This is historical source allocation, not the same quantity as material endpoint gain ΔZ_H,B. Do not equate them. Actual old source remains significant; the complementary zones are not the exclusive source. At 128 the stress-split old–fresh A contraction is negative and B positive; this sign can change with the chosen partition, even though their total is invariant.

## 4. Critical interface audit: negative stress cross is NOT a physical universal brake
For the same actual 20% marker independently propagate projected source from masked face flux (stress split s) and the spatially marked actual projected N−∇_h p (direct force split d; face-centered marker, actual stage p and Leray projection). B is complementary, with sum independently checked in s and true direct partition sum by projection linearity. In the native high-band gradient inner product, all three yield:

|N|s: cross A·B|d: cross A·B|interface Z(I)|
|---:|---:|---:|---:|
|96|−0.00713113916|+0.00063340228|0.00404585629|
|128|−0.00962555570|+0.00035555991|0.00509899393|
|160|−0.01394220461|+0.00034395603|0.00716039451|

The exact difference formula (3) closes to 1.74e−18. In N128, upwind also gives negative s cross −0.00419327423 but positive d cross +0.00052213926. The huge negative stress cross is therefore dominated by the opposite partition-interface norm; we **reject** its interpretation as established self-braking. This also shows why the old–fresh cross attributed to a zone by stress partition cannot be treated as invariant physical sign. Local pressure transport is retained, no negative term is credited twice. We are not claiming d-split direction is the only physically meaningful one; it is a specified direct projected-force allocation with the same actual history.

A separate useful actual-history algebraic diagnostic: using the d-split, reconstruct o+f^d_A alone or o+f^d_B alone (NOT a new fluid solution nor a counterfactual simulation; the other zone's real history still entered the original u). The net relative to the original high enstrophy is negative for each omitted-part reconstruction, while the actual total is positive:
|N|Δ with o+f^d_A only|Δ with o+f^d_B only|actual Δ with both|
|---:|---:|---:|---:|
|96|−0.00012644965|−0.00109038554|+0.00122665861|
|128|−0.00062640404|−0.00121299452|+0.00027095557|
|160|−0.00043283256|−0.00098192074|+0.00044851536|
Thus on this actual history the spatially localized source contributions jointly regenerate high enstrophy; neither isolated *algebraic part* is sufficient. The fresh A–B cross is constructively positive after the interface correction on all three resolutions for this marker. This directly supports investigating surrounding zones in the next full shared work, while disproving the naive interpretation of the large negative stress cross on one finite path.

## 5. Reproduction and sole remaining target
See [summary](spatial_zone_replay/adjoint_summary.json), [all step contractions](spatial_zone_replay/adjoint_step_ledger.json) and scripts in the same folder. After original archive SHA verification and placement of MID-ZONES instrumented dense.inc, copy tg_stages.cpp, zone_adjoint.py, zone_vector.py, zone_interface.py there. Build and replay:
    mkdir -p parcel stages
    g++ -O3 -march=native -std=c++17 -DDENSE tg_stages.cpp -l:libfftw3.so.3 -o stage_replay
    for N in 96 128 160; do
      ./stage_replay "$N" 2 38.93 < times.txt > stage"$N".csv
      python source_zones.py "$N" 1 minmod
      python zone_adjoint.py "$N" minmod
      python zone_vector.py "$N" minmod
      python zone_interface.py "$N" minmod
    done
    python zone_adjoint.py 128 upwind
    python zone_interface.py 128 upwind
The source_zones runs provide the independent initial allocation check for the adjoint scripts. All runs performed. Raw stage fields are reproducible from the verified original archive; full per-step signed adjoint ledger and summaries archived. No additional external physical source.

Exact same idea generalizes to R_fresh (and the H-kernel): use its actual same-history endpoint test A_t f+b_t, preserve actual pressure and full negative D_0. Before assigning signed cross to a physical brake, carry the interface identity (1) or its native discrete analogue. The current numerical test evaluates high-band endpoint response, not the full global record R_fresh criterion. It is an old finite periodic history; spatial continuum convergence remains REFINE_REQUIRED. No claim that constructive inter-zone feedback is universal or that it must eventually fail. The sole open target remains the cumulative actual shared signed upper work bound; no new D₃ charge. ¾D₃ netaknuto.
