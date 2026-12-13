# DRNAS PHYSICS25 — pressure feedback and omitted-mode tangent gap
13.12.2026. Main checked at 83d8b43b44ea5b2d3ea43e74499661d4fd844c25 before write. Follow-up to PHYSICS24, PHYSICS23 and the existing FIELD-PRESSURE-FEEDBACK-24 and FIELD-PRESSURE-STRETCH-EVOLUTION, which already document the vorticity identity and pressure sign controls. No bibliographic novelty claim. General R³ regularity OPEN.

## Exact full-field identities
Smooth real solenoidal unforced NS, adequate decay on R³ or periodic boundary conditions. A=-Δ, N(u)=-P_Leray[(u·∇)u]=P_Leray(u×ω), S=sym∇u, Ω=skew∇u, H=Hess p, E=||u||²/2, G=||ω||², P=||∇ω||², I=∫ωᵀSω=<Au,N(u)>. Here P as a scalar is palinstrophy; P_Leray is the projection. G'=2F, F=I−νP. From D_t ω=Sω+νΔω and D_t S=−S²−Ω²−H+νΔS, Ωω=0:
I'=∫|Sω|²−∫ωᵀHω+ν∫(2Δω·Sω+ωᵀΔSω).
Independent route via I=−(4/3)∫tr S³:
I'=2∫|S|⁴+∫|Sω|²−∫|S|²|ω|²+4∫S²:H−4ν∫S²:ΔS.
Use tr S⁴=(tr S²)²/2 for traceless symmetric 3x3 S, Ω²=(ωωᵀ−|ω|²Id)/4, advection integrates to zero. Pressure Poisson −Δp=|S|²−|ω|²/2, with separately removed means for the two sources on T³. Decompositions refer to different but exactly equivalent integrated contractions; do not identify their individual terms. H=H_dev+(Δp/3)Id. In vorticity route the pressure contribution is B_p=−∫ωᵀHω, its trace part −(1/3)∫|ω|²Δp and remainder B_dev. No fixed sign for either pressure or viscous contribution follows universally. For physical R³ norms I has dimension L³/T³, I' L³/T⁴, normalized periodic means divide by domain volume.

## Exact omitted-mode correction
Let a smooth bandlimited snapshot u=P_Λu be the initial state, Λ symmetric retained Fourier set, and h=(Id−P_Λ)N(u). Compare full instantaneous tangent f=N(u)−νAu to Galerkin tangent f_Λ=f−h, NOT separately evolved trajectories. I' along any tangent v equals −4∫S²:sym∇v=4<div S²,v>. Hence
I'_full−I'_Λ = 4< (Id−P_Λ)P_Leray div S²,h>,
|I'_full−I'_Λ| ≤4||(Id−P_Λ)P_Leray div S²||₂ ||h||₂.
P' agrees exactly at this snapshot because Au and A²u are retained, so F' difference equals I' difference. On I,P>0 log Θ derivative difference equals (I'_full−I'_Λ)/I.
Further differentiating I=<Au,N(u)> in direction h gives
I'_full−I'_Λ = ||∇h||₂²+<Au,DN(u)[h]>,
DN(u)[h]=P_Leray(h×ω+u×curl h).
Orthogonality of retained and omitted modes yields the first term. This is a separate independent computation. It isolates a nonnegative contribution of creation of modes from signed coupling to the current field. Neither term gives a universal sign for the total. These are exact snapshot formulas, not rigorous truncation-error enclosures for evolved solutions. The earlier finite-Galerkin Taylor forecasts apply to projected trajectories and cannot be transferred to full NS solely from good energy or scalar identity residuals.

## Executed archived-field checks
FT31-J run 48820922888, artifacts 16543303021 and 16545436123; hashes checked against GitHub provenance. Four matched snapshots t=8.8,9.1,9.2,9.5 on each of N96 and N128, ν=.003, original dt=.00625. Stored V/n³, normalized spatial means. Strict input cubic cut |k_i|≤31/42. Zero-pad to 144³/192³, so each padded dimension >4 input bandwidth; resolves all quadratic output modes and exactly integrates quartic products of the input trigonometric interpolant up to floating arithmetic. Padding is not new physical resolution. Calculate full rotational projected N on expanded spectrum, pressure Hessian contractions independently from Poisson source split, strain and vorticity viscous contractions independently; recover retained tangent with original mask. No new DNS integration, no interval certification.
|N|t|I'_full|I'_Λ|F'_full|F'_Λ|B_p|
|---:|---:|---:|---:|---:|---:|---:|
|96|8.8|58.70610791|4.43375723|52.91553216|-1.35681851|-39.57801868|
|96|9.1|61.12529788|-.29317105|55.99785369|-5.42061524|-43.98131310|
|96|9.2|60.92253836|-1.77388714|57.78161310|-4.91481240|-45.49258318|
|96|9.5|57.21082870|-3.68276420|58.93350405|-1.96008885|-44.84298679|
|128|8.8|28.93778485|3.84172374|23.12349519|-1.97256592|-43.71971109|
|128|9.1|28.25845421|.27477815|22.33210823|-5.65156783|-46.65306376|
|128|9.2|27.36317920|-1.39421594|24.38403599|-4.37335915|-47.54642691|
|128|9.5|24.12162404|-3.68492578|26.40364452|-1.40290530|-46.26617750|
All eight full F'>0 and retained F'<0. All eight B_p<0; on N128 at 9.2, production 177.86425123, pressure −47.54642691, viscous contribution −102.95464512. Pressure source S/omega +89.21420474/−136.76063165; isotropic/deviatoric pressure contribution −400.81201976/+353.26559284. Pressure split is a signed algebraic accounting on the same input, not causal ablation. Omitted-mode correction decreases with resolution but remains large. At 9.2 N96/N128 full−retained 62.69642550/28.75739514, correction bound 114.47778822/49.91927199; bound passes all eight with minimum slack 18.69032193. Independent D I[h] at 9.2: N96 creation 401.34020053, coupling −338.64377503; N128 215.13013723, −186.37274209. Max defects across eight: full strain form 4.2633e−13, full vorticity form 1.1369e−13, viscous forms 2.8422e−14, reference projected I' 6.2528e−13, projected P' 3.6835e−11, omitted-mode identity 2.8422e−14. Two additional creation/coupling defects ≤4.2633e−14. These are absolute arithmetic residuals, not PDE-error bounds. Earlier FIELD-PRESSURE-FEEDBACK-24 projection obstruction at lower grids persists here; no sign-convergence claim. Same initial family, no independent holdout. The instantaneous F' sign does not imply a future crossing or blowup; even a tiny omitted-mode time layer could matter. Need independent resolution refinement of full tangents and validated control of high-tail correction over time.

## Provenance
Local archive DRNAS_PHYSICS25.zip, SHA256 bebae74f9b6f15b643e06be09972902cd95c383e60121268018b44cfc4a5c3c8, CRC PASS. Script DRNAS_PHYSICS25.py SHA256 c568c0e1da64dd9cddca7974cfe383ce7975e52de0a63288eb4f8dbba85c5e22; raw JSON N96 7a4d5ff2b2b96c72b3f1aac5842f7d4e799fdb6e8ecd780ad0328e08f6193352, N128 767cbc71eb299119c7070920c0e43ad04f6be2bd5d59ddf90e11b964646cb7a7. Reproduce in archive directory with original two large ZIPs: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python DRNAS_PHYSICS25.py --tag n96fine (repeat n128fine); add --indices 4 --feedback for independent coupling. Remove prior result JSONs to regenerate rather than resume. This commit saves the verified text, not the binary archive or raw files. No fresh native CORE run or PDF modification. No global proof promotion.
