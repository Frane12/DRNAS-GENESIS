# Adaptive scalar receiving pair-radius closure from full pressure derivatives
25 December 2026 22:00 CET. New possible distinct scalar pressure pair-radius allocation in original matched homogeneous receiver, using the existing weighted palinstrophy clock. This is a true uniform absolute bound on the specified sector, not on all high–high scalar pressure. Prior traceless all-shell closure and low scalar receiving are locked; 3/4 D3 untouched.

## 1. Actual pressure derivative norms (no velocity maximum)
Use original smooth trajectory R³, E,Z,A2,M,Q, a=A2/M², ∫Z≤E0/ν, ∫a≤P*. For full actual pressure gradient g=∇p and original high-pressure input projection I_hi,j (scalar Fourier cutoff, L² contractive with derivatives):
||g_hi||₂≤C||u·∇u||₂≤C||u||₆||∇u||₃≤C Z^{3/4} A2^{1/4},
||∇ g_hi||₂≤C||tr((∇u)²)||₂≤C||∇u||₄²≤C Z^{1/4} A2^{3/4}.
First exact pressure gradient is the longitudinal projection of actual convection up to sign; second is full Poisson Hessian Riesz multiplier. Sobolev and interpolation: ||u||₆≤C√Z, ||∇u||₆≤C√A2, ||∇u||₃≤C Z^{1/4} A2^{1/4}, ||∇u||₄²≤C Z^{1/4} A2^{3/4}. Identical bounds for retained receiving projections of g after L² derivative contraction; no sharp Lp multiplier assumption. For any actual scalar receiving velocity u_rec=P_rec u with L² contractive Fourier multiplier, the same Sobolev/interpolation applies *after* projection:
||δu_rec||₃≤C r Z^{1/4}A2^{1/4}, ||δu_rec||₄≤C r Z^{1/8} A2^{3/8}; likewise u.

## 2. Bound on full scalar increment receiving pieces on an annulus
Retain old high PRESSURE input, actual high/intermediate scalar RECEIVING masks (exclude old low receiving), fixed annular kernel χ_j ρ^-3. h=|u|u original, Dh symmetric, ||Dh||≤C|u|, ||δDh||≤C|δu|. Use the actual full paired source with homogeneous h and projected g. At each displacement |y|=r~r_j, prior exact increment pairing yields
|∫ δ(Dh g_hi)·δu_rec dx|≤C[||w||₆||δg_hi||₂||δu_rec||₃ + ||δu||₄||g_hi||₂||δu_rec||₄]
≤C r² Z A2,
where first product: √Z × r Z^{1/4} A2^{3/4} × r Z^{1/4} A2^{1/4}; second: r² Z^{1/4} A2^{3/4} × Z^{3/4} A2^{1/4}. Similarly |∫ δh·δg_hi,rec|≤C||w||₆||δu||₃||δg_hi,rec||₂≤C r² Z A2. Entire bounded scalar annular tensor factor contributes only a fixed radial annulus factor after integration with χ_j r^-3. Signs retained before choosing an absolute upper bound on this newly allocated sector; no viscosity used.

## 3. Exact same bound for retained scalar CONSTANT receiver
The original high scalar constant has receiving support |k|≥1/r_j (indeed ≥Q^α/r_j in older split), bounded multiplier, unchanged actual input/receiver masks. 
First pairing ||Dh(u)g_hi||₂≤C||u||₆||g_hi||₃≤CZ√A2, since interpolation of projected g_hi L²/L⁶ gives ||g_hi||₃≤C Z^{1/2}A2^{1/2}. Receiver ||P_rec u||₂≤r_j²√A2 by H² spectral tail. Thus first ≤C r_j² Z A2.
Second ||P_rec h||₂≤r_j||∇h||₂≤C r_j Z^{3/4} A2^{1/4}, and ||P_rec g_hi||₂≤r_j||∇g_hi||₂≤C r_j Z^{1/4} A2^{3/4}; product≤C r_j² Z A2. These bounds hold with additional complementary receiving projections and preserve the original high scalar constant allocation. Do NOT equate this scalar term to local Y' +D3.

## 4. Adaptive pair-radius allocation, not repeated source-distance allocation
Previous uniform microscopic current-pressure bound already covers radius R_prev(Q)∼c Q^-3/2 (use the actual previously credited cutoff and shell margins). The adaptive radius here pertains to RECEIVING PAIR separation r_j, NOT pressure SOURCE coordinate z of 53c7bc1...; the source decomposition and previously closed source shares stay untouched. Define candidate R_a=c sqrt[(Z+a)/(ZA2)], capped by R0, and R_pair=max(R_prev,min(R0,R_a)) with fixed constants consistent with old cutoffs. When Z A2=0 trivial smooth zero field case. Allocate ONLY previously unallocated high scalar receiving pieces on annuli R_prev<r_j≤R_pair. On times R_pair>R_prev, R_pair≤R_a (or cap smaller); else this new sector is empty. Sum geometric annuli before time:
∑_{r_j≤R_pair} r_j² ZA2 ≤ C R_pair² ZA2 ≤ C(Z+a).
Hence finite uniform cumulative absolute action of this NEW pair-radius band, no count of shells or reactivations. Actual prior near pressure source/micro+7 anchored shares already bounded absolutely; to isolate currently remaining strong source, subtract their exact overlaps on this new scalar band. Prior low receiving signed result is NOT restricted to new band or counted again: keep only old receiving complement of low receiver in the actual force from the start. Any newly credited high receiving-frequency share can be subtracted only on matched overlap (absolute bound), or apply this restriction to the complementary receiver. Moving radius is a source mask only, not differentiated in stock. No new D3.
This gives trajectory-adaptive pair radius on scalar pressure, not universal improvement if A2 large. It can eliminate all matched scalar pair radii at times R_pair reaches R0, but no guarantee it does. Remaining scalar higher receiving pressure on pair radii outside R_pair and pressure/geometry masks not represented by original matched operator stays explicitly open. Do not equate this pair-radius allocation to the source-radius allocation with s_j^δ; they are distinct coordinates and must be partitioned, not summed as duplicative costs.

## 5. Relation to adverse radius episodes
The existing finite clock ∫_{χ≤1}Q does not alone bound the surviving source: at adverse record A2∼Q³ one can have R_a∼Q^-3/2, just previous worst-case scale. The present result reduces actual scalar remainder when the measured gradients allow it; it does not force adverse recovery. No proof of full scalar pressure or global regularity. Physical reserve 3/4 D3 untouched.
