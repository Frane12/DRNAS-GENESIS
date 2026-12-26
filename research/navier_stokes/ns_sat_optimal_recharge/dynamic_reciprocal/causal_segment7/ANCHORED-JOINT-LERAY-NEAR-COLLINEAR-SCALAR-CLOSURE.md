# Joint scalar Leray source: comparable-output nearly collinear cone contribution
A further bounded full unmasked joint pressure/transport source subset, distinct from previously credited thin same-helicity radial self-bands. This exploits actual solenoidal angular structure and Leray projection. No assertion for x-dependent masked pressure or full comparable source. All old subtractions remain explicit.

## 1. Disjoint angular groups on actual radial dyad
Use exact unmasked joint representation P+C=⟨Ψ,P_Leray(u×ω)⟩ in ANCHORED-JOINT-LERAY-SCALAR-THIN-HELICAL-REORGANIZATION.md, same receiving multipliers, scalar coefficient, known pressure subtractions. On each original source radial dyad K≤|k|<2K choose η=[Q(1+log(2+R0K))]^-1 up to fixed constants. Partition the unoriented directions S²/{±1} measurably into finitely many disjoint cells each within angular η of an axis n_a (finite net and Voronoi tie-break); lift to symmetric double cones. Each v_a is the actual Fourier projection of full velocity in this radial dyad and cone, with BOTH helicities, preserving real solenoidal field. Let ω_a=curl v_a, Z_a=||∇v_a||₂². All these supports disjoint, Σ_a Z_a=Z_K. No derivative of the angular partition, since source partition is instantaneous.

Split into parallel and perpendicular components relative to fixed n_a. Solenoidality of v_a and ω_a, and cone geometry, give pointwise Fourier longitudinal fraction ≤Cη for both fields. Thus
||v_parallel||₆≤Cη√Z_a,
||ω_parallel||₃≤Cη K^(1/2)√Z_a,
where derivative L² contraction and Sobolev/interpolation on actual projected fields suffice. Similarly ||v_perp||₆≤C√Z_a, ||ω||₃≤C K^(1/2)√Z_a. Consequently all cross-product terms containing a parallel factor have L² norm ≤Cη K^(1/2) Z_a.

The remaining product v_perp×ω_perp is pointwise parallel to n_a. Its Fourier support lies in the sum of the two source cone supports; hence transverse component relative n_a has size ≤Cη K, whether the source frequencies are same or opposite directions. Restrict its actual OUTPUT to |k|≥c0 K with fixed c0>0. Then ||P_Leray(k)n_a||≤Cη/c0 on this support, so after Plancherel
||P_{|k|≥c0K} P_Leray(v_perp×ω_perp)||₂≤Cη K^(1/2) Z_a.
Combining the small terms gives this same bound for the complete v_a×ω_a projected comparable-size output. No analogous assertion for the potentially very small output arising by cancellation of opposite source wavevectors.

## 2. Comparable receiving sum
Restrict original scalar RECEIVER dyad λ to fixed ratio λ∼K as in earlier thin-band result. Its exact full-input adjoint receiver satisfies ||Ψ_jλ||₂≤C min(1,(r_j λ)^2) λ^-1/2 Z by previous projected u and h Besov estimates. Thus
Σ_j |⟨Ψ_jλ,P_{|k|≥c0K}P_Leray(v_a×ω_a)⟩|≤C η log(2+R0K) Z Z_a.
Sum finite comparable receiver dyads and all disjoint angular cells/radial dyads before time integration. This is ≤C Z²/Q≤C Z0 Z, uniform finite. No angular cell count appears. This angular estimate covers both helicities and arbitrary radial separation within the same dyad.

## 3. Exact nonoverlap with earlier narrow-helicity source allocation
The old thin radial/helicity self-band v_b×ω_b included every angular cell within each b and its internal cross-cell interactions. Refine both partitions by exact intersections v_{a,b}=P_a v_b. The overlap of the present same-angular-cell source with the old same-thin-band source, on the new comparable OUTPUT and receiving masks, is precisely Σ_{a,b} v_{a,b}×curl v_{a,b}. It obeys the old thin estimate under these further contractive restrictions (same helicity and same narrow radial interval); disjoint intersections sum their Z_{a,b}, no cell-count factor. Thus allocate ONLY
P_{|k|≥c0K}P_Leray[Σ_a(v_a×ω_a − Σ_b v_{a,b}×curl v_{a,b})]
on comparable receiving λ. This is the exact sum of within-cell interactions between different earlier thin bands or opposite helicities, excluding all already assigned self-terms. Its uniform absolute prefix bound follows by subtracting the overlap of two bounded full-source expressions. Previous thin allocation remains unchanged, including cross-cell terms within its narrow radial/helicity bands.

This allocation concerns only the full reconstructed joint unmasked source P+C. All original pressure source/input/receiver allocations remain as their exact known signed subtractions from that representation; do not assert this angular estimate after x-dependent stress masking. Cross-cell interactions, outputs much smaller than source K, other radial-dyad interactions and comparable scalar diagonal generally remain open. No compulsory collinear geometry, no sign assumption, no extra D3 debit. Global regularity open.