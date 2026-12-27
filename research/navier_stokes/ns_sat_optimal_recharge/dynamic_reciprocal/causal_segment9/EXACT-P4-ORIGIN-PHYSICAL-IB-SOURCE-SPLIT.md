# Explicit physical P4 origin T_alpha source cross-check
Separate exact scalar complex Fourier products, pressure from raw advective divergence (p_hat=-i k·N_raw/|k|²), q=(omega·∇)u=Sω, S_ij=(∂j u_i+∂i u_j)/2. Direct pww and trace pressure, gradient strain and mixed gradient terms checked independently against Leray derivative P′. No energy triad mapping presumed.

| T_alpha source term | Exact value | I_b,s numerical preview |
|--|--:|--:|
| ||q||² | 2057/512 | +119522.666818 |
| isotropic pressure −1/3∫|ω|²Δp | −7979/384 | −618163.252984 |
| anisotropic Hessian pressure | 123823/5120 | +719477.645766 |
| −2ν Σ ∂ω S∂ω | −3/1000 | −89.249789 |
| −4ν Σ ∂ω (∂S)ω | 0 | 0 |
| −2ν GA | −3/500 | −178.499578 |
| +2ν² B | 401/8000000 | +1.491215 |
| −4Y²/Z | −60543961/548000000 | −3286.822234 |
| Total | 9605800493/1315200000 | +217283.979214 |

Exact ν=1/1000, b=1, initial 20 modes, generated N and u_tt full support. Multiply each T_alpha term by exact xi d0 to obtain I_b,s. Code prints exact rational for each Ibs too. Exact mixed zero here is genuine direct contraction at t0, unlike unassigned archived P4 spectral channels (which are NOT zero). Do not extend local sign or zero to later times without full continuum observable enclosure.
