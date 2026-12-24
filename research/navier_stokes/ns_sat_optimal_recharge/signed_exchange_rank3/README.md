# Independent signed transverse/parallel exchange — rank3 Euler and NS

Companion to SIGNED-TRANSVERSE-PARALLEL-EXCHANGE.md. The equations are exact on full smooth solutions; the finite-grid pressure/gradient and region integrals below are numerical evaluations of actual fields, not proofs of cumulative bounds or regularity. Same rank3 initial field used in coupled quadratic brake and Euler control. All spatial integrals use periodic spatial-average normalization. In Euler ν=0, ell=0 and the ν-weighted J-product/storage estimate is undefined, not used.

## Exact Euler initial integral cross-check

At t=0, U=442, E=221, Z=N=966, H=134. Since ell=0, χ=|L|²≥0 and η=|u|²|ω|²≥0. Exact rational full Fourier convolution gives

| term | exact |
|---|---:|
| U | 442 |
| Z | 966 |
| H | 134 |
| chi_integral | 258846 |
| g2_integral | 80780 |
| eta_integral | 339626 |
| Qchi | -2304092/9 |
| Qg | 6383336/45 |
| Qeta | -5137124/45 |
| SB | 6163/22218 |
| Sparallel | 2885/33327 |
| SC | 24259/66654 |
| SBprime | -20681107/48290823 |
| Sparallelprime | 25106482/241454115 |
| SCprime | -11185579/34493445 |

These derivatives use full L_t and g_t directly from projected Euler, not the geometric decomposition. Thus exact initial S_B and S_C fall, S_parallel rises. **The rotational exchange itself has opposite sign**: the parallel contribution R=2a r² v·Sξ has negative integrated sign (approximately −232408.07) and the transverse contribution −R positive; the net g² source is positive because pressure/strain outweigh that debit. Do not equate signed helicity-stock growth with the sign of rotation.

## Full physical field evaluation

At every field use adaptive N=M_p/E, ell=2ν²N/E. At t=0 M_p=221×966 exactly. For archived NS fields M_p is max of *accepted archived samples* up to the snapshot; no continuous supremum or exact record occupancy claimed. At Euler replay use max of dense accepted RK4 samples. All snapshots appear to be advancing product records except ν=.05 at t0. The sample-based record normalization and cutoff sinks use ρ'=2K/Z at such records and zero off records; this is a numerical diagnostics convention, no interval-certified record classification.

Compute physical pressure from full nonlinear Poisson Δp=−tr((∇u)²), and all velocity/vorticity gradients from Fourier derivatives. At r=0 avoid division; use α=(ω·Sω)/r² where r²>0 and evaluate polynomial products. The rotation pair is implemented R=2g u·Sω−2αg², so exact algebraic cancellation R+(−R)=0 pointwise. Pressure split uses Pparallel=−2g ω·∇p and Ptrans=−2r²u·∇p−Pparallel. Independent polynomial source Cχ=2L·(−∇p×ω+u×Sω)−2ell ω·Sω, and g² transport 2g ω·∇(e−p), compared pointwise with geometric decomposition.

Full diffusion terms are included: Dχ=−4νL·Σ(∂u×∂ω)−2ν|∇L|²+2νell|∇ω|²; Dg=−4νg Σ∂u·∂ω−2ν|∇g|²; Dη=−2νr²|∇u|²−2ν(|u|²−ell)|∇ω|²−2ν∇|u|²·∇r². Verify Dχ+Dg=Dη, Qχ+Qg=Qη pointwise. Largest relative residual across all quadrature records 1.089976e-15. All products calculated on full padded grids; masked positive-part integrals are refined quadrature, not exact rational masks. Separate region B and C\B. The nonnegative interface diffusion measure is NOT computed, so reported NS normalized net is **before boundary sink**, not an equality for Sθ′. At Euler ν=0 there is zero boundary diffusion and ell movement; the smooth identity gives dSθ/dt by interior−normalization.

## Accepted data lineage and matched replay

- Same exact t0 field, grids M64/96/128.
- Existing rank3 accepted snapshots: low ν=67/116700 t=.03 N32half and t=.05 N48; ν=.05 t=.05 N48. Local archives read only, each SHA256 stored, E/Z match independently accepted source CSV. No redundant NS integrations.
- Euler deterministic N48 dt=.00025 replay of existing accepted prefix, only to retain fields at t=.03 and .05. At every step palinstrophy-tail≤1e−4, divergence<1e−10, E residual relative<1e−7. Full projected B_out checks at the two saved fields. At t=.05 tail=2.35187e−5, B_out=3.77829e−8; accepted by N48 strict gate, beyond N32 strict horizon .039, so matched quadrature of the same replay field is not new dynamical grid refinement. At .03 within common strict acceptance of N32/N48. No complete lifecycle or repeated activation in this prefix.

## Selected M128 quadrature results

S terms normalized; raw η integral = N² S_C. R is **parallel** rotation; transverse −R exactly cancels it. Qη source on B is deformation+pressure+diffusion. C\B source separate. Net θ denotes normalized interior−normalization−cutoff (before uncomputed NS boundary sink).

| field | t | ν | S_B | S_parallel | S_C | raw η+ | R parallel | B pressure sum | B deformation | B total diffusion | C\B Qη | θ=0 net | θ=1 net |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| INITIAL | 0 | 0.0000 | 0.27738770 | 0.08656645 | 0.36395415 | 339626.00 | -232408.07 | -144722.31 | 30564.00 | 0.00 | 0.00 | -0.428262 | -0.324281 |
| INITIAL | 0 | 0.00057412 | 0.27738770 | 0.08656645 | 0.36395415 | 339626.00 | -232408.07 | -144722.31 | 30564.00 | -1732.52 | 0.00 | -0.428185 | -0.324118 |
| INITIAL | 0 | 0.050000 | 0.27736508 | 0.08656645 | 0.36393153 | 339604.89 | -232408.07 | -144750.36 | 30550.69 | -150867.47 | 23.78 | -0.522937 | -0.443115 |
| Euler_replay_N48 | 0.03 | 0.0000 | 0.23501532 | 0.09697015 | 0.33198547 | 373686.44 | -19610.15 | 262566.26 | 2152131.70 | 0.00 | 0.00 | -2.137908 | -1.703137 |
| NS_low | 0.03 | 0.00057412 | 0.23502174 | 0.09697177 | 0.33199351 | 373621.78 | -19613.22 | 262472.36 | 2151522.31 | -2384.05 | 0.00 | -2.137483 | -1.702692 |
| Euler_replay_N48 | 0.05 | 0.0000 | 0.18960806 | 0.10301609 | 0.29262414 | 440233.14 | -23811.06 | 633192.03 | 3656499.20 | 0.00 | 0.00 | -2.273196 | -2.153899 |
| NS_low | 0.05 | 0.00057412 | 0.18962562 | 0.10301886 | 0.29264447 | 440078.52 | -23767.83 | 632782.07 | 3654529.42 | -4006.54 | 0.00 | -2.272532 | -2.153106 |
| NS_.05 | 0.05 | 0.050000 | 0.19110575 | 0.10326021 | 0.29436595 | 426999.97 | -20260.87 | 598452.76 | 3489020.92 | -333641.95 | 280.71 | -2.215962 | -2.085498 |

Key quantitative findings:

- At low ν .05, raw η+ grows 339626→440079 even though S_C declines .363954→.292644. Euler .05 is almost identical, with no viscous contribution. Raw production/pressure source turns from negative at t0 to strongly positive by t=.03, while normalization is larger. Thus normalized stock decline cannot be identified as physical loss of raw stock or automatic inviscid/viscous self-braking.
- Internal rotation has large opposite-signed local contributions. In low ν .05, R positive gross≈423082 and negative gross≈446850, signed≈−23768, with exact transverse opposite. Cancellation by θ=1 removes all these gross terms algebraically, but parallel pressure is strongly positive and net θ=1 is **less negative** than θ=0 at sampled states. No stronger global estimate claimed.
- Mixed viscosity is an actual positive contribution: at ν=.05 t=.05, B total diagonal Dη≈−616798.02 but mixed term +283156.07 (45.9% compensation), leaving signed Dη≈−333641.95. At low ν same instant diagonal≈−7420.03 and mixed +3413.49 (46.0%). Do not spend both diagonal sinks independently of mixed source.
- On C\B at ν=.05 t0, volume is tiny (~6–7×10⁻⁵), and Qη sign varies with quadrature; no reliable sign asserted. At ν=.05 .05, sampled C\B volume≈1.326×10⁻⁴ and Qη≈280.7 (M96 ≈297.0). Both low and Euler have no sampled C\B region. This is not a uniform absence theorem or a certified fine interface integral.
- Sparse time snapshots cannot justify a time integral or compensation through infinitely many reactivations. No complete life cycle is claimed. Remaining obligation is cumulative signed Qη including pressure, aligned stretching and mixed diffusion after legitimate geometric cancellation.

Reproduce initial and archived snapshot results: `python3 signed_exchange.py <directory-of-authorized-rank3-NPZ-and-matching-CSV>`; exact Euler initial check `python3 exact_initial_stock.py`; deterministic accepted Euler replay `python3 replay_euler.py`. No artificial pressure-off calculation or independently specified fields.
