# Physics first — why the adverse fluid keeps growing despite pressure braking

Continuation of 15e8f56773667f4630eb4ffb2756adb7fdd973a7. Same optimized real 3D initial.tsv, ν=.01, Z0=1000, periodic unforced Galerkin evolution; no state reset, forcing or ¾D₃. All numbers are conditional identities or finite numerical diagnostics, not an R³ global proof.

## 1. Exact relative/absolute mechanism

For a smooth full NS trajectory use spatial averages on a periodic domain (or integrals on R³), Z=⟨|∇u|²⟩/2, P=⟨ω·Sω⟩, D=ν⟨|Δu|²⟩, Y=Z'=P−D, R=P/D on connected positive-P,D intervals. Separate normalized production a=P/(2Z) from physical squared inverse gradient length K=D/(2νZ):

    R = a/(νK),
    (log R)' = a'/a − K'/K,
    (log P)' = Y/Z + a'/a,
    (log D)' = Y/Z + K'/K.

The growth of total enstrophy contributes equally to log P and log D and cancels in the relative margin. The time-integrated signed loss is exactly

    log[R(s)/R(t)] = log[K(t)/K(s)] − log[a(t)/a(s)].

This retains all returns. It need not become large enough to hit R=1. It is an exact diagnostic, not a new boundedness theorem. Simultaneously Y(t)−Y(s)=∫(P′−D′). Positive Y′ despite a decreasing R means that absolute growth can still accelerate. In a finite-time divergence, Y cannot be bounded above on the entire final interval. No assumed monotone terminal branch.

On the prior N80half primary first record, from sampled relative crest .0005058001 to first sampled doubling .0119377429:

| endpoint logarithmic change | value |
|---|---:|
| log(P_end/P_start) | +.51647109 |
| log(D_end/D_start) | +1.63355134 |
| log(Z_end/Z_start) | +.66413968 |
| log(K_end/K_start) | +.96941166 |
| log(a_end/a_start) | −.14766859 |
| loss of log relative margin | +1.11708025 |

Thus **86.78%** of this relative-margin loss is caused by the rise of squared inverse gradient scale K, and 13.22% by the net fall in normalized stretching efficiency a. This statement concerns endpoint log changes, not independent budgets or causation by an artificial alteration of the field. The latter actually rose initially: ∫(a'/a)_+≈.057709 and signed negative contribution −.205371. ∫K'/K positive .969412 to recorded precision, while relative loss includes the tiny negative return −1.324e−6. Signed trapezoidal closure vs endpoint loss is −5.78e−6. No discarded intervals.

The source of the scale change follows exactly from the same fluid. Let X=2Z, L=−Δ, A=⟨Lu,Lu⟩, M=⟨∇Lu,∇Lu⟩, N(u)=−Π(u·∇u), G=⟨L²u,N(u)⟩. Then

    K'=2(G−KP)/X − 2ν(M/X−K²).

The second term is nonpositive by Fourier Cauchy. On actual N80half first-record field the two terms are +5086.85451 and −97.72923, so K'=4989.12528. On N96 first record +5512.17575 and −121.93696, K'=5390.23879; these are finite discrete Galerkin values and the quantitative discrepancy is retained. Nonlinear spatial/frequency redistribution, not viscosity, drives finer structures. Viscosity opposes that gradient-scale change even while its absolute cost D increases.

## 2. Cumulative pressure and production — a real replay

Independent diagnostic-only N80, div=4, replay from t=0 to .012 with unchanged initial coefficients and integration. All 333 previously recorded scalar rows, including time, all rates and pressure RMS, agree exactly as stored. No sequential splice. In the native finite Galerkin operator, decompose actual f=u_t into −P_K[(u·∇)u], −∇p_K and νΔu. The domain cutoff P_K is explicit; pressure has no curl. For any direction v the cubic functional derivative is

    dP(u)[v] = ∫ [2 curl(v)·Sω + ω·sym∇v ω].

Thus pressure component is −∫ω·H(p_K)ω. Viscous component comes from dP(u)[νΔu]. Convection component is the exact remainder and can be evaluated independently by the directional derivative on −P_K[(u·∇)u]. It is not assumed to be the untruncated continuum |Sω|² formula. See run_signed.cpp and check_signed.py (independent direct full three-dimensional contractions at saved native states, cubic integrated products resolved using 3K<N); no mixing of different pressure definitions.

At all sampled times from relative crest to the first completed numerical record, the signed pressure and viscous contributions to P′ are negative, convection positive. For the entire first-record window:

| source | ∫(P′_source/P) dt | ∫P′_source dt |
|---|---:|---:|
| native convection | +2.10899345 | +189557.89409 |
| same pressure | −1.58384930 | −146607.19962 |
| viscosity on P | −.00866711 | −774.97101 |

Pressure cancels **75.0998%** of the positive log-production contribution, but the remainder is still positive. Relative log production close to +.51647; net P itself increases. The stronger absolute pressure braking is not by itself a proof of an eventual turn. Direct increase in D is retained separately in Y; no double counting of viscosity or pressure across these different diagnostics.

## 3. Pressure itself has opposing internal responses

For stored actual native pressure, q=−Δp_K, H=∇²p_K, Hdev=H+q I/3, and exactly

    −⟨ω,Hω⟩ = ⟨q |ω|²/3⟩ − ⟨ω,Hdev ω⟩.

Native q is the projected pressure source, not a pointwise substitution of unprojected tr(A²). The deviatoric Hessian is determined by the same nonlocal Poisson equation, including near and far zones, not a second independently variable pressure. From independent actual N80half first-record full field:

- Trace part −91,190,309.83; deviatoric part +59,682,460.71; combined −31,507,849.12.
- In the same field convection gives +36,062,827.11, viscosity −155,169.45; actual P′ +4,399,808.54.
- All terms have different role from energy; no sum with G′.

At N96 first record the same signs are observed. In the later stored warning row pressure RMS falls from 600.43279 to 597.78719 while its actual q RMS increases from 13970.90657 to 14510.17166; characteristic pressure wave number sqrt(||q||₂/||p||₂) rises 4.82370→4.92678. These are endpoint facts about the discrete pressure distribution, not claims about every mode or every interval. This reproduces the pressure/source mismatch from the Taylor PDF on an independent strongly growing field. Net P′ remains positive.

The second diagnostic-only replay (signed80split), again with 333/333 scalar values exactly identical to the original, computes both internal terms at every accepted step without changing the state. From relative crest to the first doubling:

| pressure contribution | ∫(P′_source/P) dt | ∫P′_source dt |
|---|---:|---:|
| trace | −9.656080507 | −838528.858443 |
| deviatoric | +8.072231210 | +691921.658828 |
| **same pressure total** | **−1.583849297** | **−146607.199615** |

Thus the positive deviatoric response compensates **83.5974%** of the negative trace log-production contraction on this single observed record. No instantaneous sign cancellations were imposed; the measured trace was negative and deviatoric positive on each sample in this window. This is *within* the pressure term already counted above; it is not an additional energy reserve or extra damping. Direct instantaneous internal split error ≤7.46e−9 compared with terms of order 1e8. Independent direct differentiation on 20 stored state rows gives maximum relative P′ mismatch 4.12e−14, maximum absolute K′ mismatch 7.77e−10, and maximum absolute direct trace/deviatoric split mismatch 2.81e−6 at the four repeated split states; no interval guarantee is inferred. 


## 4. Finer grids and scope

The initial datum was not reoptimized as grid changed. N112 and N128 use the same solver, adaptive temporal divisor 2, requested t=.022 and the existing stop at sampled outer enstrophy >.005. The warning row remains REFINE. Scalar interpolation is only for comparing histories, not matching full-field H². The pressure derivative and D″ are measured on the native projected dynamics.

| Control | first sampled doubling bracket | last time / status | Z/Z0 at last sample | R at last sample |
|---|---|---|---:|---:|
| N80 half | [.011902699,.011937743] | .012 horizon | 2.00814 | 64.21 |
| N96 | [.011888505,.011947127] | .01426368 REFINE | 2.25474 | 45.62 |
| N112 | [.011891170,.011940186] | .01540552 REFINE | 2.39050 | 36.99 |
| N128 | [.011899002,.011942094] | .01620127 REFINE | 2.49012 | 31.59 |

At common t=.012, linear interpolation of native actual rows gives Z=2008.58/2008.78/2008.84 and Y=103496/103648/103707 (N96/112/128); p_rms′≈−60.36/−59.86/−59.82. D″ however changes from 7.115e7 to 8.024e7 to 8.576e7; high derivatives not yet converged. The finite tail fraction at t=.012 decreases .0016429→.0008061→.0004755. Native Y′ positive throughout including stop rows; no actual turn. At the final N128 warning sample, loss of log relative margin 1.834596 out of 5.287567, with log K increase 1.692314 and net log a decrease .142281. Absolute Y≈126829.34, Y′≈6.42498e6.

The first ratio crest is near .0005 on all lanes; the normalized production a crest at ~.0024 is later and occurs well before the pressure RMS crest near .01194. K' is positive at all sampled nodes in these windows. At first completed numerical record the fraction of total relative loss accounted for by log K is .86781 (N80half), .87082 (N96), .87487 (N112), .87356 (N128). This specific timing and signed decomposition recur across controls of the *same datum*, not four independent fluid configurations.

Independent direct first-record N128 field: convection +36.349106e6, pressure −31.457715e6, viscosity −.172683e6. Trace −90.936401e6 and deviatoric +59.478685e6. N128 last warning field: pressure RMS 592.28204 while source q RMS 15007.76490 vs 13969.88660 at first record; effective pressure wave number 4.82352→5.03377. Trace contraction −101.718109e6, deviatoric +51.669202e6, total −50.048907e6. Both growing absolute braking and falling relative margin coexist with positive production and net acceleration. No extrapolation beyond warned snapshots.

**Next physical target:** distinguish which spatial directions and source zones feed the deviatoric compensation that preserves the remaining production. The same-pressure trace and deviatoric parts are algebraic, not separately tunable fluids. The cumulative nonlocal response can be studied with the actual Poisson kernel; neither the sign nor the strength of the near/far parts may be assumed. No universal global conclusion follows.

## 5. Reproduction

From the same subdirectory containing initial.tsv and prior run.cpp, use the same pinned flow.hpp/pocketfft as in the previous stress report.

    ./run n112 initial.tsv 112 2 .01 .022
    ./run n128 initial.tsv 128 2 .01 .022
    g++ -O3 -std=c++17 -pthread -I PATH_TO_JNI -I PATH_TO_POCKETFFT run_signed.cpp -o run_signed
    ./run_signed signed80split initial.tsv 80 4 .01 .012
    python cumulative.py
    python check_signed.py signed80split n96 n112 n128

The run_signed.cpp version now adds the final trace/deviatoric columns; earlier signed80half diagnostics were identical except absence of these two columns. Native actual histories and SHA256 provenance saved. Large full field payloads can be reproduced from the pinned input/operator and times; the manifest records their hashes. Neither losing normalized production margin nor observing pressure's strong negative work necessarily caps net growth globally.
