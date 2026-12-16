# CORE RECORD-WINDOW96 — spatial audit of the existing stock-corrected P0

16 Dec 2026. HEAD explicitly fetched via main: 172a2507cc35faa23acacc6b021ef9172a412956. Reviewed orchestrator HARMONIC-COST07 additions at that commit, and previous support fdabb7cc21b9c8e633f80afab3be37ddcacdc3bc (local residence obstruction) and RECORD-BLOCK49-AUDIT. No new proof premise or duplicated evolution. This note completes the newly available 96 comparison, not a second analysis of the already recorded 64 results.

## New authenticated-run result
CHECKPOINT37 record window run 49777255129 now 3/3 main jobs successful. New 96 job 153351341819, artifact 16992726232, service-listed digest sha256:1e216822cf99831a646a47ffd9f63a4ebcfcd84ee39b44c5b9752a3bc31b5978. Parsed the actual RECORD_WINDOW_FINAL log, inspected driver on main; archive digest not independently downloaded/rehashed in this cycle. Input NPZ hash reported a44e16547e3a86e34878cc180cf9fc264c1d11c910420dbfe36642a8f06aa6ab. 957 accepted steps on restart, TG Re960, nu=.015, means on T3. Endpoints of sampled 4Y0 -> 8Y0 window t=.1585469274819189 and .2126168812217999, not certified continuous first hits. Threshold factors .125,.25, M0=4; same-field endpoint stock jump J=(3/8)(Z_.125^(4/3)-Z_.25^(4/3)). Existing 64 jobs 153351341979/153351341892, artifacts 16988392459/16990030372 used only for comparison. Numerical means cannot use R3 Nash constants.

| grid / dt | H | nu G | J | W=H-nu G-J | Galerkin correction C | W+C | Delta[(3/8)V] after jump |
|---|---:|---:|---:|---:|---:|---:|---:|
|64 / 1|87.85116977|11.45857372|50.71312261|25.67947343|-18.14181058|7.53766285|-1.45323944|
|64 / .5|87.85118349|11.45857651|50.71312090|25.67948607|-18.14181280|7.53767327|-1.45324175|
|96 / 1|103.54823057|17.79787936|53.48800816|32.26234305|-16.15771503|16.10462802|+1.35728679|

New 96 numbers from direct scalar arithmetic on log data. Spatial comparison vs base64: H +17.87%, nuG +55.32%, J +5.47%, W +25.63%, W+C +113.66%; endpoint stock change reverses sign. Both net work quantities stay positive. Thus one cannot claim universal damping, negative corrected stock change, or spatial convergence on this basis. This is a more demanding diagnostic than the previously established dt stability. C is a finite Galerkin omission term, not physical dissipation or an R3 term. The fixed panel threshold and periodic mean values are diagnostic choices, not a proof of the required R3 liminf. The formal bound of the supplied plan is not directly tested by this window.

96 kinetic loss 2.48567409743, nu int Y=2.48567410777, residual +1.0338e-8 (relative 4.16e-9); energy balance accurately integrated but that is not error control for H. Full-window penalty 1.05105590 (not certified final ascent). Dense low work -.20415042, weighted ledger residual -.01163942. At factor .125 the max scaled sample residual .00116766; .25 .00440052. Dense/coarse time sampling of weighted work: W=32.26234305/32.26399593; W+C=16.10462802/16.10511607. This is a quadrature sensitivity check, not an enclosure. Original 128 evolution remains active.

## Exact diagnostic decomposition, no additional closure assumption
For the existing R3 P0 strain clipping notation, fixed threshold per block, exact test equation
 (3/8)V' + nu Z^(1/3)||grad q||2² + nu Z^(1/3) D_geo = Z^(1/3)(R_hi+R_lo)
follows by multiplication of Z'/2 by Z^(1/3), with V=Z^(4/3). Retaining all threshold jumps J as in the orchestrator and defining L=sum int Z^(1/3)R_lo, A=nu sum int Z^(1/3)||grad q||2², one gets
 W_N = H_N - nu G_N - J_N = (3/8)(V(t_N+)-V(s+)) + A_N - L_N.
All terms have units L^4 T^(-8/3) with physical R3 norms. This is an exact re-expression of the existing ledger, not a new sufficient criterion or a bound on A_N; the low signed work cannot simply be declared integrable without the existing absorption step. On a Galerkin path add C to LHS, not to the physical inequality. If residual r=lhs-rhs of numerical balance on a single block, infer A=W+C+L+r-(3/8)Delta V. This is an inferred budget, not an independent measurement.

Inferred weighted amplitude-gradient loss A on 64/1,64/.5,96/1 is 8.73014822,8.73015091,14.53155137 respectively (+66.45% on grid refinement). The 96 rise in W+C is not evidence that the measured geometric loss has disappeared: much of it is accounted for by larger inferred amplitude-gradient dissipation, plus a sign reversal of terminal clipped stock change. The 96 residual is small compared with those changes. The net positive W is consistent with the necessary P0 lower bound in sign only; no universal threshold comparison is justified.

## Operational ledger
- RECORD-BLOCK49 run 49777187164: 2/3 main jobs successful, newly completed 153350979184 artifact 16990086800 (service digest sha256:34af072cf7ca16569da8df79f6ea1952b179f38f09019c8df08ee6b3abddb715); earlier user-facing dt comparison already recorded, no duplicate numeric analysis. Base64 153350979170 artifact 16989780138. 96 job 153350979147 still in progress at check.
- CHECKPOINT37 original run 49744630872: 128 job 153241302944 still active, old 96 failed/recovered in 49753901034; original only smoke artifact 16972649403. No new 128 artifact. Previous SHELL43/INCREMENT39 IDs in residence audit unchanged; no duplicate.
- No exhaustive repo-wide Actions list available from connector; only known runs and commits queried. No new experiment/dispatch, native NHC execution, independent R3 certificate or claim of global proof. Next priority: compare actual full-block determinant ledger 96 once completed to isolate cut-dependent attenuation, then reconcile with this stock/force ledger without treating the two observables as identical. No additional branch until the spatial defect and sign reversal are understood. Global R3 OPEN.
