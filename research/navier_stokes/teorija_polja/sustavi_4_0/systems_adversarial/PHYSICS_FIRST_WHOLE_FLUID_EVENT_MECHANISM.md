# PHYSICS FIRST — whole-fluid mechanism and precursors, not a regularity argument

31.12.2026. **New priority agreed with Frane:** understand the physical mechanism, not new weighted quantities or proof attempts. Existing full histories only, no new simulation. No predetermined event order. One unforced incompressible fluid, one actual pressure, one energy.

## Universal laws, not universal chronology

Material momentum \(D_tu=-\nabla p+\nu\Delta u\); material line \(D_t l=A l,\ A=\nabla u\); volume-preserving flow \(\det D_a X=1\). With S=sym A, Ω=skew A:
\[
 D_tA=-A²-H_p+\nu\Delta A,\quad
 D_tS=-S²-\Omega²-H_p+\nu\Delta S,\quad
 D_t\omega=S\omega+\nu\Delta\omega .
\]
Full Poisson \(-\Delta p=q=\operatorname{tr}A²=|S|²-|\omega|²/2\) couples the entire current distribution. Pressure is not an externally adjustable force; globally its kinetic work vanishes, but local exchange can have either sign. Physical stress dissipation locally \(2\nu|S|²\), globally \(\nu\int|\nabla u|²\). A zero field or purely decaying shear need not visit a peak or rebound. Universal reaction types are not proof that every field visits them. Related classical gradient modelling: [Chevillard–Meneveau (2006)](https://doi.org/10.1103/PhysRevLett.97.174501); here no stochastic or restricted-Euler closure.

## Distinguish two physical responses of the same pressure

For canonical R³ p=G*q, G=1/(4π|y|), at every x let \(q_o=[q(x+y)-q(x-y)]/2,\ q_e=[q(x+y)+q(x-y)]/2\). Exact full response:
\[
 -\nabla p(x)=-\frac1{4π}\int \frac{y}{|y|³} q_o(x,y)dy,
\]
\[
 H_{p,ij}(x)=-\frac13δ_{ij} q(x)+\frac1{4π}\mathrm{PV}
 \int \frac{3y_i y_j-|y|²δ_{ij}}{|y|^5} q_e(x,y)dy .
\]
Retain local contact (trace −q). Angular mean of trace-free kernel vanishes so one can subtract q(x) near zero inside angular integral. Odd source pushes; even anisotropic source bends/deforms; both derive from the same A. In same material center parity notation \(q_o=2\mathrm{tr}(\nabla E\nabla O)\) and \(q_e=\mathrm{tr}((\nabla E)^2+(\nabla O)^2)\). A symmetric distribution can have zero pressure acceleration at center while pressure Hessian nonzero. E.g. actual periodic \(u=a(t)(\sin y,\sin x,0),\,a=Ae^{-\nu t},\,p=a²\cos x\cos y\); at origin ∇p=0, H=diag(−a²,−a²,0), A nonzero. Local quadratic gradient response is balanced; along other material points pressure acceleration can be favorable even with decreasing total energy. This is not a universal order of events. [Prior exact material-center split](MIDDLE_GENESIS_MATERIAL_CENTER_PARITY_PRESSURE_RENEWAL.md); [Constantin local pressure](https://arxiv.org/abs/1309.5789).

## What precedes a rotation/stretching change at a real particle?

For ω≠0, χ=ω/|ω|, \(\Pi_\chi=I-\chi\chi^T\). Decompose \(S\chi=\alpha\chi+b,\ \alpha=\chi^TS\chi,\ b=\Pi_\chi S\chi,\ d=\nu\Pi_\chi\Delta\omega/|\omega|\). Both longitudinal and transverse carriers evolve:
\[
 D_t\log|\omega|=\alpha+\nu[\Delta|\omega|/|\omega|-|\nabla\chi|²],\quad D_t\chi=b+d ,
\]
\[
 D_t\alpha=-\alpha²+|b|²-\chi^TH_p\chi+\nu\chi^T\Delta S\chi+2d\cdot b ,
\]
\[
 \Pi_\chi D_t b=-2\alpha b-\Pi_\chi H_p\chi+\nu\Pi_\chi\Delta S\chi+\Pi_\chi(S-\alpha I)d .
\]
From Ωχ=0 and S²χ=S(αχ+b); the latter cancels Sb in derivative. No dropping normal-component geometry when projecting. At ω=0 use original vector equations, not division. Related Euler orientation framework [Gibbon et al. (2006)](https://arxiv.org/abs/nlin/0512034).
Physical interpretation: longitudinal pressure curvature changes α; transverse curvature changes turning b; positive α tends to reduce b through −2αb, but pressure and viscous orientation terms can rebuild it. Thus the same pressure can strengthen or weaken stretching by either direct deformation or reorientation. The preceding state is spatial distribution of A and its rate of change, not pressure independently:
\[
 (D_t-\nu\Delta)q=-2\mathrm{tr}A³-2\mathrm{tr}(AH_p)-2\nu\sum_i\mathrm{tr}[(\partial_iA)^2].
\]
The trace-square diffusion term is indefinite. No preassigned nonlinear order and no local pressure model.

## Multiple precursors: real existing global turning histories

Read existing accepted periodic Galerkin turn histories from 29.12, Taylor N32 and N48, ν=.02, t≤12. Both same initial condition; not independent examples. Here \(E_Z=||\nabla u||²/2,\ Y=E_Z'=F-D\), F production, D viscous. Stored \(F'=A_d+B_f\) from full N(u) derivative; A_d is direct recipient change, B_f includes changing nonlinear feedback with full pressure (not pressure Hessian alone). The following additional reading of existing rows uses only F,D,F′,D′:
\[
 L=F/D,\quad L'=(F'D-FD')/D²,\quad Y'=F'-D'.
\]
For F,D>0, L'=0 marks equal relative rates F'/F=D'/D, whereas Y'=0 marks equal absolute rates F'=D'. Y=0 marks actual change in net growth. Physically these are distinct events, not assumed universal times. 

| Taylor signal | observed bracket N32 and N48 | meaning |
|---|---|---|
| Y: −→+ | .6975–.72 | production overtakes consumption, actual growth starts |
| L′: +→− (Y still positive) | 1.44–1.4625 | ratio production/viscosity peaks, relative advantage starts decreasing |
| Y′: +→− (Y still positive) | 1.665–1.6875 | net growth speed peaks, then slows |
| Y: +→− | 2.7225–2.745 | actual maximum |
| F′: +→− | 2.8575–2.88 | production itself finally starts falling |

At t=1.44 N48 L≈1.323768 and Y≈.022368. At t=1.665 L≈1.304474, Y≈.023900, both still positive; the first two signals precede actual peak by ≈1.27 and 1.04 time units. At left sample t=2.7225, F=.1295946723, D=.1295111631, F′=.0639653234−.0587041498=.0052611736, D′=.0425081658; Y′=−.0372469922. **Production is still increasing just before the peak**, only its rate too small relative to increasing viscous cost. At earlier decay→growth onset t=.6975 F′=.0633187,D′=.0158517,Y′=.0474670. 

Conditional signal from current row alone, not future data: if L>1,L′<0, local linear arrival estimate t+(1−L)/L′. N48 at t=1.8 gives 2.9933 (actual later found near2.73); t=2.0025 gives 2.7621; t=2.2050 gives 2.7112; t=2.6100 gives 2.7224. This is a retrospective reading of a local tangent (not preregistered or validated universal forecast). Same N32 results close to these. Y-tangent early may overestimate (t=1.8 predicts5.4021 on N48); relative ratio gives different sensitivity.

**Countercontrol shear32half:** L′ turns negative in [.899912,.908911] (L≈32.32543!), Y′ turns in [3.881043,3.889425] still Y≈.69563. At t=4 net still growing, F=.9462382,D=.2517330,Y=.6945052 and Y′≈−.02033. Thus a signal does not equal a guarantee of nearby turn. The physical mechanism may change again. This demonstrates that one number is a signal only; the causal reasons may be several: slower production, faster dissipation, redistribution of strain orientation, interband deformation, changing pressure. Aggregates alone do not identify their local causal breakdown. Next use existing full snapshots to compare whole actual pressure and geometry on either side of each event rather than invent missing data.

## Regeneration without global energy gain: archived late Taylor

Existing user archive DRNAS_kasni_visoki_pojas.zip, results/balance.csv, results/three_times.csv and dense.csv, same ν=.002 Taylor-Green periodic MAC trajectories reconstructed from t=0, full pressure projection, no newly run simulation, Δt/2 controls. Cut |k|≥16, whole t≈35.0954–38.9354.

| Grid | global ΔZ | high ΔZ | high ΔE | high C=Z_H/E_H change |
|---|---:|---:|---:|---:|
| 96 | −.0171128 | +.00122666 | +3.49742e−6 | +3.7074% |
| 128 | −.0197516 | +.000270956 | +6.37635e−7 | +3.1016% |
| 160 | −.0181912 | +.000448515 | +9.61725e−7 | +7.3191% |

High growth at t=37.0154 across grids/time controls and all nine tested cuts; early/later zero times vary, quantitative spatial REFINE. N160 high self production minus viscous consumption −.00994854 over interval while total high gain positive. 

**Mechanism distinct from direct energy input:** for actual solenoidal decomposition u=L+H with disjoint Fourier projections, low-advector/high-advected contribution to H has
\[
 T_{LH}=-\int H·(L·\nabla H)=0,\quad
 P_{LH}=-\int \partial_jH_i\,\partial_jL_k\,\partial_kH_i.
\]
Transporting H by incompressible L does no net H kinetic work, but deforms its gradients (P_LH sign can vary). On N160 Δt/2 archived integrated P_LH=+.00207867; after algebraically subtracting this contribution from measured high rate integral (not modifying/solving dynamics) remaining −.00163016. High E gain and changing centroid both contributed (C dE_H .000326365, E_H dC .000122152, sum actual ΔZ_H .000448515). No independent energy prices, just alternative readings. Selective deformation and local redistribution can produce high gradients without an increase in surrounding volume. Global declines don't mean every scale or zone separately declines.

## Research question now

Follow the causal path from actual distortion to opposing/even q distribution, pressure force and pressure curvature, local acceleration and reorientation, scale deformation, and changing viscous consumption. The arrows are coupled, not one universal chronological sequence. Distinguish **precursor** (ratio or rate change) from **cause** (actual local nonlinear redistribution). Check full saved fields where available around the observed precursors; don't interpolate absent full pressure or material trajectories. No new weights, inequalities for regularity, or unsupported claim of a universal early alarm. 

## Follow-up with archived fields

[Uzroci ranih signala](PHYSICS_FIRST_EARLY_SIGNAL_CAUSES.md) separates the four early Taylor events, compares the material contributions to production on saved Fourier states, and checks pressure, interband transfers and moving-zone returns. The early Taylor run at ν = 0.02 lacks intermediate full fields. Its local attribution remains unverified. [Reproducible checks and data](early_signal_physics/README.md)
