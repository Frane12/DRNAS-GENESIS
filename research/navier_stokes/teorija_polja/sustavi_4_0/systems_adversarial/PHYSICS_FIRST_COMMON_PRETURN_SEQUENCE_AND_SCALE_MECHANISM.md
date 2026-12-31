# PHYSICS FIRST — common preturn sequence and actual global scale mechanism

31.12.2026. Follow-up to [whole-fluid event map](PHYSICS_FIRST_WHOLE_FLUID_EVENT_MECHANISM.md) (main 25f222be). Frane asks if there is common physical event sequence before reversal. No new simulation, weighting/proof of regularity, or assumed universal timeline. Use existing Taylor and shear histories. The following ratios are physical rates / lengths from the original kinetic and enstrophy fields, not independent test weights.

## 1. Distinguish the driver from its observed signal

For one true unforced smooth field, \(X=\|\omega\|_2^2=\|\nabla u\|_2^2,\ Z=X/2,\ N=\|\nabla\omega\|_2^2=\|\Delta u\|_2^2\). Full production F and consumption D:
\[
 F=\int \omega^TS\omega,\quad D=\nu N,\quad Y=Z'=F-D.
\]
Define characteristic inverse-square gradient scale \(k_\omega^2=N/X\), length \(\ell_\omega=1/k_\omega=\sqrt{X/N}\), and stretching rate \(\alpha_g=F/X\). These are direct physical interpretations of the existing quantities: D/X=νk² is dissipation per unit vortical intensity, F/X is actual effective stretching per unit vortical intensity. Exact
\[
 Y=X(\alpha_g-\nu k_\omega^2),\qquad F/D=\alpha_g/(\nu k_\omega^2).
\]
Thus high absolute production by itself does not decide growth. A reversal may arise from falling α_g, increasing k², or both. This is not a single prescribed cause.

## 2. Why a rise of k² is genuinely nonlinear, not something viscosity creates by itself

Let D_t=∂t+u·∇. Full material gradient of the vorticity:
\[
 D_t\partial_j\omega=(\partial_j S)\omega+S\partial_j\omega
      -(\partial_j u_k)\partial_k\omega+\nu\Delta\partial_j\omega .
\]
Spatial integration of the square gives \(N'=2T-2\nu M,\ M=\|\Delta\omega\|_2^2\), with exact
\[
 T=\int\sum_j \partial_j\omega\cdot(\partial_jS)\omega
  +\int\sum_j \partial_j\omega\cdot S\partial_j\omega
  -\int\sum_{j,k}S_{kj}\,\partial_j\omega\cdot\partial_k\omega .
\]
First: spatial change of stretching; second: stretching of already existing vorticity gradients; third: distortion/compression of their spatial directions (antisymmetric A part cancels in symmetric contraction). All signed. Diffusion is strictly dissipative in this global gradient equation. In terms of characteristic scale, using X′=2F−2νN,
\[
 (k_\omega^2)'=\frac{2}{X}(T-k_\omega^2 F)
 -2\nu\left(\frac{M}{X}-k_\omega^4\right).
\]
The last parenthesis≥0 by integration by parts and Cauchy, \(N²≤XM\). Hence **viscosity alone cannot increase this global characteristic inverse-square scale**. In the actual nonlinear equation, rising k² means nonlinear distortion/redistribution creates finer vorticity gradients faster than differential diffusion removes them. No claim that every individual eddy shrinks.

Separately production derivative, using Ωω=0 and the full gradient and vorticity equations:
\[
 F'=\int |S\omega|²-\int\omega^T H_p\omega
 +\nu\int[2\Delta\omega\cdot S\omega+\omega^T(\Delta S)\omega].
\]
H_p is the true full pressure Hessian. Viscous contributions to F′ are not fixed sign. Full D′=νN′ has no direct pressure acceleration term (curl removes it) but pressure changes S and its spatial gradients through their full evolution. Thus there are multiple actual physical pathways behind a signal in F/D or Y′. Given all simultaneous fields, these identities tell which signed terms act. Without full snapshots, cannot attribute a measured event to a specific local H_p term. 

## 3. Exact conditional ordering of the observable events

Consider a complete positive-growth excursion \((a,b)\) with Y>0 inside, Y(a)=Y(b)=0 and D>0. Let \(L=F/D>1\) and exact \(Y=D(L-1)\).

- At a crest of L, L′=0 so \(Y'=D'(L-1)\). If D′>0, absolute growth is still speeding up.
- At a crest of Y, Y′=0 so \(L'=-(L-1)D'/D\). If D′>0, relative production advantage is already decreasing.
- At the final simple Y=0, L=1 and \(Y'=DL'\). F and D equal; if Y′<0, L crossing is downward. No need for F′ to be negative.

**Common sequence for the physical regime D′>0 throughout the excursion:** ratio maximum → rate-of-growth maximum → amplitude maximum. Precise global-crest argument: take last t_L maximizing L; for t<t_L, D(t)<D(t_L) and L(t)≤L(t_L), so Y(t)<Y(t_L). Y′(t_L)>0, hence a global Y maximum occurs later, before b. Multiple local crests possible; not a fixed sequence of all local events. If D′<0 throughout, the order of the first two global maxima is reversed (symmetric argument). If D′ changes sign or crests degenerate, no general fixed order. This conditional physical event identity is NOT a regularity statement or universal forecast. There is no guaranteed fixed lead time, and no amplitude threshold valid for all fields.

Classification by physical mechanism (not imposed labels): (i) increasing viscous cost because deformation creates finer-scale gradients; (ii) weakening effective stretching even if viscous cost drops, e.g. orientation/pressure changes; (iii) mixed/oscillatory changes. Need check actual component histories before classifying. 

## 4. Existing actual Taylor run: compression/scale-led global preturn

Same stored N32/N48 periodic Taylor, ν=.02, old turn.csv global enstrophy channel id16 (values and exact derivatives in previous physical map). D′ sign brackets show positive increase from t≈.17 to t≈4.08, on sampled nodes including whole positive-growth excursion .72→2.73. Thus consistent with regime above. Not a proof of continuous sign between nodes.

At initial t=0, X=.75, D=.045, k²=3, characteristic length .577350. N48 at t=2.7225 just left of crest X≈.7834024, D=.1295111631, F=.1295946723, F′=.0052611736, D′=.0425081658:
- X has risen ~4.45%; viscous consumption per time increases 2.878×.
- k²≈8.26594, length≈.347819 (−39.76%). This is an effective global scale not a measured smallest eddy diameter.
- α_g≈.1654254 and νk²≈.1653188, still very slightly growing.
- \((\log|\alpha_g|)'=F'/F−2Y/X≈.04038\), \((\log k²)'=D'/D−2Y/X≈.32801\), roughly 8.1× larger. Both effective rates still increase. The geometric sharpening rate outruns stretching. Since viscosity by itself reduces k², nonlinear geometry/redistribution must produce this observed sharpening. At t=1.665 (sample before Y′ crest), F′/F≈.44324, D′/D≈.56928; relative consumption already growing faster.

So a concrete global mechanism in this path is **the nonlinear flow continuing to create finer gradients while consumption overtakes even still growing production**. This supports the actual ordering t≈1.45 ratio crest, 1.68 Y crest, 2.73 amplitude crest, 2.87 production crest. It does NOT identify which T term/Hessian distribution is responsible in every region. Full saved field analysis must resolve those actual signed pieces; no independent new experiment performed here. 

The other known shear path has ratio crest much earlier (.90), Y′ crest ~3.885, still growing at final t4; a single early signal is not sufficient. Different histories can share a causal signature without the same event time. Change tactics if the common regime does not cover other events: classify by actual D evolution and signed physical mechanisms rather than force one universal sequence.

## Physical question to carry forward

On the available full fields correlate the **actual** signed three terms of T and the longitudinal/transverse pressure curvature with the already recorded ratio and rate precursors. Distinguish scale formation, energy relocation and weakening alignment. No new weighting, no new regularity argument, no false assertion that every fluid must turn. 
