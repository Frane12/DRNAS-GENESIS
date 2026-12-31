# Physics first — adverse full 3D Navier–Stokes growth test

31 Dec 2026. A search for a demanding initial configuration, not a purported singular solution. No external forcing, adaptive amplitude intervention, spectral damping beyond the stated Galerkin truncation, or ¾D₃. All simulations are periodic, not a proof on R³.

## 1. Put the candidate singularity into the mechanism

Use Z=⟨|∇u|²⟩/2, F=⟨ω·Sω⟩, D=ν⟨|Δu|²⟩, Y=Z'=F−D, R=F/D for F,D>0. On one connected interval with both positive,

    log R(t)=log R(s)−∫_s^t (D'/D−F'/F).
    Y(t)=Y(s)−∫_s^t (D'−F').

A relative signal R'<0 is not a turn. In order for that excursion to reach R=1, the **signed cumulative loss of relative advantage** must reach log R(s), with every renewal included. A finite-time enstrophy divergence would require an unbounded positive net growth rate (and unbounded positive variation); on any final segment where Y'≤0 the enstrophy cannot diverge at finite time. This is a necessary physical distinction, not a newly proved estimate. It is not assumed that all singular candidates have a final monotone growth interval.

The supplied `DRNAS_Taylor_preokret_i_tlak (1).pdf` independently distinguishes relative and absolute rates. Its 192³ MAC replay shows a late turn with Ddot growth explaining ~98% of the earlier Ydot drop. Crucially its earlier apparent 96³ Z fall near 7.063 disappears at finer resolution; the earlier archived-row finding must therefore be labeled **96³ sampled only**, not a second continuum physical turn. The proposed p_rms'<0 and D''>0 signal at a downward Y' crossing missed three of six additional viscosity controls. Retain the strict distinction; do not make a universal necessary rule from those timings.

## 2. Most extreme previously matched trajectory

Read the actual archived primary/half/spatial native moment endpoint rows in commit `50298c52dabcd5c160df1929b29c084fcf463081`, file `EXTREME_LOCAL_MATCHED_SIGNED_08935_ACTUAL.json`; source and derived numbers in `extreme_archive.json`. Its Z convention is twice the present Z; P and D use the same physical F,D conventions. ν=1e−8; local N448 and N512 lift (not independent t=0 N512).

At .08925 → .08935:
- F/D 5,531,999.61 → 5,509,716.16.
- Y 57,726.70 → 57,886.81.
- Endpoint log slopes over this interval: F +27.69786; D +68.06020.
- Net signed loss of log relative margin .0040362 of the initial log margin 15.52606.
- k²=A/(2Z) 210.62705 → 211.57175.

The three lanes agree in these rederived endpoint quantities. These are secant/endpoint comparisons, not an instantaneous derivative at the right endpoint. The original matched gate retained a rejected earlier lane. There is no shutdown at this endpoint despite the relative margin eroding.

## 3. New adverse datum and full numerical evolution

Fixed half-enstrophy Z0=1000, ν=.01, real divergence-free zero-mean initial Fourier cube |k_i|≤4. Maximize the actual instantaneous enstrophy rate Y=F−D by projected ascent with enstrophy metric; renormalization occurs **only during initial-data design**. Four seeded starts, 120 iterations each. For convective C=(u·∇)u and L=−Δ, on the full finite Fourier subspace the derivative in direction h is

    dY[h]=⟨h, −LC−(∇u)^T Lu+(u·∇)Lu−2νL²u⟩.

Solenoidal projection and removal of the radial component in the enstrophy inner product implement the constrained ascent. All gradient directional finite-difference errors <4e−10 in the tested controls. The best searched seed 2 yields F=58036.26186537, D=295.594669897, Y=57740.66719547. This is a local optimization in the stated class, **not** a proof of a global worst case over all initial data. The wavevector covariance eigenvalues are 353.609,702.657,943.734 (all nonzero), so this is not 2D3C or a field invariant along a fixed spatial direction. Initial spectral divergence max 3.68e−16; all modes and components from the same unaltered initial.tsv.

The native solver is pocketfft, SSPRK3, Galerkin cube K=floor((N−1)/3), with full Leray pressure each stage; no other forcing. Source flow.hpp from DRNAS main checkout 933f5dd77a00935e592962993bbd3b786add044c, SHA256 7bba0982f23deaa0d7d6bcb37c1d115c6c24c8cfec7a1664074203342aa4581f; pinned pocketfft header SHA256 c24d4e4ad1bc3a4b58fe658b90f3675588d5cb73787fb728e439fa1135c1fe5d. Run.cpp loads exactly the selected Fourier coefficients; native RHS, P′, D′, D″, pressure derivative are evaluated at each accepted step. D″=2ν⟨Lf,Lf⟩+2ν⟨Lu,Lf_t⟩. The actual pressure derivative uses the time derivative of both velocity factors in the unprojected rotational term and the derivative of kinetic-pressure correction; p_rms′=⟨p,p_t⟩/∥p∥₂. The pressure derivative is checked against time secants, not claimed as a rigorously certified time integral. All spatial integrals are averages. Stop either at requested horizon or the first sampled outer enstrophy fraction >.005; the warning row is retained as **REFINE**, never a singularity.

| Lane | endpoint time | Z/Z0 | R at end | first sampled doubling? | termination |
|---|---:|---:|---:|---|---|
| 48 | .0090630 | 1.72012 | 94.29 | no | tail warning |
| 48 half | .0090601 | 1.71986 | 94.32 | no | tail warning |
| 64 | .0115691 | 1.96317 | 69.07 | no | tail warning |
| 80 | .0130538 | 2.11927 | 55.68 | yes | tail warning |
| 80 half | .0120000 | 2.00814 | 64.21 | yes | planned horizon |
| 96 | .0142637 | 2.25474 | 45.62 | yes | tail warning |

Every logged Y and Y′ positive on all six paths, including all warning rows. The relative crest is near .0005, at R≈197.86. At .012, common-value interpolation of dense native histories (not an exact same-time full-field norm comparison):

| lane | Z | Y | Y′ | p_rms′ | D″ | outer Z fraction |
|---|---:|---:|---:|---:|---:|---:|
| 80 | 2008.14078 | 103197.97 | 4.14320e6 | −61.25 | 6.18115e7 | .0030664 |
| 80 half | 2008.14038 | 103198.00 | 4.14322e6 | −61.32 | 6.18118e7 | .0030664 |
| 96 | 2008.57925 | 103496.07 | 4.29163e6 | −60.36 | 7.11509e7 | .0016429 |

The doubling brackets overlap around .01194 across N80, N80half and N96. Fine time control supports the scalar result; spatial derivative differences (D″ especially) are substantial, so no strict H² or continuum PASS. In the N96 warning row the relative margin has lost 1.46724 of 5.28757 (27.75%); Y nearly doubled anyway. Do not extrapolate a turn or singularity beyond the stop.

The user-supplied PDF's two auxiliary signs actually occur at t=.012, but Y′ remains strongly positive, hence its full rule at downward Y′ crossing is **not triggered**. This is evidence against interpreting the two signs alone as sufficient. It is not a counterexample to the PDF's correctly conditional rule.

## 4. Direct five-channel full-field test

Seventeen saved actual Fourier states across N48, N48half, N64, N80 and N96 (including duplicated initial fields, selected first-hit and warning states). Use the prior exact continuum five-channel identity at their trigonometric polynomials, with full Poisson pressure reconstructed on grid 4K+2. Compare independently to continuum tangent and actual Galerkin tangent; preserve their truncation differences. No new evolution from these saved fields. Detailed results in geometry.json and geometry_high.json.

Pressure affects both production F′ and geometry G′, with different units and no added energy balance. Both pressure contractions are **negative in every sampled adverse state**; the total geometry derivative remains positive. At the N96 first doubling snapshot:
- F′ pressure contraction −31,519,807.09.
- G′ deformation +19.7901e9, rotation −3.99924e9, pressure −10.24161e9, heterogeneity −1.11283e9, viscosity −.100421e9.
- Full instantaneous G′ +4.33598e9; native Galerkin derivative differs by −.674316e9 (not negligible, kept explicitly).
- Relative algebraic closure of continuum contraction vs independent full RHS <3.3e−15 across sampled rows. This arithmetic identity is not a continuum resolution check.

The important mechanism: even a very strong negative actual pressure response need not dominate the positive deformation renewal; growing spatial gradients and rising dissipative cost do not force a turn within the observed time. The controlling quantity is the signed cumulative deficit, not the instantaneous size or existence of a brake.

The ordinary scene-2 pilot (ν=.001) also grew from Z0=11.795 to ~28.73 at t=1.1 at N64 while Y'>0 at the endpoint; outer tails were inadequate; no strict H² match was established (N48 outer fraction .04264, N64 .01433), not used as evidence of a resolved continuation. Lower-time pilot controls in `pilot.json` retain the failure.

## 5. Reproduction

Run optimize.py from its directory (writes selected full band and optimization.json); run the C++ runner linked against the specified unchanged flow.hpp/pocketfft:

    g++ -O3 -std=c++17 -pthread -I PATH_TO_JNI -I PATH_TO_POCKETFFT run.cpp -o run
    ./run n48 initial.tsv 48 2 .01 .08
    ./run n48half initial.tsv 48 4 .01 .08
    ./run n64 initial.tsv 64 2 .01 .08
    ./run n80 initial.tsv 80 2 .01 .016
    ./run n80half initial.tsv 80 4 .01 .012
    ./run n96 initial.tsv 96 2 .01 .016
    python analyze.py
    python geometry.py . geometry.json n48 n48half n64
    python geometry.py . geometry_high.json n80 n96

Raw histories are native accepted-step CSVs, SHA256 in analysis.json. The field_manifest.json gives full Fourier field payload SHA256 and exact sample times, for reproduction rather than pretending the large binary snapshots are embedded here. No singularity observed, no global regularity claim. The severe finite test demonstrates why the precursor alone cannot distinguish sustained extreme growth from an eventual physical reversal.
