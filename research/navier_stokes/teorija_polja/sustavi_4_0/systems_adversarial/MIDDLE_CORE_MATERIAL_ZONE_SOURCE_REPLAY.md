# DRNAS — prostorne zone: materijalna preraspodjela i puni potpisani izvor
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Frane's physical hypothesis: late renewal may arise in other spatial zones, not merely in the same old deformed structure. Tested on the pre-existing Taylor–Green late high-band refeed, not on newly selected favorable input. This adds an exact physical-space source decomposition to the SAME [MID-RENEWAL](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md) and [MID-TIME-IBP](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md) target. No new reserve. Protected ¾D₃ untouched.

## 1. Exact full-field identity on a material partition
For a smooth unforced R³ NS field let v=P_H ω with a fixed Fourier projection P_H. The actual high-band equation is
    (∂_t+u·∇−νΔ)v = P_H((ω·∇)u) − [P_H,u·∇]ω.
For a smooth material marker χ with 0≤χ≤1 and (∂_t+u·∇)χ=0, exact testing with χv gives
    d/dt ∫ χ |v|²/2
       = ∫ χ v·[P_H((ω·∇)u)−[P_H,u·∇]ω]
         −ν∫χ|∇v|² + ν∫(Δχ)|v|²/2.                 (1)
The complementary marker 1−χ has the opposite interface term. Their sum recovers the full signed band balance. No separate local pressure-free velocity equation has been assumed: curl eliminates pressure directly from vorticity, while the actual u and stretching/commutator come from the full pressure evolution. The same derivation works for all-space decaying fields with justified integrations by parts or on the torus. This distinguishes material growth from an Eulerian patch merely being crossed by the old vortex.

A more direct exact link to the current signed fresh middle ledger is as follows. At a fixed endpoint t preserve the actual mid donor/receiver masks, full n and previously retained negative D_0. The bounded real symmetric bilinear B_t and real linear ell_t of MID-LEVERAGE have L² Riesz representatives A_t and b_t on their present band-limited solenoidal donor space, with B_t(f,f)=〈A_t f,f〉 and ell_t(f)=〈b_t,f〉. Define the actual historical adjoint test
    ψ(t,v)=Π e^{ν(t−v)Δ} P_mid(t)(A_t f(t)+b_t),   s(t)≤v≤t.
Since f(t)=∫_s^t P_mid e^{ν(t−v)Δ}F(v)dv and F=−Π div(u⊗u), we have exactly
    R_fresh(t)+D_0(t)
       = ∫_s^t 〈F(v),ψ(t,v)〉 dv
       = ∫_s^t∫ (u⊗u)(v,x):∇ψ(t,v,x) dx dv.        (2)
The representative A_t includes the true original selected pressure quadratic and strain terms; no pressure replacement. Since div ψ=0, the isotropic part of the tensor is invisible in (2). For any actual partition χ(v,x), 1−χ(v,x), in particular the same advected material labels, split the **physical stress** in (2) before the divergence. The two signed historical contributions sum exactly. Equivalently F_A=−Π div(χ u⊗u), F_B=−Π div((1−χ)u⊗u), including both interface derivatives if opened out; f_A+f_B=f, B_t contains AA, AB, BA, BB. Do not isolate either zone as an autonomous fluid. No new dissipation, negative D_0 remains a single whole-field term. This is the intended next analytic/causal audit of the actual R_fresh (and the same formula can be applied to the full evolved-source kernel from MID-TIME-IBP). The numerical test below measures the simpler actual high-band receiver and spatial stress ledger, NOT yet the full R_fresh adjoint (2).

## 2. Actual matched replay, same data and pressure
Input archive: DRNAS_kasni_visoki_pojas.zip, SHA-256 47c06230cad7415051aa03497a2a2847349b9e1c3bbf9142fa4550d4a5b02fb6. Its native Taylor–Green u=(sin x cos y cos z,−cos x sin y cos z,0), ν=.002, periodic [0,2π)³, octant symmetry, centered MAC transport, SSPRK3 with discrete DCT pressure projection at each stage. The previous archive already reported late high-band global growth on 96³,128³,160³ with a REFINE_REQUIRED continuum gate. We resumed each archived FP64 checkpoint at original index 1024 (t=35.09538550185524), with its actual original dt/2 time schedule to index 1088 (t=38.935385501855386). Source code tg.cpp, resume.inc, times.txt and the nine checkpoint velocity binaries verified against archived SHA-256 prior to replay. Instrumented dense.inc only adds same-state dumps of u at every substep and full native RHS g at 1024,1056,1088; original byte comparison of u at all three checkpoints retained. All three native replays exit 0 and match saved endpoint bytes. No physical change to solver, no fitted phase, no change to ν. Gradients below use native MAC symbol k_d=(2/dx) sin(k dx/2) with positive-face phase alignment. The cut is physical Fourier |k|≥16, as in the older Taylor archive (not interchangeable with a cutoff applied to k_d). The reconstructed full Z matches native energy-Laplacian value to roundoff on these symmetry fields.

## 3. Material marker controls and explicit failure retained
At t=35.095 choose strongest 10%,20%,30% of cells by high-band e_H=|ω_H|²/2 (primary report: 20%). This is a fixed retrospective diagnostic on the pre-existing interval, not a blind prediction. On the symmetric octant of the same native field evolve the marker χ with conservative scalar transport using actual positive-face MAC velocity at each saved half-step. No-force label is not coupled back into u. SSPRK2 in time with endpoint velocities, both upwind and minmod reconstructions; no-flux across true symmetry walls; labels stay in [0,1] and their mass is conserved to ≤2.78e−17. Maximum summed velocity CFL bound is .300, .379, .452 for N96,128,160. This is a conservative numerical approximation of material identity, not exact sharp parcel tracking: numerical diffusion of labels, no continuum tracer proof. The first independent coarse 40³ marker-particle experiment used trilinear velocity and cubic scalar e_H interpolation; it produced nonpositive interpolated e_H and bad global quadrature (even a wrong total end-change sign on N128). It is explicitly retained as FAIL, not used as evidence. The corrected conservative label method partitions the actual grid e_H exactly at every endpoint; upwind/minmod agreement is an independent label-discretization sensitivity control, not a spatial convergence certificate for the NS solution.

## 4. Primary result at cut 16, original strongest 20% zone
All amounts use spatial mean Z_H=〈|ω_H|²〉/2, in the same fixed domain and time window. A is the initial zone followed by material marker, B=1−χ. Δ denotes t=38.935 minus t=35.095. Minmod, every actual half-step:

| N | ΔZ (full) | ΔZ_H,A | ΔZ_H,B | ΔZ_H,total | overlap with new top 20% at end |
|---:|---:|---:|---:|---:|---:|
|96|−0.0171127738|+0.00014505863|+0.00108159999|+0.00122665861|0.41570443|
|128|−0.0197516173|−0.00022923278|+0.00050018835|+0.00027095557|0.43544403|
|160|−0.0181911604|−0.00003388077|+0.00048239613|+0.00044851536|0.44437172|

The old region initially contains 71.53%,68.58%,68.19% of Z_H, despite only 20% volume. B, the other material zones, accounts for ~88% of the net high gain on 96; on 128 and 160 it generates more than the total gain while A loses. This is not explained by a translating old structure because the labels advect. On the final endpoint the material-rate diagnostic of A is negative and B positive on all three grids: N96 (−2.23565e−5,+1.55287e−4), N128 (−3.82158e−5,+1.29573e−4), N160 (−2.60464e−5,+3.60533e−5). The label flux term is included: d/dt〈χe_H〉=〈χ e_H′〉+〈χ′ e_H〉, χ′ from the same conservative numerical transport. On 96 old integrated Δ can still be positive; do NOT claim universally negative old mass. Upwind agrees with the signs for the primary 20% zone at all three N; e.g. N160 ΔA=−4.63091e−5, ΔB=+4.94824e−4. Cuts 12,20,24 on N96/128 also have positive complementary-zone endpoint change for the top20% test, although cut12 total on N128 is negative. The 10%,30% sensitivity and failed coarse parcel controls are retained in the data. None of these grids meets a newly certified continuum H² gate; the magnitudes are not converged. These are dependent resolutions of one Taylor history, not three independent configurations.

## 5. Native signed stress source and explicit pressure allocation
Independently of (1)'s continuous notation, compute the actual native high-band global enstrophy work from the discrete MAC test w=L_h u_H (divergence-free). Actual centered convection in code is
    N_l(i)=−Σ_r [T_lr(i)−T_lr(i−e_r)]/(4 dx),
    T_lr(i)=(u_l(i)+u_l(i+e_r))(u_r(i)+u_r(i+e_l)).
Discrete summation by parts gives
    〈w,N〉=〈Σ_lr [w_l(i+e_r)−w_l(i)]T_lr(i)/(4 dx)〉.
Allocate each stress contraction to actual flux location, with χ averaged over four neighboring centers for l≠r, and χ(i+e_l) for l=r. This yields a fixed conservative cell-centered signed source p_H, with sum equal to the true high-band nonlinear work. Allocate D_H=ν〈|w|²〉 and the **actual pressure gradient work** 〈w,−∇_h p〉 to nearest two surrounding centers consistently. This partitions global work exactly under χ and 1−χ; it is one specified flux-location convention, NOT a unique local vorticity diagnostic or a claim that local pressure is zero. Pressure total cancels because the global high test is solenoidal, not because pressure disappears physically. At endpoints, direct true full RHS Y_H=〈w,g〉 matches P_H−D_H+W_p to ≤3.66e−18 over all tested primary runs (individual pressure total ≤2.19e−17). Material-rate sum agrees to roundoff. No double-counting between the material balance and this alternative spatial allocation.

For the other 80% region (B), signed *nonlinear stress work* at the three checkpoints t≈35.095,37.015,38.935 is:
|N|P_H,B at start|middle|end|
|---:|---:|---:|---:|
|96|+0.0000927088|+0.0012228833|+0.0023195931|
|128|−0.0003448536|+0.0006224278|+0.0017738567|
|160|−0.0005743267|+0.0008663093|+0.0010311571|

This traces an actual change in the contribution of the surrounding material region to the high receiver. On N160 the old region still supplies a larger positive gross stress contraction at the end; do not conclude exclusive B causation. Local pressure allocation on A at end is +2.18659e−4, +3.62650e−4, +1.89238e−4 respectively; on B it is exactly opposite up to rounding. These signed pressure terms demonstrate why one cannot calculate each zone in isolation. Material Δ, local stress work, dissipation and pressure are distinct diagnostics and must not be added as separate budgets. This is a genuine numerical witness of redistribution, consistent with Frane's hypothesis, not a universal proof of nonlinear self-braking or singularity exclusion.

## 6. Reproduction and sole next target
Code and combined results (including negative controls/hashes): [spatial_zone_replay](spatial_zone_replay/zone_results.json). In a fresh copy of the input archive:
    sha256sum -c SHA256SUMS
    cp <this folder>/spatial_zone_replay/dense.inc ./dense.inc
    mkdir -p parcel
    g++ -O3 -march=native -std=c++17 -DDENSE tg.cpp -l:libfftw3.so.3 -o dense
    for N in 96 128 160; do ./dense "$N" 2 38.93 < times.txt > replay"$N".csv; done
    cp <this folder>/spatial_zone_replay/{source_zones.py,advected_zones.py,analyze_zones.py} .
    for N in 96 128 160; do python source_zones.py "$N" 1 minmod; done
    python source_zones.py 160 1 upwind
    for N in 96 128; do python advected_zones.py "$N" 1 minmod; python advected_zones.py "$N" 1 upwind; python analyze_zones.py "$N" 1 40; done
Requires NumPy, SciPy, g++ and FFTW3 library. The capture replacement is deliberately altered vs archive checksum; verify the original archive before replacement. Raw outputs retained in combined summary; no reconstructed extra simulation success implied.

Next: use the **exact adjoint spatial-stress split (2)** along accepted same-history fields to evaluate the historical A/B source contribution to the signed R_fresh (or delay-weighted R_H) with all pressure/commutator/negative terms. Use distinct real zones and label convergence, not separate NS solutions for each or a new energetic reserve. The required mathematical upper bound on the cumulative signed work remains OPEN. This numerical result supplies a concrete physical hypothesis to test, not the upper bound. ¾D₃ netaknuto.
