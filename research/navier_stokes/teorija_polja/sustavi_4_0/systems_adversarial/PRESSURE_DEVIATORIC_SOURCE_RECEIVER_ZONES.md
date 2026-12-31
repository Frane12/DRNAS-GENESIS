# Physics first — where the deviatoric pressure return goes

**Status:** exact finite-dimensional attribution of the native Poisson pressure; 12 saved fields from one optimized 3-D initial datum, no new evolution, no singularity/regularity claim. This resolves the receiver geography of the positive deviatoric pressure contraction at the sampled times, not its cumulative time integral. No ¾D₃.

## 1. Exact signed attribution with actual source and receiver zones

Let A=∇u, S=sym A, ω=curl u, q₀=tr(A²)=|S|²−|ω|²/2. For the actual stored native pressure p_K on the periodic 3-D Galerkin cube, q_K=−Δp_K. We measure the projected source q_K rather than substituting unprojected q₀ in the Hessian. The actual residual is e=q_K−P_Kq₀, retaining zero mode conventions. The native Fourier mask P_K and nonzero-frequency trace-free Hessian multiplier are

    M_ij(k)=1_{k in native K, k≠0}(k_i k_j/|k|²−δ_ij/3).
    -(H_dev)_ij=M_ij(D)q_K.
    Pdot_pressure=⟨q_K |ω|²/3⟩ + ⟨Σ ω_iω_j M_ij(D)q_K⟩.

Here angular brackets are spatial means; the second term is called W_dev. For a measurable **receiver** region R, set

    ψ_R = Σ_ij M_ij(D)(1_R ω_iω_j).

The multiplier is real, self-adjoint. For any partition of the domain into **source** zones D_j,

    W_dev(R)
      = ⟨1_R Σ_ij ω_iω_j M_ij(D)q_K⟩
      = Σ_j ⟨1_{D_j} q₀ ψ_R⟩ + ⟨e ψ_R⟩.

Each masked source is implicitly projected by M; indeed ψ_R is already band-limited. No masked source is autonomously evolved; these are linear contributions of the *one actual pressure* on the *one actual velocity field*. The signed matrix sums to the stored pressure contraction exactly in finite-grid arithmetic; constants are annihilated by M. This gives a **spatial source/receiver** split, not merely spectral shell labels and not an intervention that proves causal independence.

Use C={|ω|≥(1/2)max|ω|} on each saved grid, O=domain\C. Source rows are C∩{q₀≥0}, C∩{q₀<0}, O∩{q₀≥0}, O∩{q₀<0}, plus actual residual; receiver columns C,O. Local q₀<0 means rotation dominates strain in the Poisson source. This does **not** make its deviatoric effect sign-definite: M has an indefinite directional kernel. A projected-q sign split and a second receiver definition (top 1% by volume of |ω|²) are independently retained as controls.

Masks are defined at grids and sampled times. They are NOT tracked material volumes, nor are they individual coherent vortices or fixed radial-distance near/far shells. Mask discontinuities can generate high modes, which are kept outside the native pressure projection; the matrix is an exact sampled-grid attribution, not an exact continuous sharp-interface quadrature. At a saved state, the native full unmasked triple is alias-free (3K<N), while masks are distinguished only at grid resolution. We do not infer missing temporal data or claim that a given source zone would create the same work if the other zones were removed.

## 2. First full numerical doubling

Each row refers to its own actual stored first-record hit at t≈.01194. Contributions are in millions of native spatial-average Pdot units.

| N | C volume % | C enstrophy % | receiver C dev | receiver O dev | total dev | C,q₀<0→C | O,q₀≥0→C | O,q₀≥0→O |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 80 half | .64473 | 52.7704 | 71.8260 | −12.1435 | 59.6825 | 61.5131 | 9.9804 | −3.7499 |
| 96 | .63872 | 52.5005 | 71.7848 | −12.2351 | 59.5498 | 61.5912 | 9.8833 | −3.6541 |
| 112 | .64074 | 52.5669 | 71.6613 | −12.1542 | 59.5071 | 61.5872 | 9.8105 | −3.5650 |
| 128 | .63925 | 52.4975 | 71.6393 | −12.1606 | 59.4787 | 61.6097 | 9.7803 | −3.5329 |

N128 full source/receiver matrix at first record:

| source q₀ zone | to C | to O | signed sum |
|---|---:|---:|---:|
| C, positive | −.121233 | −.064478 | −.185711 |
| C, negative | +61.609689 | −9.230967 | +52.378722 |
| O, positive | +9.780329 | −3.532873 | +6.247455 |
| O, negative | +.370470 | +.667749 | +1.038219 |
| **all native deviatoric pressure** | **+71.639254** | **−12.160569** | **+59.478685** |

The residual separately measured before rounding is negligible. The intense core (under 0.65% of volume) receives a positive deviatoric contribution larger than the total fluid's positive dev balance; the surrounding region is a negative dev receiver. The largest contribution to core dev is from **rotation-dominant source points in the core** (86.0% of its signed net dev). Surrounding strain-dominant source points feed the core while producing opposite work in the outer receiver region. It is not correct to say that all return comes only from the surroundings.

The total core pressure contraction (trace + dev) is still negative: N128 first-record C trace −103.049518 M, C dev +71.639254 M gives C pressure −31.410264 M; O trace +12.113118 M, O dev −12.160569 M gives O pressure −.047451 M. The large positive dev response does not itself give positive overall pressure work. It cancels part of the trace response.

## 3. What changes towards the last saved warning fields?

These are *different terminal times and REFINE rows* except N80 half ends at requested t=.012, not extrapolated equal-time spatial comparisons.

| N | terminal t | C enstrophy % | C dev | O dev | total dev | C,q₀<0→C | O,q₀≥0→O |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 80 half | .012 | 52.811 | 71.8202 | −12.2679 | 59.5523 | 61.5240 | −3.8219 |
| 96 | .014264 | 52.852 | 71.6035 | −16.6366 | 54.9669 | 62.0684 | −6.5544 |
| 112 | .015406 | 51.323 | 70.2304 | −17.3455 | 52.8849 | 60.6201 | −8.0323 |
| 128 | .016201 | 47.982 | 66.7983 | −15.1291 | 51.6692 | 56.4152 | −8.9267 |

N128 terminal half-peak matrix:
| source | to C | to O |
|---|---:|---:|
| C,q₀≥0 | −.910230 | −.291234 |
| C,q₀<0 | +56.415166 | −8.025988 |
| O,q₀≥0 | +8.937848 | −8.926709 |
| O,q₀<0 | +2.355534 | +2.114815 |

Outer positive q₀ source still supplies +8.94 M to core, but its effect on the outer receiver is now −8.93 M, almost cancelling its own whole-domain supplied dev contribution. The total core pressure becomes −47.210 M and outer pressure −2.838 M. This is a more informative physical picture than saying simply that pressure amplitude falls: the actual source geometry reassigns the signed directional work.

**Threshold sensitivity:** using the fixed 1% highest-|ω| volume receiver rather than half-peak, N128 initial/record/end receiver dev C is +26.243/+67.876/+68.665 M, and O is +1.135/−8.397/−16.996 M. N128 dev declines from first doubling to the warning field even with C dev **increasing** under this definition; the outside receiver's negative work accounts for the fall. The half-peak receiver loses both its own positive work and more to outside braking. Therefore the strengthening negative outer receiver effect is robust to these two definitions, while a claim that the core itself necessarily loses dev return would depend on its definition. This also distinguishes a geometry-dependent mask change from tracking actual fluid particles.

The q_K sign attribution is numerically close (e.g. at N128 first record, C negative projected-source→C +61.609 M, outer positive projected-source→C +9.781 M, outer positive projected-source→O −3.532 M). It is separately archived; rotation/strain dominance interpretation attaches to the **local** q₀ signs, not q_K signs.

## 4. Verification and limitations

- 12 full Fourier states, four spatial resolutions incl. N80 half temporal control; no new stepping. Source field SHA256 recorded.
- max RMS difference q_K−P_Kq₀ ≈1.8595×10⁻¹⁰.
- Independent direct contraction from the actual stored p_K vs receiver adjoint total: max absolute discrepancy 2.9803×10⁻⁸ against terms 10⁷–10⁸, roundoff.
- Maximum absolute matrix closure per receiver 1.4902×10⁻⁸. Residual contribution retained, not erased.
- Both masks partition every grid cell and every sampled pressure contribution once. This attributes the same pressure term in the existing Pdot, not any extra energetic budget.
- First-record scalar and matrix patterns agree across four grids, but sharp-mask motion, high-order diagnostics, and terminal states lack certified continuum convergence. No pressure sign is universally inferred. Cumulative pressure trace/deviatoric integrals from previous replay are not converted to zone integrals using these few snapshots.
- The new mechanism to test next: continuous time-integrated signed core/outside source/receiver exchange at enough native times, with material zone labels or transport-corrected masks, and explicit pressure projection. A claim that outside braking must necessarily overwhelm the positive return cannot be derived from this snapshot test alone.

Reproduction from the workspace containing the exact prior Fourier archives:

    OPENBLAS_NUM_THREADS=1 python pressure_zone_sources/analyze.py physics_singular_stress/adversarial pressure_zone_sources/results.json n80half n96 n112 n128

The script reads only initial.f64, record_1.f64 and end.f64 plus native parameters/field manifest. No solver changes or new simulation.
