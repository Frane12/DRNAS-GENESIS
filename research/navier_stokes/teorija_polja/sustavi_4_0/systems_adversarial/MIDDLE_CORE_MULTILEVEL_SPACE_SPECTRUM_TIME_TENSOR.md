# DRNAS — višerazinska fizikalna matrica: prostor, spektar, vrijeme
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Frane's hypothesis that a favorable dynamic channel involves several physical levels is now represented by a single signed tensor, not separate budgets. The actual late TG replay identifies the middle–middle donor pair as the dominant source of the old→surrounding high-gradient channel. All receiver cross terms and actual pressure retained. Protected ¾D₃ untouched.

## 1. Exact full-field tensor on an arbitrary fixed partition (R³)
Let u=Σ_p u_p via disjoint Fourier projections P_p, with all bands included. For clarity write finite partitions first (countable limits on smooth finite prefixes where sums converge). The two velocity donors are ORDERED, with p the advector and q the transported:
    N_pq=−(u_p·∇)u_q,       F_pq=Π N_pq=N_pq−∇p_pq,
    Δp_pq=div N_pq,        Σ_pq F_pq=F.
The pressure decomposition is linear for these actual bilinear sources. It is not a family of autonomously evolved donor velocities. For actual material source region j with χ_j≥0, Σχ_j=1, use the direct source allocation
    F_(j;p,q)=Π(χ_j F_pq),        Σ_j,p,q F_(j;p,q)=F.
All source and pressure interface derivatives are retained by the exact projection; do not identify this with divergence of a masked stress without the interface correction already derived in MID-ZONES-ADJOINT.

For actual receiver region i, and test/response bands r,s, define
    C^E_(i,j;r,s;p,q)=∫χ_i u_r·P_s F_(j;p,q),
    C^Z_(i,j;r,s;p,q)=∫χ_i ∇u_r:∇P_s F_(j;p,q).     (1)
Pressure part is defined using −∇p_pq inside χ_j and the same projection. It is not dropped locally. Keeping BOTH receiver indices r,s matters: in a spatial zone the cross products between different spectral receivers generally do not cancel. Define the actual local quadratic storage by E_i=Σ_rs ∫χ_i u_r·u_s/2 and Z_i^grad=Σ_rs ∫χ_i ∇u_r:∇u_s/2. Only the complete sums give the physical local storage; local curl-density enstrophy differs by spatial interface terms. It agrees globally.

On the same full solution, the exact local derivatives are
    E_i′ = Σ_j,r,s,p,q C^E
           −ν Σ_rs∫χ_i u_r·L u_s + 1/2 Σ_rs∫χ_i′ u_r·u_s,
    (Z_i^grad)′ = Σ_j,r,s,p,q C^Z
           −ν Σ_rs∫χ_i ∇u_r:∇L u_s + 1/2 Σ_rs∫χ_i′ ∇u_r:∇u_s,
where L=−Δ and χ_i′=−u·∇χ_i for material markers. Do not assign new sign to local viscous terms or delete cross terms. When summed over all i, χ_i′ cancels and Fourier orthogonality removes r≠s. The full global Σ C^E=0, Σ C^Z is the exact nonlinear enstrophy production. All kinetic/gradient identities here are alternative contractions of one equation, not separate energy supplies.

## 2. Structural conservation constraints of the tensor, not a local assumed sign
For a fixed advecting donor p, sum (1)'s kinetic term over source region j and output s to obtain the actual intake 〈χ_i u_r,F_pq〉. Pair with 〈χ_i u_q,F_pr〉. Integration by parts with div u_p=div u_r=div u_q=0 gives the EXACT interface identity
    〈χ_i u_r,F_pq〉 + 〈χ_i u_q,F_pr〉
       = ∫∇χ_i·[u_p(u_r·u_q)+p_pq u_r+p_pr u_q].     (2)
No claim of local antisymmetry; the pressure and advective interfaces must remain. Sum the actual complete partition and obtain global kinetic antisymmetry under r↔q at fixed p. This gives many exact algebraic constraints without assigning forbidden global signs to individual entries.

Similarly the two gradient pairings give, with derivative index l,
    〈χ_i∇u_r,∇F_pq〉+〈χ_i∇u_q,∇F_pr〉
      = ∫(u_p·∇χ_i)(∇u_r:∇u_q)
        − Σ_l∫χ_i [(∂_l u_p·∇)u_q·∂_l u_r
                        +(∂_l u_p·∇)u_r·∂_l u_q]
        + Σ_l∫∇χ_i·[(∂_l p_pq)∂_l u_r+(∂_l p_pr)∂_l u_q].   (3)
The last term follows from integration by parts of the pressure gradient with div(∂_l u_r)=0. Global sum cancels the real interfaces but retains the actual deformation of the advector, so the enstrophy tensor need NOT be antisymmetric. This is the precise difference between ordinary kinetic transfer and gradient-scale production. It explains how two opposed spatial channels can both contribute positively to high-band enstrophy with declining total E. The full pressure nonlocally influences the state, even in a global contraction where the direct pressure gradient integrates to zero.

For time memory the same sum is causal: at each current endpoint f=Σ_{j,p,q}∫_s^t e^(ν(t−v)Δ)P_mid(t)F_(j;p,q)(v)dv. The previously derived R_fresh adjoint contraction can be split by this very source tensor, and by the actual receiver terms of its B_t/ell_t, keeping all cross pairs in their common signed expression. The heat response of one cell of this tensor is not another reserve. No conclusion that the sum of absolute cell work is uniformly finite.

## 3. Native discrete realization, exact contraction and full pressure
On the same previously matched periodic TG ν=.002 path (archive SHA-256 47c06230cad7415051aa03497a2a2847349b9e1c3bbf9142fa4550d4a5b02fb6), use actual 96³,128³,160³ half-step stages and the same original top20% transported material region A, complement B. No new input or physical change. Three archived byte-matched knots at t=35.0953855,37.0153855,38.9353855 for all grids plus 17 N128 samples at spacing .24 over the same window. Bands L=[0,4), M=[4,16), H=[16,∞) in physical |k|, as in previous diagnostics. These are one selected finite flow history, not universal cutoff rules or independent data. The term middle here is the fixed illustrative band M, not identical to the adaptive analytic MID-RENEWAL masks; the observed M-M mechanism is a concrete analogy and target for those actual adaptive masks.

For each actual native face velocity, split via matched DST-I/DCT-II spectral basis, then evaluate all nine ORDERED native donor-pair fluxes with the exact native centered MAC operator and boundary symmetry. Apply the true native discrete Leray projection to each full raw pair (pressure force = projected pair minus raw pair). Sum recovers actual N−∇p from stored physical pressure, or independently saved full RHS at knots, not a fitted pressure. Use the actual face material marker to split projected sources. To evaluate the entire receiver tensor efficiently, use the exact discrete adjoint tests:
    W^Z_(i,r,s)=Π_h P_s L_(χ_i) u_r,
    W^E_(i,r,s)=Π_h P_s(χ_i^face u_r).
Here L_(χ_i) is the conservative gradient-location weighted Laplacian: 〈L_χU,V〉=〈χ d_h(U,V)〉 with native nearest-neighbor products allocated to their adjacent cell centers (including actual wall normal-face flux). This is the same local gradient allocation as MID-CHANNELS, exact global summation by parts. The spatial contraction is 〈W,χ_j^face F_pq〉, avoiding any artificial frequency-mode pressure removal. Complementary receiver test equals global diagonal test minus known A test. Full storage, viscous and marker contributions retained for both r,s from the same weighted operator. All 2*2*3*3*3*3=324 entries per quantity per sample, plus the same pressure tensor.

Closure over all sampled data:
- actual projected combined force relative mismatch ≤1.151e−12;
- full nonlinear kinetic sum |Σ C^E|≤2.934e−16; full global kinetic antisymmetry (2) ≤7.304e−16;
- full Z-source and full Z-rate closure ≤2.776e−17; full E-rate ≤5.43e−19;
- global receiver off-diagonal cancellation Z ≤1.085e−19; previous independent high channel matrix reproduced ≤4.738e−17; previous pressure part ≤2.473e−16.
These checks are exact native arithmetic up to roundoff and stored stage residual, not continuum spatial convergence; original history remains REFINE_REQUIRED. No new NS continuum PASS.

## 4. Actual middle–middle channel revealed by joint tensor
For the old region A source into surrounding B's actual high receiver H (r=s=H), take ONE cell p=q=M (both velocity donors in 4≤|k|<16) and compare with its complete nine-pair sum:
|N|time|C^Z_(B,A;H,H;M,M)|complete A→B high channel|signed ratio|
|---:|---:|---:|---:|---:|
|96|35.095|0.000227338|0.000256555|88.61%|
|96|37.015|0.000823440|0.000909459|90.54%|
|96|38.935|0.001107274|0.001183116|93.59%|
|128|35.095|0.000118146|0.000088574|133.39%|
|128|37.015|0.000459947|0.000480503|95.72%|
|128|38.935|0.000679515|0.000751469|90.42%|
|160|35.095|0.000028941|0.000021240|136.26%|
|160|37.015|0.000417141|0.000508530|82.03%|
|160|38.935|0.000638525|0.000718855|88.83%|

A ratio above 100% is legitimate for signed work: other actual pairs oppose this input. Do not interpret it as a probability or claim every other pair is negative. At 160 initial the largest absolute pair is instead M advecting H, negative; at both later knots M-M is largest. The N128 dense 17-sample test has M-M positive and largest absolute ordered pair at **17/17**, increasing from 0.000118146 to 0.000679515 on the sampled sequence. Its trapezoidal integral .00174443 vs complete .00184724 gives 94.43% signed share on that time grid, not a certified continuum quadrature. Its pressure piece changes sign (negative initially, positive later), and at N160 final the M-M pressure piece is negative; at N96 final also negative. Therefore the dominant M-M cross-zone input is not a pressure sign theorem. Low–low alone is not sufficient and purely high self-source misses the actual intermediate source chain.

The previously analytically narrowed adaptive middle sector should now be examined for the physical persistence of exactly this kind of space/spectrum/timing feedback; no claim that fixed M is the analytic window at all records.

## 5. The local receiver cross terms are not optional
On the B material zone, sum all nonlinear source regions and pairs with r≠s. It is negative on all 9 primary knots, e.g. N160 final −0.000997742; on N128 dense all 17 samples negative, approx −0.001035→−0.001116. They cancel only in the global spatial sum, not within the region. This is not a separate dissipative reserve, and the negative local cross alone cannot prove self-braking. It is part of the shared physical ledger. Omitting these terms while speaking about a local region would give the wrong local nonlinear gradient work. Example N128 final total B gradient source 0.00518560; local off-diagonal correction −0.00111560 is substantial despite high diagonal channel positive. Full energy and gradient work, along with marker and viscosity, in archived arrays.

## 6. Reproduction and sole next target
Use actual replay stages from MID-ZONES-ADJOINT and previous zone_channels.py diagnostics. Copy [zone_multilevel.py](spatial_zone_replay/zone_multilevel.py) and [zone_multilevel_dense.py](spatial_zone_replay/zone_multilevel_dense.py) into the same validated archive workdir; run
    for N in 96 128 160; do
      OPENBLAS_NUM_THREADS=1 python zone_multilevel.py "$N" minmod 64
    done
    OPENBLAS_NUM_THREADS=1 python zone_multilevel_dense.py 128 minmod 8
[Summary and SHA manifest](spatial_zone_replay/multilevel_summary.json); full primary tensors [96](spatial_zone_replay/multilevel_96_minmod.json), [128](spatial_zone_replay/multilevel_128_minmod.json), [160](spatial_zone_replay/multilevel_160_minmod.json), dense N128 split into [1](spatial_zone_replay/multilevel_128_dense_part_1.json), [2](spatial_zone_replay/multilevel_128_dense_part_2.json), [3](spatial_zone_replay/multilevel_128_dense_part_3.json), [4](spatial_zone_replay/multilevel_128_dense_part_4.json), [5](spatial_zone_replay/multilevel_128_dense_part_5.json) in chronological order. Layout indices explicitly saved; no omitted cross cells.

**OPEN:** the cumulative actual shared signed logarithmic upper bound on the adaptive middle renewal. The joint tensor includes pressure, receiver cross, geometry and time; it does not yield a uniform rate of decay of the actual M-M/high channel. Next work should use the exact all-history adjoint and the actual channel variation, including source/receiver interaction, not integrate each positive entry independently. No proof promotion or new reserve. ¾D₃ netaknuto.
