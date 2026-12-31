# DRNAS — primopredaje zona: potpuni relativni saldo i stvarna kronologija
31.12.2026. **GLOBAL REGULARITY — OPEN; NUMERICAL_ONLY / REFINE_REQUIRED.** Frane's request: analyze actual zone handoffs. We separate ordinary kinetic flux, both signed high-gradient source channels, actual local growth and the relative storage handoff. The last of these has a new count-independent exact signed analytical ledger. The N128 handoff is already underway before the cross channels favor the surrounding zone; both channels stay positive. All actual pressure, viscosity and transported-marker terms kept. ¾D₃ untouched.

## 1. One physical fluid, four distinct meanings of handoff
Take the already used actual high receiver u_H=P_Hu (the fixed |k|≥16 example), and its local gradient storage Z_i=(1/2)∫χ_i|∇u_H|², with same-history labels χ_i≥0, Σχ_i=1. Here Z_H=ΣZ_i is globally the high enstrophy, but the LOCAL gradient allocation is not the local curl-density allocation (the difference is spatial-interface terms). Write Y_i=Z_i′, Y_H=ΣY_i, and the actual source channel C_(i←j)=∫χ_i∇u_H:∇P_HΠ(χ_j F), as in MID-CHANNELS. On the same field:
    Y_i=Σ_j C_(i←j)+V_i+L_i,
    V_i=ν∫χ_i∇u_H:∇Δu_H,
    L_i=(1/2)∫χ_i′|∇u_H|².
Pressure is included in F and the projection; the separately allocated direct pressure contribution sums to zero over source labels for each receiver. It is not a new net gradient production term. Pressure also shapes the actual field, and ordinary kinetic pressure flux is a different observable.

For two regions A (old high marker), B (surroundings), on Z_H>0 put b=Z_B/Z_H, a=1−b. Exact share derivative:
    b′ = (a Y_B−b Y_A)/Z_H
       = R_cross+R_self+R_visc+R_label,                    (1)
    R_cross=(a C_(B←A)−b C_(A←B))/Z_H,
    R_self=(a C_(B←B)−b C_(A←A))/Z_H,
    R_visc=(a V_B−b V_A)/Z_H,
    R_label=−L_A/Z_H, since L_B=−L_A.
This is the actual relative storage shift, not simply the difference of the two raw channel values. Both channels can be positive simultaneously; neither is an antisymmetric ordinary-energy transfer. The relative shift b′>0 can occur even if B's own absolute storage is decreasing, when A decreases proportionally faster. The label term follows the chosen moving material marker; it is NOT an independent energy source or by itself an assertion of physical flux across a material surface. When using adaptive masks, all their true moving-cut derivatives must be included in Y_i; no new fixed cut imposed on the general proof.

## 2. Numerical audit: same saved TG trajectory, no new run
Read the actual native MAC 96³,128³,160³ half-step replay channel matrices and the finer N128 upwind marker replay, t=35.0953855→38.9353855, ν=.002, same archive SHA 47c06230cad7415051aa03497a2a2847349b9e1c3bbf9142fa4550d4a5b02fb6. These represent the same original top-20% high-vorticity marker and complementary region, transported by the stored native velocity. The local high gradient storage is the channel diagnostic, not another local vorticity-weighted diagnostic from MID-ZONES. Reuse 65 samples each minmod, 129 upwind. No continuum spatial convergence promotion; different resolutions have different trajectories and marker discretization. Pointwise (1) closure max 1.25e−16.

### Whole time-window signed relative handoff ledger
Trapezoid sampled integrals, dimensionless share units:
|mesh/label|b start→end|cross|self|viscous differential|marker|net integrated b′|
|---|---:|---:|---:|---:|---:|---:|
|96 minmod|0.381350→0.526562|+0.454717|−0.740715|+0.247659|+0.183571|+0.145232|
|128 minmod|0.406191→0.520665|+0.247481|−0.610183|+0.277666|+0.199544|+0.114508|
|128 upwind|0.406191→0.522563|+0.235037|−0.586172|+0.265073|+0.202437|+0.116374|
|160 minmod|0.409422→0.487166|+0.186695|−0.470697|+0.241744|+0.120018|+0.077760|

The observed endpoint share increases are respectively .14521184, .11447382, .11637156, .07774375. Trapezoid net minus endpoint residual absolute 2.02e−5, 3.45e−5, 2.86e−6, 1.59e−5, respectively. This is a sample-level quadrature check, not a certified continuum integral. The N128 marker schemes are not simply time-refinement controls of the same marker scheme.

**Robust qualitative signs:** all 324 sampled states (65+65+129+65):
- actual b′ >0;
- relative self-source subtotal R_self <0 (self-source advantage still with A);
- relative viscous differential R_visc >0 (ordinary viscosity favors B's share, not creates high enstrophy);
- moving label term R_label>0;
- both raw high cross channels >0, while ordinary kinetic pressure_B <0.
Thus B can take a larger share while giving away kinetic pressure work, and while its own absolute growth is temporarily negative. The self-source term opposes this handoff throughout. The share handoff is a coordinated balance, not a sign switch of pressure or a disappearance of A.

Quantitative convergence not certified: B crosses half of total high gradient storage in the sampled intervals [38.0954,38.1554] N96, [38.3954,38.4554] N128 minmod, [38.2754,38.3054] N128 upwind; **N160 never reaches half on this window** (0.487166 at end). Do not claim a universal 50% takeover.

### Actual chronology of channel advantage: not the first cause
The sign of R_cross changes from favoring A to favoring B at sampled brackets:
|mesh/label|relative cross R_cross −→+|raw C_(B←A)−C_(A←B) −→+|actual B absolute revival|global Y_H revival|
|---|---|---|---|---|
|96 minmod|positive throughout|35.0954–35.1554|positive throughout|positive throughout|
|128 minmod|35.2754–35.3354|35.4554–35.5154|35.7554–35.8154|36.0554–36.1154|
|128 upwind|35.2754–35.3054|35.4554–35.4854|35.5454–35.5754|36.0854–36.1154|
|160 minmod|35.5154–35.5754|35.7554–35.8154|positive throughout|35.3954–35.4554|

The share b was already increasing at the earliest knot, including when relative cross work was negative. At N128 the relative cross advantage precedes the sampled revival of B; at N160 global revival precedes relative cross advantage. Thus neither relative cross sign nor raw cross dominance is a universally first trigger. Starting N128 b′=.0483468, made of cross −.0370170, self −.0564341, viscosity +.0629248, label +.0788732. At the final N128 b′=.0366862, with cross +.0585168, self −.116979, viscosity +.0461182, label +.0490298. The reaction shifts the balance while the two channels coexist. Do not remove terms to claim counterfactual causality.

## 3. Which donor pair actually carries the relative handoff?
Use all 17 N128 dense saved full space-spectrum-time tensor samples, and the same diagonal high receiver on both sides. For ordered advecting/transported donor bands p,q∈L=[0,4), M=[4,16), H=[16,∞), define
    r_(p,q)=(a CZ_(B,A;H,H;p,q)−b CZ_(A,B;H,H;p,q))/Z_H.
The nine terms sum exactly to R_cross and agree with independent channel reconstruction (at all listed knots). Their trapezoid signed integrals:
|p backslash q|L|M|H|
|---|---:|---:|---:|
|L|+.0144082|+.0027974|−.0607073|
|M|−.0118191|+.4165258|−.1191150|
|H|−.0010876|+.0064472|−.0010189|

Complete integrated R_cross +.2464307 on this 17-sample grid (65 samples +.2474805). **M-M gives 169.02% of the signed relative cross handoff**; other pairs subtract from it. M advecting H and L advecting H oppose the handoff throughout the three primary knots for all meshes 96/128/160, as shown by their same-sign values; do not infer those signs in every unsampled interval. The M-M term at t=37.015/38.935 is respectively +.170272/+ .164594 (96), +.123471/+ .141292 (128), +.085534/+ .164418 (160). Initial 160 M-M negative −.031342, N128 initial −.003002. Thus this is a genuine middle-middle advantage that develops in time, not always-positive M-M. Again the fixed numerical M differs from the analytic adaptive mid window.

The earlier 94.43% figure referred to ONLY A→B high nonlinear source, not the relative two-way handoff. These two figures answer different questions; do not add them. The 169% result identifies the competing signed donor pairs, not a fraction of energy or a certified continuum quadrature.

## 4. General signed share handoffs: one rigorous bounded ledger for any number of zones
On a smooth interval with positive total H=Σ_i Z_i, arbitrary fixed finite/countable physical partition, r_i=Z_i/H≥0 and Σ r_i=1. Include all true rates Y_i and justified countable sums. Define the signed relative pair flow (not physical kinetic flux)
    J_(i←j)=(r_j Y_i−r_i Y_j)/H.                          (2)
Then J_(i←j)=−J_(j←i) and Σ_j J_(i←j)=r_i′. For any fixed union of zones S,
    Σ_(i∈S,j∉S) J_(i←j)=r_S′,    r_S=Σ_(i∈S)r_i.
Therefore the integrated signed net handoff across the group is precisely r_S(t)−r_S(b), bounded in absolute value by 1. Across all zones,
    Σ_i |∫_b^t Σ_j J_(i←j)| = ||r(t)−r(b)||_1 ≤2.      (3)
This is exact regardless of the total H amplitude, number of zones or number of returns, and introduces no extra energy. Positivity and normalization are sufficient. For countable labels first use finite grouped partitions or assume absolute summability of rate integrals where needed.

The same applies to the actual monotone record weight w=1/(1+ρ). For each contiguous interval [b,t] and justified BV integration,
    ∫_b^t w r_i′=w(t)r_i(t)−w(b)r_i(b)+∫_[b,t] r_i d(−w).
The first and third terms form a nonnegative vector with total mass w(b); the subtracted vector also has total mass w(b). Hence
    Σ_i |∫_b^t w Σ_j J_(i←j)| ≤2w(b).                 (4)
Single group bound ≤w(b). The proof also handles admissible moving masks and label changes as long as all derivative/jump terms are retained and r remains a probability vector. For an actual interval with H=0 the shares are undefined; apply on positive intervals or use H+ε and a residual empty-storage label r_empty=ε/(H+ε), deriving the bound at ε>0. Do not assign arbitrary shares at zeros.

Limitations: (3)–(4) control only signed NET share transfer on a contiguous total history. They cannot bound the absolute work during returns, individual pair cycles, sums over infinitely disconnected clock-active components, or total amplitude growth of H. In particular multiplying by unbounded H or by the original high gain may destroy the estimate. The original signed adjoint upper requires that amplitude/leverage information, not this normalized ledger alone. No claim global regularity follows. This is useful because the relative redistribution itself cannot make a divergent signed net balance, and the remaining task is the actual unnormalized regeneration with all physical braking.

## 5. Reproduction / sole next target
Computed directly from the previously committed channel and multilevel JSON arrays. [Reproduction script](spatial_zone_replay/zone_handoff_audit.py) reads the same files locally and prints all signed integrals, pointwise defects and event brackets. No rerun or new field has been claimed. Source provenance in MID-CHANNELS and MID-MULTILEVEL. The Python script is a compact equivalent of the direct JSON calculation used for this report, not a separate independently executed simulation.

DOKAZANO: (1)–(4) and the relative handoff conservation/weighted signed bound. NUMERICAL: sampled robust B relative gain and opposed self-source, actual opposing dual channels, M-M signed dominance and time-order restrictions in this one periodic history. **OPEN:** transfer the exact net share accounting and actual middle-middle handoff to an unnormalized cumulative high/middle signed work upper; need retain pressure, clock-active return endpoints and physical local growth. ¾D₃ untouched.
