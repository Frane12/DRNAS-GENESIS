# Rotation-excess ratio and second-cycle refinement

Follow-up to main 4b78c44771fc6a30309b420e715c9b6eb4294d96. Same unforced 3DNS history, all axes, no reset, ¾D₃ untouched. Analytic material ratio identity PASS; finite periodic numerical controls below; global regularity OPEN.

On any smooth material interval with m=|ω|²>0 and q=|S|²−m/2<0 define the bounded objective rotation-excess ratio θ=−q/m∈(0,1/2], α=P/m, e=ω/|ω|, b=(I−eeᵀ)Se, B=(I−eeᵀ)S(I−eeᵀ)+(α/2)(I−eeᵀ). Then
```
Dq_cubic=3αq−6α³−9α|b|²−6 bᵀB b
Dq=Dq_cubic+Q_p+Q_ν       (plus explicit projection residual in finite simulation)
Dm=2P+V_m
Dθ=αθ+(6α³+9α|b|²+6bᵀB b−Q_p−Q_ν)/m−θ V_m/m.
```
Here Q_p=−2S:H, Q_ν=ν(2S:ΔS−ω·Δω), V_m=2ν ω·Δω, with measured residual terms in finite controls. This is obtained by the ordinary quotient rule, not a second enstrophy identity. θ is invariant under rotations of observer and under exact NS dilation. If m can vanish, restrict to intervals where defined or regularize explicitly. At q=0 use continuous one-sided q_- and a.e. derivative; do not infer a derivative of a discontinuously chosen peak.

For any material interval with q<0, α>0, the bounded ratio forces:
```
∫(αθ+6α³/m) dt
≤ θ(b)−θ(a) + ∫[(6||B||op−9α)|b|²+Q_p+Q_ν]/m dt + ∫ θ V_m/m dt .
```
The exact identity replaces the bound by −9α|b|²−6 bᵀB b. If the ratio does not increase on a completed local return, all positive terms need compensating signed channels. If it increases, storage ≤1/2. If a trajectory leaves this regime via P<0 or q≥0, retain those intervals in the full signed history; never add a new charge or blindly stitch denominators across zeros. A material local gate is not a global enstrophy gate: the moving maximum may transfer between different labels, and other particles may grow while this one brakes. This is a new bounded-ratio necessary condition, not an unconditional cumulative contradiction.

### Actual native material ratio replay 30×320×30 and 36×384×36
Marker (0,0,π) phase, same native full path through t=8.8. Algebraic identity pointwise error ≤8.55e−15. Simpson .04 actual signed integral of Dθ on [4.68,7]:
| control | θ(start) | θ(end) | actual Δθ | αθ | 6α³/m | 9αb²/m | 6bᵀB b/m | −Q_other/m | −θ V_m/m | closure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| N30 | .00558575 | .02207447 | +.01648872 | .00600420 | .00538830 | .00094493 | −.00735138 | .00996356 | .00153915 | +3.42e−8 |
| N36 | .00541685 | .02118052 | +.01576367 | .00566193 | .00543287 | .00094786 | −.00732085 | .00961634 | .00142556 | +3.49e−8 |

Q_other = measured sum of noncubic q sources (pressure, viscosity, projection), not a guessed individual value. V_m is measured full non-stretching material m-rate. Both controls keep α>0 through this first interval. θ grows almost fourfold on the same particle. Local b² remains small; necessary geometric threshold presented in the preceding main report.

Late [8.56,8.68] on N36 θ .09633725→.03321465, change −.06312260, integrated channels (−.00089535,−.00001386,−.00050354,+.01071203,−.07705834,+.00460459), defect −3.19e−5; α remains negative during this N36 window. N30 decrease −.03716955, closure +6.51e−5; near next-cycle sign crossing, values are spatially sensitive. This numerically supports that regeneration involves a different phase of configuration, not continuous positive stretching on a perpetually identical material parcel. No conclusion that this costs a uniform positive energy per record; near history remains OPEN.

### Further spatial and temporal control through second cycle, no reset

Actual same marker, all stages from t=0:
| t | 36×384×36 dt=.01 P | 42×448×42 dt=.02 P | q 36 dt/2 | q 42 | tail 42 |
|---:|---:|---:|---:|---:|---:|
|4.68|12.162379|12.138445|−.182521|−.181199|.000014535|
|6.36|18.596110|18.598066|−.997703|−.988783|.000010283|
|6.40|18.601021|18.603633|−1.038907|−1.030335|.000010110|
|6.50|18.520211|18.524358|−1.153316|−1.146020|.000009669|
|7.00|15.226112|15.235285|−2.129172|−2.141443|.000007642|
|8.00|−15.579488|−15.564357|−9.985531|−10.084424|.000074916|
|8.50|−16.764535|−17.152735|−9.117594|−10.403317|.001008278|
|8.60|−9.164597|−10.034333|−5.868878|−8.961481|.001677877|
|8.70|+.225913|−.191349|−1.318715|−6.932171|.002787759|
|8.80|+11.028962|+12.220453|+4.472911|−4.635526|.004599415|

N36 dt/2 quantitatively matches N36 dt=.02 earlier; N42 confirms first brake [6.36,6.40] and second P recross by8.8. The finer marker **still has q<0 at8.8**, so a q sign reversal is NOT certified; it is not necessary for positive P. Isotropic pressure remains negative but dev response is sufficiently constructive. At t8.8 on N42: iso−130.629412, dev+207.522745, total pressure+76.893333. D_P+139.511209, projection+17.925609 (non-negligible; preserve). At 36 dt/2 iso+100.960899 and dev−20.486056, so the detailed pressure-source balance of later cycle has not converged. Do not equate close global Z or local P signs to convergence of q, source geometry or every contribution.
Both 36 dt/2 and 42 show q′>0 and θ decreasing during this release. At N42 θ=.126819 (8.5)→.109811 (8.6)→.084478 (8.7)→.054832 (8.8), remains positive; at N36 dt/2 θ=.114531→.079313→.019161→0. First-cycle θ and P robust. N42 pressure q-rate becomes strongly positive: +17.7843 at8.5, +36.9977 at8.6, +59.4648 at8.7, +79.7962 at8.8, while iso jerk positive. That is a measurable precursor, not universal sign law.

Full material DP identity max error 4.60e−13 (N36) and 3.61e−13 (N42), pressure distance sum closure ≤6.22e−15, direct Hessian trace ≤6.32e−13. This is floating-point identity closure on actual fields. Later physical source magnitudes/projection REFINE; the tail still increases. All three axes, full pressure Hessian, separate viscosity and projection and phase marker persisted. q_P, q_cubic, actual pressure q-rate, q_visc and q_projection separately recorded from native A and material DA on these runs. This now resolves missing separate ν/projection split on new controls, but not spatial convergence. No main edits to initial checkpoint; additional replay files are appended.

**Physical conclusion:** even as pressure becomes constructive in P, local rotation can still dominate q. The fluid can temporarily leave positive stretching, reorganize the receiving configuration, and re-enter with different coupled geometry. The bounded material ratio and exact reciprocal history express a necessary compensation mechanism; they do not prove the infinite simultaneous near regime impossible.
