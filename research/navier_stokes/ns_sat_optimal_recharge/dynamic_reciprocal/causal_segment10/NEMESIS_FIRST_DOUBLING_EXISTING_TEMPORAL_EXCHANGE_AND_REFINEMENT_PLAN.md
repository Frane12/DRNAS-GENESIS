# Existing signed relative-time exchange and strict spatial refinement plan (not launched)

Secondary read-only run [52280208658](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52280208658), job161678352404 SUCCESS. Artifact18044366081 ZIP SHA256 6510a38df49525ec1faadf254aa07b708eb831a170b326d17965b33370a99242. All three original lane ZIP SHA256 and original matcher digest independently checked. No evolution. Rejected parent first-doubling gate remains false. Raw JSON preserves every actual signed quantity.

## True same-lane relative-time contraction

At each of 12 pairs of actual full native fields, t=0,.005,...,.055, τ=.005, set v=u(t+τ)−u(t), a=(u(t+τ)+u(t))/2. In a fixed solenoidal Galerkin subspace, subtract the two full nonlinear equations. The signed (\frac12\partial_t||v||²=-\langle v,S_a v\rangle-ν||\nabla v||²) follows since a·∇v transports without energy production; v·∇a yields the actual signed exchange. Projectors drop only against the true solenoidal receiver v. Both full nonlinear native tangents are independently computed from actual paired fields (not finite difference secants), and the exchange is independently integrated in physical space. No interpolation, every pair verifies actual sample field hash and exact τ to arithmetic precision. Full finite Galerkin diagnostic, not continuous R³ claim.

N192 primary: exchange at t0 **−0.00938312549**; subsequent 11/12 observed pairs positive; final t=.055 exchange **+1.07770715510**, viscous term −3.67515e−7 (initial −1.83358e−7). At every pair signed nonlinear exchange agrees with direct ⟨v,N(t+τ)−N(t)⟩; max absolute residual1.37e−14. Both independent controls give same signs and numbers; max residual across all 36 pairs3.73e−14. These are samplewise actual tangents, no continuously signed interval or critical integral bounds. Initial negative sign followed by substantially positive signs is adverse for universal temporal-difference damping.

## Joint discrete Gram variation, exact endpoints

Primary, all 1217 accepted native endpoints:
- fresh total stock (diagonals + twice cross) 156994.353820865→490813.267058074, signed +333818.913237209, discrete positive variation equals that increment, negative0.
- high larger-receiver diagnostic diagonal +329719.775641766; transition diagonal +3237.335880160.
- twice transition-high cross −1099.715679492→−237.913964209; signed +861.801715283 from +3600.085791239 and −2738.284075956 true discrete separate variations. All terms exactly telescope together, no replacement of net sum by separately favorable signs. Max joint endpoint difference residual0 across primary; cross residual1.14e-13 (roundoff). This diagnostic cut λ=M/U0, not theoretical unbounded extreme receiving scale λ~M².
- Temporal regeneration increment cross positive sum +2540.710885534; negative sum0. Old/new cross has +.035783291 and −1195.416223550. The two forms of interference have opposite net signs. All sampled data from same t0 lane; no temporal reset or unobserved between-step bound.

All three lanes' raw data in secondary JSON. No new master viscosity spent.

## Spatial rejection decomposed

At terminal, actual N192 vs N224 H² difference splits into common support relative **1.719541014e−4** and N224 extra-mode relative **3.675686502e−4**, orthogonal quadrature total 4.058015840e−4. Both are genuine, so merely discarding tails does not fix the strict comparison.
N224 terminal actual H² shell blocks [45,50), [50,55), [55,60), [60,65), [65,70): relative amplitudes .00682890333, .00312553251, .00141384562, .00063593350, .00027724437. Actual cumulative mass above radius63 is .000367568650; above radius72 still .000083314398 of relative H² norm, despite finite cutoff73. This supports much finer native resolution.

Separate 5-radius shell-block log fits give slope −.1583 to −.1613 per physical radius; a geometric extrapolation of missing block contributions suggests the first cutoff around r=101–102 to reach 10⁻⁶ amplitude. Several *individual* sparse-lattice shell fits are unreliable (near-empty shells): some predict r109–112 or no threshold by r120. Both observations are preserved. **No spectral extension is certified:** actual modes beyond73 were not measured, and the common-support dynamics also matters. N256 cut84 and N288 cut95 are therefore unlikely adequate for unchanged strict 1e−6. N320 cut105 is smallest plausible next primary, N352 cut116 as an independent spatial comparison. If it fails, N352/N384 is the next legitimate ladder, not a threshold change. Do not claim N320 will pass solely from this fit.

## Bounded resource plan — NOT LAUNCHED

Use the same immutable original t0 and ν, same invariant lattice. Choose even smooth-frequency FFT lengths ≥N/d, preserving alias condition d_i n_i>3cut. Estimated grid sizes and work relative to N192 via VlogV:
| N |cut| symmetry-cell grid | points | FFT work factor | temp sparse bytes/step (estimate) |
|---:|---:|---|---:|---:|---:|
|192|63|64×48×96|294912|1|1.05MB|
|224|73|76×56×112|476672|1.68|1.63MB|
|256|84|88×64×128|720896|2.62|2.48MB|
|288|95|96×72×144|995328|3.70|3.59MB|
|320|105|108×80×160|1382400|5.26|4.85MB|
|352|116|120×88×176|1858560|7.22|6.54MB|
|384|127|128×96×192|2359296|9.32|8.58MB|

At previous N224 terminal conservative velocity Fourier sum max ≈46.6431, so dt=5e-5 would exceed CFL=.2 for these cutoffs. Proposed N320 dt=3.5e−5 and dt/2=1.75e−5, N352 same dt. N352 expected CFL~.1894, primary~.1714 at measured velocity; still apply strict unchanged .2 on every actual stage, no assumption future speed equals old. For N384 fallback dt≤3e−5. Clip steps at predeclared common actual sample times, including .06045, to avoid interpolation. Keep unchanged 1e−6 H², all other strict gates and no progression beyond first record.

Previous actual total job times N192145s, half369s, N224335s. Work and step scaling from these gives N320 primary ≈18–27 min, half≈46–56 min, N352 spatial ≈25–40 min **with original one-pass sparse temp storage**; variable runner performance makes this an estimate. N320 half full temp ≈16.8GB, N352 primary ≈11.4GB, which may exceed hosted disk after checkout. Do not start without actual free-disk/preflight guard. Prefer block streaming or independently deterministic second-pass diagnostic replay from each lane's own exact t0 and stored accepted step schedule, verifying all intermediate coefficient SHA values. This reconstructs the same accepted lane to compute signed kernels without joining lanes or resetting history; any SHA disagreement must be archived and rejected. Additional RK work ~4/5 of old total, so expected ~32–50 min / ~83–101 min / ~45–72 min. Suggested hard caps for next reviewed admission: N320 primary90 min, half150 min, N352 spatial120 min; native+postprocess budgets within these caps with progress checkpoints. Preserve every wall, memory, spatial or temporal failure. No automatic N384 fallback and no second record until strict first matched acceptance and resource review.

This is a plan based on measured finite-polynomial spectra and actual runtime, not a new experiment or a certification of sufficient resolution. ¾D₃ untouched. GLOBAL REGULARITY — OPEN.
