# DRNAS – strength, angle and the early weak-plane reopening

Parent verified main 567ed7fb9b73cc939bbc4ec02648a6d6274b2151. FIZIKA FIRST. One evolution, three simultaneous components. Global regularity OPEN; ¾D₃ untouched.

## Exact distinction of two observables

For a smooth material receiver, w=ω(X(t),t), a=D_t w, m=|w|², α=(w·a)/m where m>0, a_parallel=αw, a_perp=a−αw. At zeros define a_parallel=0; all displayed first-order moment terms vanish at w=0. Let x⊙y=(xyᵀ+yxᵀ)/2. The actual covariance G=1/2∫ w⊗w has derivative

B=G′=I+O, I=∫w⊙a_parallel, O=∫w⊙a_perp.

Trace O=0, but its projection onto a fixed weak plane need not vanish or be constructive. This is the actual growth rate, not a derivative of a donor stretching score. No division by a spectral gap. Fix a symmetric test D, e.g. identity for the trace, eeᵀ for an individual fixed direction, or Q Qᵀ for a two-dimensional frozen plane. For S_j=ℬ(μ_jw), p_j=∫wᵀH_jw, H_j=sym(D S_j),

p_j′=∫ 2α wᵀH_jw + ∫2 a_perpᵀH_jw + ∫wᵀsym(D D_t S_j)w.

Each receiving factor is retained, no double count. The perpendicular part also equals 2(w×a)·(w×H_jw)/m when w≠0; each of the strength and angular terms is bounded by 2||H_j||op |w||a|. At zero they are set to zero with that bound. The source change is exactly the same material strain derivative already audited in the parent, including only the assumed material tracer transport for the continuous rate diagnostic. It is not necessarily a change of the magnitude of S_j, since the signed contraction uses the actual receiver. The two quantities G′ and p_j′ answer different physical questions; even opposite signs of their angular contributions need not conflict.

Exact two-time cross-check: let N=wwᵀ/m (0 at zero), W=mN. Donor tensor T=sym(W S_j). For any pair of material endpoint values and arithmetic endpoint averages, the decomposition
ΔT=sym[(Δm Nbar) Sbar_j]+sym[(mbar ΔN) Sbar_j]+sym[Wbar ΔS_j]
holds by the product rule for finite differences; sum at the same marker weights. If either endpoint vanishes, only the combined receiving part is unambiguous in this finite split. Track minimum |w|² and zeros. This discrete convention is exact algebra, does not certify continuum convergence, and need not equal the prior coarser receiving-vector endpoint convention term by term.

## Experimental design

Use exactly the same K5 opt09 inputs, accepted native velocity RK4 steps, receiver labels and complementary cubical width .13/.25 masks as previous files. Full enstrophy record crossings preserved. Product projection uses verified padding M=70/96, with retained band K=(N−1)//3. At archived times use the previous audited .13 strain rate while independently recomputing the two receiver contributions; check summed receiving term against the parent. At additional early and matched .275–.35 native nodes compute full strain response at both widths. Other .25 nodes contain strength/angle only, deliberately no uncomputed rate. The actual slope B=G′ uses the identical previous discrete construction (not the same as the interpolated derivative used in the donor rate, which retains its parent convention). No numerical data are reset at a crossing.

Predeclared event: the first sustained negative→positive passage of the least eigenvalue of B restricted to the two weaker orthonormal eigenvectors of B at the beginning of each record, kept in fixed physical space throughout the record. Check all dense archive nodes. A sustained event is a negative observation followed by at least three consecutive positive observations; report brackets, not exact event times. Record two is checked for any crossing rather than assumed a negative control. Early within-record time control: run 64³ with dt=.005, keeping full initial field but independently evolving from t=0 to .075 (separate temporal refinement). On this path and 48³ dt=.005, compute the actual I and O matrices independently at each native time, compress both into the frozen plane, compare eigenvalues. Early donor windows: [0,.025] before event, [.035,.05] after. Matched non-event [.275,.35] in record two, use its own initial frozen plane. No universal predictive claim.

## Direct observed growth crossing (not the donor rate)

Dense original trajectories: 48³ dt/2 the actual least weak-plane slope changes from −0.245828 at .030 to +0.099358 at .035, sustained thereafter through record one. 64³ dt=.01 the bracket is [.025,.035] (−0.600961,+0.099796). Independent 64³ dt=.005 gives .030→.035 (−0.245451,+0.099798), matching 48³. The two-dimensional compressed direct intensity and orientation matrices give a cleaner ordering:

- At t=.020 the intensity plane is negative definite; at .025 it is positive definite on both controls (eigenvalues +.069323,+.175173 at 48; +.069469,+.175347 at 64 half), while direct angular term is negative definite (64 half −.712253,−.628881).
- At .035, actual growth plane positive, intensity eigenvalues +.465582,+.579775, angular eigenvalues −.389774,−.313581 (64 half). Thus actual opening occurs while direct angular redistribution still opposes it in *every* direction of the chosen plane. At .05 O is indefinite; at .055 positive definite. The observed brackets are disjoint: positive direct intensity at .025 precedes positive actual slope at .035 and positive direct O at .055.
- Record two has no sampled negative-to-positive crossing of its frozen weak plane: minimum least slope 2.795273 on 48³, 2.849343 on 64³, positive at all 108/63 dense full-time nodes respectively (nodes shared across both records). Direct intensity remains positive and angle can oppose it, e.g. t=.275 on 64³ along the weakest instantaneous direction within its frozen plane: +6.087 and −2.926, already net +3.160. A positive intensity term with negative angle is not a sufficient predictor of a reopening event.

The **positive angle contribution to the change of a donor stretching score is not equivalent to positive angular contribution to actual growth of G**. The first is a time-rate of a contracted source score; the second is a first derivative of the vorticity covariance itself. This is precisely why one scalar signal cannot identify the physical cause.


## Donor-score response in fixed weak plane

For width .13, before the actual crossing t=0→.025, the B own donor-score rate integrated on the trace within the frozen weak plane at 64³ is strength +.13962, angle +.97045, strain change +.59527. At 48 dt/2 +.14038, +.97216, +.59556. Width .25 gives analogous +.15265,+1.04447,+.68278 at 64 and +.15234,+1.04292,+.68077 at 48. Thus angular redirection strongly increases the *future-facing stretching score* while actual angular G′ remains negative. Immediately after .035→.05 both receiver contributions remain positive, without an isolated sign crossing in the donor angular rate. In the 48³ matched non-event .275→.35, B own angle +64.66204, strength +14.70928, source-strain change −76.35477 on the weak-plane trace (.25 gives +64.98545,+14.54781,−76.71314). Positive angular donor response occurs with **no reopening event**; so its sign is not sufficient as a trigger. The direct plane intensity transition before the observed opening is a candidate time-order observation on this trajectory, not a proven prediction on a new field.

At the first record B own donor-score full trace, 64³: receiver strength +74.606654 and angular redirection +72.670112 sum to prior +147.276766; changing strain −137.274745, residual −.037083, observed net +9.964939. At 48³ corresponding +73.271958 and +72.651020, −136.292335, residual −.170033, observed +9.460611. A nearly half-and-half decomposition of the previous large receiving term. This is different from the instantaneous direct weak-plane growth crossing discussed above.

The earlier exact local R³ intensity/angular jet construction (0e2a5dfa1cc5656871c3dd674e31a7228fb6466b) provides the opposite instantaneous mechanism: all pointwise intensity rates are negative and two ordinary principal covariance slopes are positive by reorientation. It is not a full opening-history counterexample for this K5 event definition, but rules out treating intensity-first as a universal pointwise requirement for directional growth. Further independent fields and prospective threshold tests are required.

## Reproduction
Use original k5_history.py, nemesis_refine/opt09.npz, nemesis_refine/labels.npz and k48half.json/k64.json from chronological archive; dense48half.json/dense64.json from material ledger archive; padded48.json/padded64.json, padded_donor_rate.py from padded donor rate archive. Copy present scripts to same directory. Run:
```sh
python angle_rate.py k48half.json angle48.json
python angle_rate.py k64.json angle64.json
python actual_weak_gate.py k48half.json actual48.json 1
python actual_weak_gate.py k64.json actual64half.json .5
python summarize_angle.py
python plot_weak_plane.py
```

The same matched non-event on 64³ weak-plane B self score: angle +66.56334, strength +15.74300, strain change −78.88883; width .25 +65.91519,+15.34441,−78.19166. The positive angular response persists in both controls on both widths. These signed source scores do not announce a change from negative to positive actual growth. A useful next test should explicitly preserve actual slope, source-rate and orientation as different observables; search on independent fields, not just another threshold fitted to this same event.

## Completion audit
Second record B-own full trace splits the former +756.953022 receiving term into strength +287.061254 and angular +469.891768 on 64³, vs +294.131535 and +500.478954 on 48³ dt/2. With strain change −720.733295/−764.926126 and residual +2.902319/+3.387866 this is the same actual endpoint increase +39.122046/+33.072228. Angular redirection dominates the receiving factor of this *later score rate* even though it opposed the actual early G′ reopening. The exact two-time partition on our denser saved sequence gives strength +272.004480, angle +439.220134, strain −672.102568 at 64; +275.041871,+465.471469,−707.441112 at 48. Continuous and discrete magnitudes are not identical; qualitative dominance agrees.

Both full runs complete: 47 (48³ half-step) and 34 (64³) sampled nodes, plus 16+16 direct early independent checks including the separate 64 half-step. Actual G′ exactly matches previous dense archive at all same-time nodes used; matrix splitting and archived receiving-rate difference ≤5.01e−12 absolute (rates large), independent angular torque trace ≤4.10e−12. Exact interval endpoint residual ≤1.16e−13 at each step and ≤2.86e−13 integrated. No zero |w|² at any sampled marker; minimum across both runs >.0001446 in the simulation's normalization. Direct I+O closure ≤3.75e−14. Both label widths and both grids support the early-vs-control distinction. PASS: identities, replay, observed early ordering and non-event control. REFINE: source attribution and late temporal/spatial amplitudes. OPEN: independent prediction (no general threshold), repeated regeneration and global regularity. ¾D₃ untouched.
