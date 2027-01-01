# Different full 3D initial configurations: strongest-to-middle handoff and numerical limits
2027-01-01 03:00. Same actual full Galerkin periodic fluid each trial, ν=.01, four soft material/active masks and three strain-eigenvalue directions plus grouped near-collision sector, same methodology 10721192. NUMERIČKI finite controls, not R³ regularity proof. ¾D₃ untouched. All failed late controls retained. Analytic companion: 98149550 (gap-free three directional moments and necessary A renewal independent of axis).

## 1. Independent starting fields
Use previously defined four-carrier field +u as opposite sign to 10721192. Also take deterministic random seed 0…23, 8 Fourier carrier pairs (1,0,0),(0,1,1),(1,1,1),(0,0,1),(1,1,0),(0,1,0),(1,0,1),(1,−1,1); independent real sin/cos amplitudes projected orthogonally to k, normalized to initial Z=3.5. For each seed use both ± signs, 48 initial-screen controls N12 cutoff3, diagnostic24³. These are valid nonplanar periodic initial fields, not varied forcing. Screening was used only for candidate discovery, not proof; seed22 sign+ initially total Z'>0 and strong extension gain with middle loss. Explicit coefficients reproducible from numpy RNG seed and source `class_variation_3d/cases.py`; all 48 screen rows retained in screen.json.

## 2. Same original field, opposite sign
Full 32³ and 48³ control, diagnostic64³, dt .005 through .5. Z drops from 3.5 to 3.485229 at sample .075 then rises to 3.933970. Global component changes (compressive,middle,strongest,grouped):
 (−.26865446,+.90275815,−.17453910,−.02559453).
All four separate soft-zone middle changes positive, each outer negative:
 (-.08671216,+.34901236,−.06584076,−.01061771)
 (-.04034283,+.08955387,−.03640126,−.00603776)
 (-.09369454,+.36339355,−.03974556,−.00702815)
 (-.04790493,+.10079838,−.03255152,−.00191092).
Integrated middle pressure frame transfer −.26982845, intrinsic O² frame transfer +.63557354, own stretching +.52391717, spectral recruitment +.09120688. Different initial sign but similar integrated middle-dominant pattern after initial dip. Controls: max N32→N48 storage difference 4.19e−7, N48 local rate RMS residual 9.33e−6, max zone-direction quadrature closure .000204. This is finite behavior.

## 3. Actual counterexample to universal immediate middle storage growth
Seed22 sign+ with Z₀=3.5, δ=.2. N48 actual entire field t=0:
 Z'=.251234 (initial screen exact global sum); full diagnostic directional rates approximately
 (−1.22525,−.516021,+2.09265,−.100150).
At .025 and .05, every one of the four zone-integrated middle storages is below initial value; strongest grows. At .075 global storage change (−.0949095,−.0190133,+.1579275,+.0005028), total +.0445075. At .1 middle remains cumulatively below initial in ALL FOUR zones, while total Z has grown to 3.57076. Hence the previous pattern cannot be imposed on every growing interval.

Actual subsequent handoff (N48, δ=.2, sample .0125 refinement):
 - middle instantaneous rate changes sign between .075 and .0875;
 - by .2 all four middle storage changes positive;
 - between .2125 and .225 middle instantaneous rate surpasses strongest rate (not yet cumulative strongest storage);
 - middle pressure net frame exchange negative throughout these samples, and becomes increasingly negative: −.35196 initially, −.99735 at .2, −1.32054 at .25. Its intrinsic rotational frame exchange changes −.05087 initially to +.12599 at .025, then +1.63193 at .2 and +2.33827 at .25. Thus the same whole fluid moves from strongest-direction growth with middle loss toward middle growth without switching pressure into net middle input.
At .25 cumulative component changes (−.31127598,+.10228733,+.45141083,+.10594057), Z=3.848362754. Integrated δ=.2 refined middle terms own stretching +.04936336, direct viscosity −.01336038, pressure −.1808585, intrinsic rotation +.24056637, viscous frame −.00163903, spectral recruitment +.00828926, spatial recruitment net zero. Contrast first field's large own middle stretching: another actual mechanism in which intrinsic frame handoff is particularly important.

## 4. Degeneracy grouping and numerical limits
δ=.4 control (same initial seed22 and N48, t=.25): middle initially negative, positive by .125, surpasses strongest rate by .2, but grouped sector becomes the largest active storage gain. Cumulative (.25) = (−.28430724,+.01135235,+.24143096,+.37988668). Net middle pressure still negative (−.11280176), intrinsic rotation positive (+.14099753). Qualitative middle return persists while exact timing and values depend on principal-axis separation. Hence gap-free whole-field moments M1/M2 in 98149550 are the correct invariant companion; do not use a fixed arbitrary cutoff as a universe-wide classification.

N48 dt .005→.0025 same-time storage diff≤4.39e−10, N48 early through .25 full vs actual local directional rate RMS residual≤4.89e−5. N32→N48 through .25 max storage discrepancy .000418 (marker discretization and cutoff masks). Refined N48 quadrature closure at .25 .000186; no certified continuum. Later t=.5 seed22 N32 projection RMS≈2.508, N48≈.560 => **FAIL/REFINE** late, raw preserved but no later physical conclusion. Marker residual and all grouped terms retained.

## 5. Reproduction
```
python cases.py --N 32 --dt .005 --sgn 1 --T .5 --output plus_N32.json
python cases.py --N 48 --dt .005 --sgn 1 --T .5 --output plus_N48.json
python cases.py --N 32 --dt .005 --seed 22 --sgn 1 --T .5 --output seed22_N32.json
python cases.py --N 48 --dt .005 --seed 22 --sgn 1 --T .5 --output seed22_N48.json
python cases.py --N 48 --dt .0025 --seed 22 --sgn 1 --T .25 --sample .0125 --output seed22_N48_refined.json
python cases.py --N 48 --dt .005 --seed 22 --sgn 1 --T .25 --delta .4 --output seed22_N48_delta04.json
```

DOKAZANO general physical identities only; NUMERIČKI these finite trajectories and differing initial conditions. No arbitrary classification by supposedly universal middle dominance. The necessary full A response from 98149550 is independent of which axis or spatial zone carries a finite growth episode. Actual near-pressure/mixed-viscous cumulative upper remains OPEN, as does global regularity. ¾D₃ untouched.
