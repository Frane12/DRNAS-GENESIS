# Dense axial pressure event: rigorous conditional four-decimal enclosure from new native samples
25 Dec 2026. A rigorous arithmetic event criterion using the NEW actual dense native pressure samples, not a continuum certificate of the samples themselves. Preserve original frozen prediction .588295184; it lies in numerical coarse bracket, but not equal to numerical interpolated root .58837211. No postfit. Full historical propagation from original t=0 required.

## Actual data
Dense axial 51840558588, 3/3 success. True N192 dt=6.25e−5 and 3.125e−5, independent N224 dt=6.25e−5. All actual rawPressure sign bracket [.58825,.588375]. Use N192 half values at a=.58825, b=.588375, c=.5885:
 f_a=+0.01390089881684542,
 f_b=−0.00032881122748662506,
 f_c=−0.014557243499591976.
Quarter-step and spatial comparison from verified native logs (0203aa...): quarter f_a=.013900898811916028, f_b=−.0003288112188091219,f_c=−.014557243477594461; N224 f_a=.013897850285935933, f_b=−.000331893248660009,f_c=−.014560359341281524. Full actual branch logs and native hashes retained. Direct difference estimates are NOT rigorous continuum error bounds.

## Sufficient exact conditions for local four-decimal result
Assume, and separately PROVE for the original smooth continuum trajectory, at the three fixed times actual rawPressure f lies within ε_f=.001 of the quoted reference samples, and full |f″|≤297 on [a,c]. The earlier historical error and curvature conditions are not yet proved. No assumptions about future post-event sign outside this interval.
For either sample slab [x,y], h=y−x=.000125, linear interpolation ℓ_n of the two numerical samples, scalar C² bound yields
 |f(t)−ℓ_n(t)|≤ε_f+(297/2)(t−x)(y−t)≤.001+5.80078125×10^-7.
Proof interpolating exact endpoint values: remainder max M h²/8, sample errors convexly combine. At t_L=.5883501 and t_R=.5884499, strictly inside rounding cell [.58835,.58845), the three reference branches give respectively
 ℓ_n(t_L) ∈ [.00250267,.00250575],
 ℓ_n(t_R) ∈ [−.00885760,−.00885448].
These conservative enclosing decimals include all actual numeric interpolation values. Thus f(t_L)>0.0015020 and f(t_R)<−0.0078538 under the stated conditions. This avoids needing the tighter endpoint error <.0003288 to certify the sign exactly at b, where the actual root is close.
Transversality: true secant slope each slab differs from numerical by ≤2ε_f/h=16; derivative throughout slab differs from its true secant by ≤M h=.037125 by mean value and Lipschitz derivative. All numeric secant slopes ≤−113.82745. Thus throughout [a,c] f′≤−97.790325<0 under same conditions. Exact local unique root in (t_L,t_R), therefore rounds to .5884. No inference this is first global root outside the already certified time history. The same conditions cannot be inferred merely from temporal/spatial solver agreement.

## Remaining historical certification obligation
Need actual interval enclosure of rawPressure along material pair, including true velocity/pressure spectral tail, full past NS residual and positions from ORIGINAL t=0, plus curvature bound on both slabs. Local restart on a saved numerical field without transferred error is not this theorem. Best existing true carried cert horizon .0560 (prior pure promotion) far short of .58825; further certified propagation pending. This criterion is an exact reduction of required tolerance using the new data, not closure of that obligation. R_rem open; no ¾D3 spending.
