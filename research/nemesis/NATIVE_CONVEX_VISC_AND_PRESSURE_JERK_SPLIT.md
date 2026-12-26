# Native critical-amplitude viscosity and common pressure jerk split

Read-only numerical audit (51857541194 6/6; 51857502215 2/2). No new integration; fixed-n CAP=1 W and explicitly illustrative W0=1; not analytic master R_rem. 

For E>0, sum over common translation directions of Hess(q² E) = q² ΣW_ii + 2E Σq_i² + 4q Σq_i W_i = q² ΣW_ii + 2E Σ(q_i+q W_i/E)² − 2q² ΣW_i²/E. Signed viscosity is minus ν times each term. Do not book completed square and original terms twice. Polynomial is retained near threshold: no dividing by E in an actual activation; sensitivity rows W0=.9W,.99W,.999W are separate hypothetical local fixed thresholds, NOT actual time evolution or observed activation. 

|t|N|E|Hess total|visc total|square|defect|convex|
|---|---|---|---|---|---|---|---|
|0.5615000000000001|192|10.38000030698865|722.7793500725252|-0.7227793500725251|755.766086933436|34.44202875580776|1.455291894896757|
|0.586|192|10.627923056033751|712.4701250020155|-0.7124701250020155|744.8464622751765|33.75452431169399|1.378187038532897|
|0.5915|192|10.68220028315095|709.7029535669942|-0.7097029535669942|741.9198004681954|33.57773731063379|1.3608904094326097|
|0.6000000000000001|192|10.765036257230202|705.1194185571325|-0.7051194185571324|737.0751025480517|33.28990724852966|1.334223257610511|
|0.7262500000000022|192|4.808671969776147|41.39274219320582|-0.0008854062501220496|38.01396757021293|9.85410988810981|13.232884511102705|
|0.7534999999999992|256|4.952024514281463|41.613417293588725|-0.0008901265731248926|37.7956444949309|10.122995763508793|13.940768562166628|

Quadrature GL64/128 max absolute 4.192202140984591e-13; finite difference check (not derivative definition) max 0.00000800713348780846. Expansion x cross gives positive viscosity even though all summed samples negative. Near threshold split diverges while polynomial remains finite: not uniform evidence. No ¾D₃ spent.

## Explicit radial smoothing diagnostic
Smooth compact unit mass ψ_R, R=.25,.5 frozen; split -∇(-Δ)^−1 by I−ψ* and ψ*, same for Hessian commutator. Full cubic support. Neither a sharp physical distance partition nor master masks.

|t|radius|weighted near|weighted far|sum error|
|---|---|---|---|---|
|0.5615000000000001|0.25|-0.7363222490559|-21.233706344348548|8.43769498715119e-15|
|0.5615000000000001|0.5|-4.55459647684848|-17.41543211655597|8.43769498715119e-15|
|0.6000000000000001|0.25|-1.137013660381141|-23.68560411888813|3.996802888650687e-15|
|0.6000000000000001|0.5|-5.071998662414827|-19.75061911685444|3.996802888650687e-15|
The more negative material common jerk is mainly on smoothed far part for both radii. Pressure Hessian contributions are negative in both partitions but become less negative; loss of positive deformation and transport also matters. Rotation largely far. No uniform sign claimed. Original R_rem still open. Full JSON preserves source pieces and endpoint hashes.
