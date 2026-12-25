# Native old full-h product Hessian (fixed pair displacement)

Recomputed from six native full-field endpoint gradient audits (51857541194). No new integration. K0=.25I+3nnᵀ, h(u)=m(r)u, m=r²/(r+1), r=|u|. For common X direction derivative a_i at U and c_i at V, let d=U−V; fixed-n Hess of B=(h(U)−h(V))·K0d is exactly 2Σ(Dh(U)a_i−Dh(V)c_i)·K0(a_i−c_i)+Σ(D²h(U)[a_i,a_i]−D²h(V)[c_i,c_i])·K0d. D²h(u)[a,a]=2m′ (u·a/r)a + [m″(u·a/r)² + m′(|a|²−(u·a/r)²)/r]u; no division by E or transverse velocity. Values at actual endpoints with r>0.

|t|N|mixed2|curvature|total Hess|signed −ν Hess|
|---|---|---|---|---|---|
|0.5615000000000001|192|650.2968282898435|158.12984974962566|808.4266780394692|-0.8084266780394692|
|0.586|192|640.3827848735327|155.49984581678137|795.8826306903139|-0.795882630690314|
|0.5915|192|637.7673393606663|154.80899725765747|792.5763366183237|-0.7925763366183237|
|0.6000000000000001|192|633.4608466212821|153.67431610129296|787.1351627225752|-0.7871351627225752|
|0.7262500000000022|192|35.406379188134125|15.622148219222343|51.028527407356464|-0.0010915193028311542|
|0.7534999999999992|256|35.67385033637632|15.041636186070257|50.71548652244658|-0.001084823241121852|

Sign of these six individual pair sums is negative for viscosity; not spatial integration, not universal sign, not all low-w mask, not a proof of closed remainder. No ¾D₃ spent.
