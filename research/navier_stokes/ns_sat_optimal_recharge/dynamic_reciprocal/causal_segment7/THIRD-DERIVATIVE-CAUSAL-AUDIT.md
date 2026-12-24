# Exact third derivative of enstrophy: causal sign audit

Convention Z=||ω||², H=Z′/2, a=−Δu, w=u_t, v=u_tt. For full projected NS, b=ℙ(u×ω), w=b−νa; v=ℙ(w×ω+u×curl w)−νΛ²w. Then

H′=<Λ²w,w>+<a,v>,
H″=3<Λ²w,v>+<a,ℙ(v×ω+u×curl v+2w×curl w)>−ν<a,Λ²v>,
Z‴=2H″.

The explicit Leray projection vanishes only in the pairing with solenoidal a, not in w or v. Equivalent H″=P″−D″ with P″=<Λ²v,b>+2<Λ²w,b_t>+<a,b_tt>, D″=2ν(||Λ²w||²+<a,Λ²v>).

For a finite periodic Fourier field whose exact native support is inside the cube |k_i|≤K, w has support ≤2K, v≤3K. Only v≤2K contributes to <Λ²w,v>, <a,Λ²v> or the cubic contraction involving a,u,v. Products up to degree five in the support radii are integrated exactly by m>5K, with v outputs ≤2K unaliased (input support 3K), all w output retained. No field change, no native Galerkin cutoff for these relevant tangent modes. Independent signed advective contraction for b_tt:
∫(v_i u_j+u_i v_j+2w_i w_j) ∂_j a_i.
This follows by incompressibility and integration by parts. The rotation and advective forms are evaluated separately; all signed terms retained. Numerical arithmetic is not an interval certificate, and periodic finite-field contractions are not a proof of ℝ³ continuum temporal convergence.

Preliminary time-log diagnostics only: TG N192 dt=.001, centered spacing .02 at t4.88 H=.000354139261, estimated H′≈−.05289706595 and H″≈−.0087186, actual H sign crossing [4.886,4.887]; estimated H″ changes sign between sampled t5.38 and5.4, when H already negative. N96 NEMESIS .0381→.0662 direct H′ grows 60852.19→84668.46; secants ≈5.93e5→1.18e6, all positive. No claim universal sign criterion. Audit only actual saved field snapshots (TG both steps selected 4.5/4.886/5/5.5, N80/N96 native final). Full projected contractions separate from finite differences. Do not equate curvature sign with inevitable rollover or universal dissipative dominance.
