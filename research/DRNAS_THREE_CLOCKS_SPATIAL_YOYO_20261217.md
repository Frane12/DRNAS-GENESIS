# DRNAS — Three clocks and spatial JO-JO energy exchange (2026-12-17)

Research note; exact smooth-solution identities and finite numerical experiments, not a global regularity proof.

## Unified theory

Unforced incompressible NS, density-normalized pressure: u_t + u·∇u = -∇p + νΔu, div u=0. On a periodic domain use spatial averages; on R³ use integrals with sufficient decay. Define E=||u||²/2, Z=||ω||²/2, Q=||∇ω||²/2, P=<ω,ω·∇u>, κ=Z/E. Then E'=-2νZ, Z'=P-2νQ, κ'=P/E-2ν(Q/E-κ²). The last viscous term is nonpositive by spectral variance. θ_D=ν∫κ=-log(E/E0)/2; θ_N=∫sqrt(2Z) for spatial-average convention. For R³ a separate velocity/volume scale is required. At fixed shape and Re, T scales as L²/ν; volume scaling V^(2/3)/ν requires geometric similarity.

Geometry: q_a=ω0(x-ae_z), C_a=<ωhat,qhat_a>, b=qhat_a-C_a ωhat. C_a'=<b,-u·∇ω+ω·∇u+νΔω>/||ω||. At differentiable maxima over translations the same identity holds for C=max C_a. Denote the three signed terms G_A,G_S,G_ν. C measures template resemblance, not general topology or phase coherence. Exact shear modes can have C=1 while energy decays.

Spectral JO-JO: N=P_Leray(u×ω), J_s=<u_L,N>. E_L'=J_s-2νZ_L, E_H'=-J_s-2νZ_H. Sign reversals are possible, not universal; this is not spatial exchange.

## Spatial JO-JO extension

e=|u|²/2; ∂_t e+div((e+p)u-ν∇e)=-ν|∇u|². For a fixed smooth nonnegative window χ, E_B=<χe>, J_A=<e u·∇χ>, J_P=<p u·∇χ>, J_ν=-ν<∇e·∇χ>, D_B=ν<χ|∇u|²>. Exactly E_B'=J_A+J_P+J_ν-D_B. J_B=sum of fluxes; positive means net influx. With 0≤χ≤1, the complementary window 1-χ has opposite exchange, while total energy decays. For a moving material weight χ_t+u·∇χ=0, J_A cancels against <e χ_t>; pressure and diffusion remain. This is a separate proposed experiment, not yet tested here.

## Numerical experiment

Periodic cube of side 2π, toroidal vortex ring rather than walled torus. R=1.45, r=0.5, ν=0.07, initial vorticity proportional to (-y,x,0) exp(-((sqrt(x²+y²)-R)²+z²)/r²)(1+0.2 cos(3 azimuth)), velocity from inverse curl and Leray projection, scaled to RMS A. Fourier pseudospectral RK4, strict 2/3 cutoff, samples 0.05, t=0..4. Fixed window χ=exp(-((sqrt(x²+y²)-R)²+z²)/0.8²), projected to resolved modes; not a material tracker. Pressure from rotational Poisson solve, p=Bernoulli pressure-e with zero mean. Galerkin and quadrature local balance remainder explicitly recorded. Spectral truncation of the window can introduce tiny negative lobes; positivity statement applies to the continuum window.

| A | N | first influx time | next outflux time | E(4)/E0 | E_B(4)/E_B0 | positive ∫J_B/E_B0 |
|---|---|---|---|---|---|---|
|0.5|24|none by 4|—|0.293619|0.062329|0|
|1|24|3.044458|—|0.291968|0.032804|0.013895|
|2|24|1.414835|3.293731|0.287978|0.109665|0.241844|
|1|32|3.045152|—|0.291953|0.032762|0.013862|

Integrated contributions at t=4, normalized by E_B0 (outgoing flux negative; dissipation listed positive):
| A,N | transport | pressure | diffusion | dissipation | remainder |
|---|---|---|---|---|---|
|0.5,24|-0.767842|0.461259|-0.028490|0.602867|0.000129|
|1,24|-1.190209|0.650501|-0.008522|0.418918|0.000293|
|2,24|-1.123093|0.593857|0.007871|0.367256|0.000578|
|1,32|-1.189671|0.650360|-0.008600|0.418980|0.000004|

Time-integrated local balance relative residual (including Galerkin remainder): 0.000141,0.000530,0.002846,0.000538 respectively. Reference first influx time differs by about 0.023% between 24 and 32. Strong-amplitude case not yet resolution-validated. Positive flux need not imply local energy growth if dissipation dominates. A fixed window can be replenished by motion of coherent structures, so these results do not establish replenishment of the same material vortex. No universal oscillation, lifetime, or global regularity conclusion.

## Prior toroidal clock results

Reference spectral reversal (cut |k|≤2) t=0.6764, translation-optimized template correlation ~0.5 at t=7.71, T99=25.38. These are distinct from the fixed-window spatial reversals above. Prior integrated G_A,G_S,G_ν to t=8 for A=0.5,1,2 at N=24: (-.118532,.027693,-.363605),(-.259042,.066935,-.317739),(-.478338,.060269,-.150549). Geometry changes faster under stronger excitation, while global energy decay is similar within the tested range.

Next: advect a smooth material marker with independently monitored scalar transport errors; repeat at 48³ and strong amplitude; compare pressure/diffusion transfer, geometry, multiple cycles, and domain size. Seek quantitative cumulative control of stretching, rather than infer regularity from energy decay. No schedule modification or main merge.
