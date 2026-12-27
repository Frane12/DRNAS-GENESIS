# EXTREME RECORD CLOSURE — low-positive-viscosity rank3 audit

Scope: existing genuine rank3 low ν=67/116700 primary and half-step lane, E0=221, Z0=966, W0=213486. No DNS newly run. Existing N192 trajectories stop at the prospective dissipation-tail gate shortly beyond .10; .10 is the last accepted sampled state, not a shutdown or proof of singularity. Verified low-half NPZ artifact 17758674033 ZIP SHA-256 2092bd0bc5eceb7451f451804c03c9bf7c801eb6e09bcb7e6910771f2081aa16, accepted checkpoint .10 SHA-256 dbf17a9b53659526fe21c055d7b86efa5a871b2e526f7e2595fb29f31a9274ca. Low-primary archive 17756239718. No new unrelated trajectory or new refinement. Jobs in run 51560502340 all completed; visc-half artifact now exists but outside current low-only scope.

## Chronological action and endpoint test

Z=‖ω‖², H=P-D=Z′/2, W=EZ, K=H-νZ²/(2E), k=K/Z² on advancing product records, rho=log(Mp/W0). Fixed a=fν/E0 with f=16,256; h=(k-a(1+rho))_+. Extreme action rate is Z*k*h (NOT Z*h²), because d rho/dt=2K/Z. Energy depletion factor E0/E=.1 endpoint 1.00034417316. At .05 k=.00348286642, at .06 .00356424603, then decreases to .00291152930 at .10 even as K grows. Positive H′ persists and increases.

Sparse sample trapezoid in rho on 0→.10 yields total .00110156732, extreme16 .00107942758, extreme256 .00077857966 (97.99% and 70.68% of sparse total). **Do not treat as accurate integrated action:** energy-CS lower bound below exceeds sparse quadrature due to unresolved initial integration. The accepted full-stage J(H₊²/Z³)=.00121034585. For .05→.10, rho and time trapezoids give .000885546 and .000884245 total product action versus full-stage ΔJ=.000887730317. Approximate extreme16=.000868953 (rho) / .000867648 (time); extreme256=.000620055/.000618699. Between-sample record participation is not certified, so both estimators are diagnostic. Primary/half endpoint quantities agree tightly; early 0→.05 shared N48 checkpoint, not an independent time-halved initial trajectory.

A more robust exact implication independent of sparse quadrature: take first arrival at Wtarget=W(.10) on a smooth exact trajectory. Then rho*=log(Wtarget/W0)≈.7693484624 and cost c*≤c_obs=E0−E(.10)≈.07603609784. Thus Cauchy-Schwarz for product-record action gives Jp(first arrival)≥ν rho*²/(4c_obs)≈.001117301327. Moderate action ≤a/2(rho*+rho*²/2). At f16 this cap=.000022139732 and the extreme remainder ≥.001095161595; f256 cap=.000354235713 and extreme ≥.000763065615. Endpoint numbers are approximate inputs to an exact conditional property, not interval-certified continuum statements. First-arrival avoids any assumption that the sampled last endpoint equals the maximum over preceding time. Numerical sparse total smaller than this lower bound confirms early underintegration. Never add endpoint lower bounds to other action amounts; they refer to same budget.

## Signed H′ and exact normalized derivative

H′=P′_strain+P′_pressure+P′_visc−D′. Pressure contribution from +15065.54 (.05) to +1986.90 (.10), viscosity P′−61.53→−499.33, −D′−111.28→−1091.83, H′ +114778→+205159. Negative-part/positive-part ratio 0.1503%→0.7696%. Pressure is still **positive**; there is no verified delayed physical dominance on this trajectory.
Exactly k′=H′/Z²−4H²/Z³−νγ/(2E), γ=νZ/E. At .10 split strain .047070766, pressure .00045674553, viscous P′−.00011478599, −D′−.00025098932, record normalization −.07078483682, depletion −7.04276e−9. k′−.02362310767; h′16−.02412792375 and h′256−.03170016496. Normalized efficiency falls primarily by quadratic normalization, not raw viscous damping. Raw H′>0 and W rising.

## Shifted same-field masks at accepted .10 checkpoint

Read-only diagnostic of all coupled pressure/velocity/vorticity from this one state, ambient padded 256³ spatial mean quadrature. Discontinuous spatial masks make grid quadrature not a certified continuum integral. N=Z here conditional on sampled ascending record, no claim of hidden record exclusion; ell_a=2ν²N/E+4νaN(1+rho), ell_a′ differentiated with actual sampled rho′, gamma. Script shift-readout.py derives pressure via full unprojected Lamb Poisson. It evaluates exact interior terms and positive cutoff and normalization sinks; interface diffusion remains nonnegative and unmeasured, so interior-minus-sinks is an instantaneous upper expression rather than measured S′. The two thresholds are alternative diagnostics, not additive dissipation budgets.

|factor|16|256|
|---|---:|---:|
|ell_a|.0003584804101|.005642331755|
|B_a volume|.99999934435|.99998486042|
|S_B,a|.105347661016|.105345127665|
|S_C,a|.191023311914|.191020778535|
|raw source Qχ_B/N²|1.509158581665|1.509127864056|
|raw Qη_C/N²|2.936227667202|2.936196885268|
|θ0 interior−sinks|−1.05090495765|−1.05092228252|
|θ1 interior−sinks|−1.70584537957|−1.70586276914|
|retained original mismatch/Z²|45.8705638513|45.8705638513|
|S_B,a/(4ν)|45.8734031364|45.8722999944|
|actual h|.002837985673|.001734831308|
|upper h from stock−mismatch|.002839285104|.001736143045|
|actual extreme rate Z*k*h|.017233826974|.010534860299|
|upper extreme rate|.017241717840|.010542825896|
|E S_C,a²|8.06149460846|8.06128078443|
|weighted raw +2ES_C Q|247.82717116|247.82128638|
|weighted record sink 4rho′ E S_C²|391.63102069|391.62063302|
|weighted energy sink 5γ E S_C²|.21847264018|.21846684538|
|weighted cutoff sink|.00027411676|.00433988659|
|weighted derivative upper|−144.02259629|−144.02215338|

Masks nearly whole sampled domain; raw source positive. Negative derivative upper is dominated by normalization, not energy depletion. The two stocks are extremely loose if mismatch omitted; keeping existing mismatch once gives tight high remainder bound. The extra shift changes primarily the moderate debt. No common universal signed temporal bound established.

## Stable local expanded remainder (independent readout)

Before summation cancel large local |L|² terms against original mismatch. Let L=u×ω, c=−Δu−(Z/2E)u, g=c−L/(2ν), B original, B_a shifted. The high remainder numerator
∫Ba (c·L−ν|c|²−ell_a r²/(4ν)) − ν∫(B\\Ba)|g|² − d0(1−f_B).
Direct same-field calculation (expanded-readout.py):
- f16: raw 12351.2166570942−removed mismatch .0001652789914−outside debit0 gives numerator12351.2164918152, normalized .00283928510384331.
- f256: raw7552.47611045508−removed mismatch .05434568659567 gives7552.42176476849, normalized .00173614304541250.
- Original mismatch directly recomputed 199542224.1895867; H direct12671.13942295238. Expanded/subtractive routes agree 1.14e−14 and −7.63e−15 normal absolute. No subtraction of O(1/ν) raw L² in expanded local route.
 
This is a numerical verification of exact local rearrangement, not a time-integrated proof. In particular no guarantee of future recharge obstruction, no attempted inference of global regularity from sampled decline, no double spending of original mismatch. Full signed moving boundary evolution remains analytic open obligation beyond finite samples.
