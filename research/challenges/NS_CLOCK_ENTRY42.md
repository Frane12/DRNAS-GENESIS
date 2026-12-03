# CLOCK-ENTRY42: matching-profile entry experiment (+8)

Parent: CLOCK-EXPOSURE41 (PR #187, ae3636bf8ce062eb62f9b9762b0dbc451ca424c7).
Source: DRNAS_CLOCK38_kompletna_analiza.pdf, pp. 4–7.
Use the Gaussian vector-potential profile with sigma=27/20, amplitude +8 and nu=1/4. The Fourier coefficient of its periodization is obtained by the Gaussian transform and shifted sine/cosine modes, then the curl multiplier; no replacement by FLUX33. Use physical box volume in E, Z, P, D. The threshold K=2^22*pi^2*nu^4/27 is an R3 criterion, not a torus theorem. Its ratio is reported as a diagnostic only.

Numerical route: rotational projected velocity formulation, strict 2/3 spectral mask, RK4 with diffusion and velocity-dependent caps. Record E, Z, P, D, signed log F rate and weighted positive local net stretching. Replay the integrated determinant and signed density identities independently. Record near-cutoff enstrophy, divergence, first sampled crossing, and periodic Fourier coefficients at crossing and final time. These checks are diagnostics; no roundoff, time interpolation, omitted modes or R3 reconstruction bounds are certified. Compare two resolutions on L=12 and one larger box. Final time 3.0; if not below one report the actual minimum. No crossing assumption, no proof promotion.

## Conditional whole-space error bootstrap

Let U be a smooth solenoidal finite-energy reconstruction on R3, with residual r=U_t+P_Leray((U.grad)U)-nu*Delta U, and e=u-U. Set X=||e||_H1, Y=||(I-Delta)e||_2. On R3 Fourier Cauchy-Schwarz gives ||e||_infty <= Y/sqrt(8*pi) < Y/5. Testing the error equation against (I-Delta)e yields
```
(1/2)(X^2)' + nu(Y^2-X^2) <= (M X + R)Y + X Y^2/5
M >= ||U||_infty + ||grad U||_infty; R >= ||r||_2
```
for rigorous upper bounds over the complete slab. For X <= 5nu/2 absorb the nonlinear term and use Young's inequality to obtain
```
y'= (X^2)' <= A y + B, A=2nu+2M^2/nu, B=2R^2/nu.
```
If Ah<1, an upper bound on the entire slab of length h is (y0+Bh)/(1-Ah), using exp(Ah)<=1/(1-Ah). Accept only if strictly below (5nu/2)^2. With certified initial error and validated M,R, iterate and apply H1 continuation; if ||e||_H1<=eps, both endpoint L2 and curl error are <=eps. Then CLOCK38's strict endpoint criterion may be checked with outward norm bounds. This is a conservative conditional sufficient estimate, not a necessary condition. It may fail even when the solution is smooth. Periodic samples are never inputs to the rigorous gate. Actual R3 reconstruction (for example curl of a smooth compact cutoff of a periodic potential), initial error, residual norms across every slab, and omitted-domain errors remain to be constructed and verified. Only synthetic rational acceptance and rejection fixtures are implemented; no actual R3 certificate or NHC registration.

Local pilot: 32^3, L=12, T=.2, all seven synthetic arithmetic fixtures passed; initial ratio 618.7012333940298, final 361.1971422883081. CI will exercise four native finite decisions and longer numerical runs. No new schedule, parent branch not merged. Strong profile and universal regularity remain UNKNOWN.
