# MEMORY-CLOCK03 — symmetric cancellation and band-local renewal
13.12.2026. R³ OPEN. Continuation of CORE-MEMORY-CLOCK02. Smooth unforced solenoidal NS on smooth prefixes; fixed radial Fourier split, notation from MEMORY-CLOCK02.

## Exact cancellation
(eta·∇)w = ∇(eta·w) - (∇eta)^T w - eta×zeta (gradient convention (∇eta)_{ij}=∂_j eta_i).
Pairing with divergence-free zeta kills the gradient and cross product. Thus J2+J3=-2∫ zeta^T S_eta w, where S_eta=sym ∇eta. J_H=∫ zeta^T S_v zeta -2∫ zeta^T S_eta w + J4. No assumptions on the signs of J2 or J3.

Let s=max_x λmax(S_v), s_abs=||S_v||∞,op, b=||S_eta||∞,op, r=||w||₂/||zeta||₂≤1/K (r=0 if zeta=0). Set A_+=2s+4br, A_abs=2s_abs+4br. Low-low forcing L_H has support K≤|k|<2K, so |J4|≤L_H sqrt(2Z_buffer), Z_buffer=||P_[K,2K)zeta||₂²/2. Then J_H≤A_+ Z_H+L_H sqrt(2Z_buffer), |J_H|≤A_abs Z_H+L_H sqrt(2Z_buffer). On R³ use sup not max if necessary. The pure Fourier L1 bound is A_abs≤2Σ |k||vhat|/sqrt(2)+4r Σ |k||etahat|/sqrt(2), in normalized T³ convention; analogous integrals R³. Since |k|<K, this is no larger than old A_H=2Σ(|k||vhat|/sqrt(2)+|etahat|+|k||etahat|/K). Buffer restriction also never enlarges old forcing bound. These are trajectory-dependent bounds, not a closed a priori scalar system.

## Sharpen periodic norm estimates without pretending sample maxima are rigorous
For smooth real symmetric trigonometric tensor S(x), use sample maximum of λmax(S) on n³ uniform 2π-periodic grid plus (3π²/(2n²)) Σ |k|² ||S_hat(k)||_op, bounded by Frobenius norms. At global maximizing x*, choose maximizing unit vector e fixed; scalar e^T S(x)e has zero gradient there; Taylor to nearest grid gives inequality. For op norm apply same to both signs. For strain of solenoidal q, Frobenius amplitude |k||qhat|/sqrt(2). Take min with Fourier L1. Analytically valid in exact arithmetic on the represented periodic field; ordinary floating arithmetic does not give outward-rounded certificate. Not R³ constants.

## Dynamic comparison without arbitrary Young loss
If g C≤theta νQ_H, c=2(1-theta)νK², H_g=P_HHH-gC, then
Z_H'+(c-A_+)Z_H ≤ H_g+L_H sqrt(2Z_buffer).
Or keep exact signed J4 in place of its bound. Unlike MEMORY-CLOCK02, no arbitrary delta term. Integral comparison uses exp(-∫(c-A_+)) and signed H_g; premise is conditional, coefficient can be negative. If using a linear Young bound again, can optimize delta, but direct forcing keeps the smaller buffer. For diagnostic purposes record exact signed mixed Rayleigh quotient (J1+J2+J3)/Z_H; not a solution-independent a priori bound. Record premise pass rate, coefficient sign, absolute and one-sided slack, exact replay, buffer fraction; matched full periodic Fourier-Galerkin numerical tests, no continuum certificate.
Sources: MEMORY-CLOCK02 run https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49152471997. First two jobs: 3208 cut-time observations, max identity residual 9.2815e-14, zero sampled violations. Old/new integrated bound ratio up to 100.362 at nu=.05 K8; Lambda negative at every sampled point. New test choices use independent seeds, theta=.5,g=.1, fixed cuts. No change to binary PDF.
