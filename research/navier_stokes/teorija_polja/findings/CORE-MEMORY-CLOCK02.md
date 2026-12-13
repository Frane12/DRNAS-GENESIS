# MEMORY-CLOCK02 — signed geometric memory and resolved renewal
13.12.2026 — R³ OPEN. Unforced smooth incompressible NS, fixed orthogonal radial Fourier split v=P_{<K}u, w=P_{>=K}u, eta=curl v, zeta=curl w. Norms on R³ or consistently normalized T³. Z_H=||zeta||₂²/2, Z=||curl u||₂²/2, E=||u||₂²/2, Q_H=||grad zeta||₂², P_HHH=∫ zetaᵀ S_w zeta, C=∫|-4 det S_w|, gamma=P_HHH/C (0 when C=0). Energy E'=-2νZ.

## Exact transfer
Z_H'=P_HHH+J_H-νQ_H. Orthogonality and divergence-free transport give J_H=J1+J2+J3+J4:
- J1=∫ zeta·[(zeta·∇)v]
- J2=∫ zeta·[(eta·∇)w]
- J3=-∫ zeta·[(w·∇)eta]
- J4=∫ zeta·P_{>=K}curl[-(v·∇)v].
The pressure disappears only in this solenoidal pairing; not from the full PDE. J4 is supported in K<=|k|<2K. No absolute signs in the identity.
Using ||∇w||₂=||zeta||₂ and ||w||₂<=||zeta||₂/K:
|J_H|<=A_H Z_H+sqrt(2 Z_H)L_H,
A_H=2(||S_v||∞,op+||eta||∞+||∇eta||∞,op/K),
L_H=||P_{>=K}curl[-(v·∇)v]||₂.
Use conservative Fourier L1 norm bounds for S_v, eta, ∇eta, not sampled maxima. With normalized periodic Fourier coefficients, these are respectively sum |k||vhat|/sqrt(2), sum |etahat|, sum |k||etahat|; triangle inequality with Frobenius norm. R³ integrals use consistent Fourier normalization. The L_H term is resolved low-low source, not a universal bound independent of solution.

## Conditional memory comparison
For theta in (0,1), g in (0,1], assume on a smooth prefix gC<=theta νQ_H (e.g. MINIMAL06 determinant threshold on R³ with a valid Sobolev constant). Define c=2(1-theta)νK², H_g=P_HHH-gC. For δ>0,
Z_H'+(c-A_H-δ)Z_H <= H_g+L_H²/(2δ).
With Λ=c-A_H-δ and integrating factor exp(-∫Λ), retain signed H_g; Λ may be negative and is not an unconditional damping rate. In energy clock dμ=Z dt=-dE/(2ν), the forcing is (H_g+L_H²/(2δ))/Z where Z>0. At Z=0 use the original time formulation. For fixed c and a previously justified absolute renewal reserve B with B'<=-|J_H|, the alternative memory comparison uses R_B=∫exp(-c(t-s))(-B'(s))ds<=B(a)-B(t); this is not the same kernel as variable Λ. Take minimum of separately valid upper bounds. The diagnostic weighted clock D_eff=∫gamma_+^4 (Z_H/Z)(Z_H/(Z_H+B))² Z dt is from COMPOSITE02; threshold requires actual constants and uniform bounds. Small D_eff alone proves nothing.

## Fresh CORE results (verified job logs)
COMPOSITE01 run 49150761526, reverse48 and holdout48 both T=4, E0=1. Reverse ν=.002: Efinal=.1727458306913, Zmax=78.3127817966, energy prefix defect 4.79415e-7, K8 D_gamma=.0866192456952, J_abs=157.943708806, positive net HHH budget=0. Holdout seed19373 ν=.01: Efinal=.1303742643231, Zmax=22.1515225853, energy prefix defect 1.11126e-6, K6 and K8 positive net HHH budget=0. Different seed and viscosity, not isolated viscosity experiment.
COMPOSITE02 run 49151157784 job 151198110327: N48 ν=.002 T=2 dt=.005, Zmax=78.3127817966 at 1.62, Efinal=.548371700313. For K2,4,6,8 D_gamma=(12.42386849,6.84845345,1.21290030,.075407256), D_eff_periodic=(1.75644726e-4,9.09224867e-7,1.14220011e-8,2.16450199e-10). Absolute reserve / measured J_abs ratios=(2115,1938,3249,6010), approx. Tail Z/Q fractions reported at peak .61752/.79727: resolution warning. Tiny weighted clock partly from huge reserve; no passage of continuum gate inferred. Earlier 24³/45-sample report is not independently reproduced in this commit; new CI audit provides reproducible traces.
Sources: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49150761526 ; https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49151157784 .
## Test contract
New CORE-MEMORY-CLOCK02 uses the existing full dealiased periodic Fourier-Galerkin integrator. Record J1..J4, J_H replay residual, A_H, L_H, bound slack, Λ with theta=.5 and δ=c/2, actual conditional premise gC<=theta νQ_H, signed memory and nonconditional net production. Include independent initial data and matched spatial/time grids; sample-based results only, no interval or global proof. If premise fails, do not claim dynamic comparison for that segment. No main PDF binary replaced.
