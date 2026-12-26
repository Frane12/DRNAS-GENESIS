Archive SHA256: b8c0f32c0c76dea79345cf3052a7713e459b0e164ac5134d9c2fdcae9e214ba7

# NEMESIS targeted ratio audit — periodic, not a regularity result
The input is the analytical HANDOVER seed u=(cos 2y,0,cos x+.1 sin(x+2y))
on the physical cube [0,2π)^3, optionally with ε(cos z,sin x,cos y), ε=.025.
Both are divergence-free. 2.5D is solved with the same full incompressible
3D Galerkin code as the real z-dependent perturbation. No NS forcing.
Evolution is projected Leray rotational form (u×ω), classical RK4, strict
componentwise box |k_i|≤floor((N−1)/3), with common diagnostic times
.004*i up to .04 and .04*i thereafter. β=1.03 changes only ν=β(4/345)
to start R below one; initial pressure vanishes identically in the 2.5D
seed. Equal periodic Fourier modes across grids; no random data.

Notation: E=mean|u|²/2, Z=mean|ω|²/2, D=ν mean|∇ω|², P=mean ω·Sω,
H=P−D, R=P/D, U=P′−R D′=D R′. X,Y,I,L and W are defined in ratio.py.
At ν=4/345 exact values are P=D=.1, P′=6889/6900,
D′=(4/345)(149/345), U=472957/476100; 149/345 by itself is the
unscaled gradient-stock time derivative. P′ is stretch minus pressure
Hessian contraction −2νX−4νY.
D′=2ν(X+Y−I)−2ν²L. The density tr(A²) drives −Δp; numerical material
P′,D′ are compared with independent Eulerian full RHS differentiation.
At each recorded time the identities X+2Y+4W=0 and
mean[(ω⊗ω+4S²):Hp]+2 mean[|S|² tr(A²)]=0 are independently checked.
These are snapshot identities of the smooth field, not evidence that the
full frozen RHS equals the actual evolved (Galerkin) derivative. Projected
P′,D′,U retained explicitly. For physical means with up to 4 factors,
the same Fourier field is resampled to Npad >4K; rejected if leakage
outside the known retained box >2e−13. Direct finite differences use
saved scalar samples, not time advancement or a certified error.
Reported R=1 times are linearly interpolated in explicit brackets.
Column high_enstrophy_fraction is a radial marker >0.8K on one-sided spectrum
(without accounting multiplicities in kz>0). In the 2.5D lanes all
appreciable coefficients have kz=0, so no change; for 3D, it is only a
high-mode indicator, not an exact full Parseval fraction.
Small periodic finite-grid tests only; neither observation nor
floating-point closure checks are claims on all initial data or R³.

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0; choose one allowed CPU.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 0 python ratio.py --n 24 --dt .004 --T 3 --out n24-dt.004-e0.csv
Grid refinement: --n 16 and --n 32; time refinement --n 24 --dt .002.
3D perturbation: --eps .025, N=24 and N=32 at .004.
python summarize.py > summary.json

## Completed targeted result
All six lanes completed T=3 with 85 common recorded states. N32 bracket
[0,.004] upward R=1 crossings: unperturbed .003023146051539197, U=.99198753;
3D .003034386094539907, U=.99199638. N32 R maxima sampled at .76
(4.90219234 / 4.90168541); R(3)=1.042381914 / 1.042865310 and U(3)
=−.871237259 / −.873236120. Active intervals remain right-censored.
The N16 downcross at 2.87987 is not reproduced at either finer grid,
and N16 high-mode marker is 61.6%. N24→32 marker falls 21.9%→2.84%.
Max projected/full discrepancy in U: ~.183/.186 N24 and .000862/.001412
N32 (base/perturbation). Actual spatial U differences remain substantial
(~.19); resolve those before claiming quantitatively decisive late
mechanism. The only tested timestep pair was base N24: max |ΔR| 5.67e−12,
|ΔU| 1.89e−12, 0.004→0.002. This cannot compensate for spatial truncation.
At T3 the genuine 3D integrated pressure term is positive +.002797
while U<0; that observed late braking does not mean pressure universally
brakes or is negligible outside this perturbation.
