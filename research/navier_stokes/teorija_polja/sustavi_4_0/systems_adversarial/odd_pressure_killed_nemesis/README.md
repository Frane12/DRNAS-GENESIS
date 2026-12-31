# NEMESIS — independent actual periodic killed-history odd pressure test

Baseline aa926eceebaa65296b47746014a9a45ec32f6995; equations (3),(6), O1–O7 from MIDDLE_CORE_ODD_PRESSURE_BLOCK_KILLED_HISTORY_GAP.md and joint history. **NUMERICAL ONLY; GLOBAL REGULARITY OPEN; ¾D₃ untouched.**

## Actual full field, not a proxy
On the 2π-periodic cube, u(t,x,y,z)=a(t)(sin y,sin x,0), a=2.2 exp(-0.07t). Its exact convection is a²(sin x cos y,sin y cos x,0)=-∇p, p=a² cos x cos y, ν=.07. Thus the full unforced PDE is satisfied identically. q=tr(A²)=2a² cos x cos y and receiver G=2|S|²=a²(cos x+cos y)². All scalar quantities independent of z, so reducing the passive test to 2D preserves the true three-dimensional periodic equation and normalized cell integral.

History [0,1], receiver [.25,1], K=1.5, Λ=3, V=Λ(1-r²/K²)_+²; F=(r−K)_+³/r². Actual q and pressure supplied analytically; no independently prescribed source. Use P=-∇F(u)·∇p, D=ν Hess F(u)[∇u,∇u], with zero values below K. Here D≥0. VF=0. Solve actual scalar killed adjoint with zero terminal data and source G on receiver. Central grid transport is skew-adjoint for this exact drift, periodic five-point diffusion symmetric, V multiplication. RK4 backward with fixed receiver boundary; independent forward solves (∂t+u·∇−νΔ+V) f=P−D from actual F(0). Simpson integrates contractions on receiver/source intervals. All integrals normalized by cube volume, so dimensional absolute constants from the R³ theorem are not applied.

The identity is H=initial+Pwork−Dwork. The source solution may differ from actual F by finite spatial truncation, so also report forward field L² error separately. No assumed vanishing initial term: K<||u(0)||∞.

| N | dt | actual identity residual | independent forward/adjoint residual | forward field L² error |
|---:|---:|---:|---:|---:|
|24|.005|.0131238713711|2.0942e-9|.00570783722|
|24|.0025|.0131238692945|8.9739e-10|.00570783719|
|48|.0025|.00330560536730|5.7988e-10|.00132369315|
|96|.00125|.000828862283268|−1.4943e-11|.000335110957|

The main identity residual decreases roughly 4x per spatial doubling and is not time-dominated; it is **REFINE** for continuum verification, not exact numerical zero. Forward/adjoint consistency and mass residual (~7.64e-14 finest) are much smaller. Min Z across all grids = 0 including zero terminal; all sampled Z nonnegative. At finest: H=.142864161325, initial=.493811639759, Pwork=−.285438617985, Dwork=.066337722732, cumulative receiver mass=3.327402538260, killed mass=.365664600607, mass Z(0)=2.961737937653.

## Actual periodic near/far and odd source
For ℓ=.8<π, local ball kernel is Euclidean, whereas the remainder is **full periodic Green remainder**, not a second Euclidean full-space field. Every q Fourier mode has |k|=√2; hence d_ℓ=−∇p(1−sinc(√2ℓ)) exactly by spherical averaging. The far component is full −∇p minus this same vector. Finest contractions near −.0571130675783, far −.228325550407, sum −.285438617985. No sign assumed.

Independent direct opposite-point angular integration of equation (6) at t=.43, (x,y)=(.63,1.11) using 64 radial midpoints and 64/256/1024/4096 Fibonacci sphere angles, both rotations 0 and .73 radians. Exact expected vector (.238877449653,.659950973578,0). Absolute vector errors for 64 angles 0.00193/0.00205, 4096 angles 5.60e-6/6.24e-6. Intermediate errors are nonmonotone (retained), and fixed radial quadrature remains; separate from time-space identity.

## Limitations
Single exact full periodic solution, independent of z (2D3C with w=0); decaying, no enstrophy-doubling block. This path can check the killed identity and local opposite-point source with the true pressure; it **cannot** establish R³ Nash/Sobolev gap constants, the late block necessity, O6/O7 closure, or a bound on universal regeneration. No representation of arbitrary unbounded initial data or claimed R³ blowup. Analytic q sign and pressure decomposition verified without fabricated field. Attachment referenced through CORE source and independent identity; raw attachment file not materialized/re-read for this numerical run.

Reproduction: node reproduce.mjs, compare results.json. All computations here used JS float64; no dependencies, no file writes during execution. **¾D₃ unused; A/B and GLOBAL REGULARITY OPEN.**
