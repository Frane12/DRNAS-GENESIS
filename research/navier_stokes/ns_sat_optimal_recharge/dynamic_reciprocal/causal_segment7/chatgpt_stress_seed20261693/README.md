# Independent ChatGPT stress test — seed 20261693

**Status: numerical diagnostic only.** No continuum certificate, no claim of global regularity, and no claim that singularity occurs. The computation is on the periodic torus, not the CMI whole-space setting. This archive is separate from ongoing GENESIS/CORE/NEMESIS work and does not change any master inequality or spend the reserve 3/4 D3.

## Setup and evidence

Unforced 3D periodic incompressible Navier–Stokes on [0,2π]^3, ν=0.0002. The initial field has 22 listed wavevectors and their conjugates, randomized transverse complex coefficients, initial mean-square speed U=1 and sign chosen to make initial vortex stretching positive. Seed selection screened initial χ>1 and matched z>0; it did not inspect the future trajectory. This is a deliberately selected stress test, not a random blind sample. Full velocity dynamics uses rotational projected nonlinearity P_L(u×ω), strict componentwise 2/3 spectral truncation, and classical RK4 in float64. Diagnostics are evaluated on a padded grid (2N in early runs and 3N/2 later). Pressure is reconstructed by the periodic Poisson equation from the velocity gradient, not independently prescribed. The nonlinear logarithmic weight is evaluated by numerical quadrature.

## Diagnostic convention

`U=mean(|u|²)`, `Z=mean(|ω|²)`, `A=mean(|∇ω|²)`, `P=mean(ω·∇u·ω)`, `Y=P−νA`, `c=Z/U`, `χ=UY/(ν Z²)`. Define `ρ=|ω|²/Z`, `b=log(1+ρ)`, `B=mean(ρb)`, `Jb=mean(b ω·∇u·ω)/Z`, `Db=mean(b |∇ω|²)/Z`, `I=mean(|∇ρ|²/(1+ρ))`, `F=−mean(b ω·∇²p·ω)/Z`. The exact implemented diagnostics (not new proved identities) are

- `X=(Jb+ν Db+ν I/2−(Y/Z) B)/(ν c B)`;
- `z=F/(2ν² c² B)`, `H=max(z,0)+X²/2`;
- `ξ=max(1−1/χ,0)` when χ>1, otherwise zero; `S=ξ(X+H/5)`;
- `G1(χ)=χ−1−log(χ)` for χ>1, otherwise zero; `Ib=G1(χ(t))−G1(χ(0))+∫ 2ν c max(χ−1,0) dt`;
- `aug=Ib+S(t)−S(0)`. This is a signed diagnostic ledger, not the total physical energy or a demonstrated new dissipative inequality. The time integral is trapezoidal at the integration steps. No reset of Ib or S(0) at resolution changes.

## Main result

The sample history is a single *numerical continuation chain*, progressively lifted to larger Galerkin spaces. It is not a single fixed-resolution replay from t=0. No additional perturbations or normalization are added on continuation. Every run and its controls are in `results.json`; `primary_history.csv` carries 61 nonduplicated full diagnostic rows for the main chain.

| t | grid | Ib | S | aug | z |
|---:|---:|---:|---:|---:|---:|
| 0.30 | 48³ | 228.984 | 2603.197 | 1988.978 | 8678.427 |
| 0.60 | 48³ | 371.623 | 1968.017 | 1496.437 | 2752.502 |
| 0.90 | 64³ | 414.949 | 1326.087 | 897.834 | −1429.726 |
| 1.20 | 80³ | 392.376 | 1034.192 | 583.366 | −3735.541 |
| 1.50 | 96³ | 340.175 | 832.540 | 329.513 | −3945.638 |
| 1.70 | 144³ | 302.498 | 836.982 | 296.278 | −2376.750 |
| 1.80 | 144³ | 283.066 | 871.734 | 311.598 | −2513.908 |
| 2.00 | 160³ | 245.233 | 1016.075 | 418.106 | −3637.883 |
| 2.12 | 160³ | 223.218 | 1115.185 | 495.201 | −4841.983 |
| 2.30 | 160³ | 191.988 | 1263.469 | 612.255 | −6556.693 |

From 2.0 to 2.3 on 160³, Ib falls by 53.245, but S rises by 247.394 and the signed ledger increases by 194.149 (about 46.4% of its starting value). X rises from 96.112 to 107.777 while χ falls from 269.006 to 215.312. z is negative at all sampled points in this interval, so H is X²/2 at those samples. This is a diagnostic regeneration, not evidence that pressure literally generates no physical energy or that viscosity changes sign.

Local temporal control: at 2.12, same checkpoint and grid, dt=0.006 gives aug=495.2007223; dt=0.003 gives 495.2041957 (relative difference around 7.0e−6). The 160³ interval energy identity quadrature residual U(T)−U(2)+2ν∫Z is 9.64e−10. These are consistency checks, not interval enclosures.

Local spatial comparisons at 1.8: N=96,112,128,144 give aug=210.276,262.030,292.259,311.598. At 2.0, N=144 and 160 give 378.281 and 418.106 (9.5% difference using the larger value as reference). Hence the *magnitude* is not spatially converged. The first 192³ attempt on 2.0–2.3 was killed while other jobs ran; it had no result. A sequential retry is separate from this 160³ report; consult its addendum if present. The spectral `tail` column is a heuristic unweighted half-spectrum ratio, not a validated spectral truncation error or a continuation certificate. The 160³ final tail proxy is 8.26e−6.

## Reproduction

`python replay.py --workdir /path/to/empty/directory --through 2.3` rebuilds the recorded main chain using the exact archived source text, with only hardcoded temporary output paths relocated. `--controls` also runs final local controls sequentially; 192³ requires substantial memory. Earlier controls are documented by raw log records and the scripts in `sources.json`. Software versions are recorded there. FFT/platform differences need not be bitwise identical. The full primary evolution has not been independently replayed from t=0 at 160³/192³. Binary local spectral checkpoints are not uploaded; reproduce them from the archived sources and recipe. No validated H4 or interval arithmetic is claimed.

## Next test

Independently replay from the same analytic seed at 160³/192³ (and higher if needed), refine dt, follow far beyond this local window without restarting cumulative memory, track the actual coupled pressure and X production. Quantify the net regenerative cost and avoid inferring a universal arrest from local monotonic signals. The unweighted cumulative closure remains open.
