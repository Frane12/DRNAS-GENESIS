# Same-state pressure split and direct C high-sector readout

No new evolution. Read verified source .10 N192 checkpoint b3ebb797... on padded256³ and verified last .11 N256 c4044b4f... on padded360³; exact full quadratic Lamb/Poisson pressure constructed from one velocity field. Padded sizes >4 cut, so polynomial global pressure integrals use alias-free quadrature (FP, not certified real arithmetic); discontinuous spatial masks only sampled. N=Z and L=log(Z/Z0), **enstrophy** advancing-record interpretation conditional on actual record (not verified between outputs). Distinguish from earlier product-record baseline: no extra negative d0 term.

## Physical signed pressure
P′pressure=−∫ω_i (∂_ij p) ω_j. Isotropic=−(1/3)∫|ω|² Δp, deviatoric=total−isotropic.
 
| quantity | .10 | .11 |
|---|---:|---:|
| isotropic | −3511.164653418 | −18088.206218250 |
| deviatoric | +5498.060182086 | +16066.924039178 |
| total | +1986.895528668 | −2021.282179072 |
| same-field replay vs logged residual | 3.09e−11 | 9.09e−13 |
| Qη_C,a pressure / Z², f16 | +0.748890911351 | +0.745418031748 |
| Qχ_B,a pressure / Z², f16 | +0.085829357055 | +0.139293385922 |

Magnitude of isotropic grows 5.1516×, deviatoric 2.9223×. Their signed sum reverses from positive to negative (−4008.1777 change). This is an actual pressure inhibition in enstrophy-production tangent, not imposed phenomenology. Yet pressure contribution to joint geometrical stock remains positive; pressure contributions across different observables cannot be conflated. P/D decreases 524.9876→388.0849, A/Z² increases .00968255490→.01204712940, D/Z² rises 5.55896468e−6→6.91651817e−6, P/Z² falls .00291838763→.00268419639. Raw H still rises. No full Q_eta,a dynamics inferred from pressure alone.

## Stable expanded direct ENSTROPHY high-sector cancellation

For a fixed f∈{16,256}, a=fν/E0, ell_a=2ν²Z/E+4νaZ(1+L), h=(H/Z²−a(1+L))_+. Use original B (unshifted cutoff), B_a⊂B, original mismatch ν∫_B|g|² once. With g=c−Lvec/(2ν), c=−Δu−(Z/(2E))u, Lvec=u×ω, the direct high remainder upper is
[∫_{B_a}(c·Lvec−ν|c|²−ell_a r²/(4ν))−ν∫_{B\\B_a}|g|²]/Z².
No product-record −d0 term. Equivalent to S_B,a/(4ν)−ν∫_B|g|²/Z², avoid subtracting two ~O(1/ν) stocks before summation. The same original mismatch is retained exactly once. Numerical pressure readouts and raw direct H are evaluated from the same state.

At .11 original mismatch=232251767.4426488, B r² fraction=.999999919466; stable expanded upper f16=.00259856979507862 versus h=.00259856970446093 (slack9.06177e−11), f256=.00141793722248917 versus h=.00141791717409875 (slack2.00484e−8). Stable/direct subtraction agree ≤1.67e−14 absolute. At .10 f16 upper=.00283927080065417 vs h=.00283927073482751; f256 upper=.00173591419867851 vs h=.00173590182176920. All are sampled same-state arithmetic consistency checks, not bounds on future times. Actual extreme rates Z*k*h (k=H/Z²) decline f16 .01724932522→.01642523307, f256 .01054606548→.00896247655; positive throughout.

Normalized S_B,a f16=.1053476610→.0956936800 (−9.164%), S_C,a=.1910233119→.1746356659 (−8.579%), E S_C,a² falls16.427%. However RAW ∫(χ_a)_+ increases16.392%, RAW ∫(η_a)_+ increases17.142%. Hence normalized decline cannot be called raw geometric quenching. The pressure P′ sign reversal is the physically distinct observed change. No claim that a universal signed cumulative bound follows.

Reproducibility: read-only pressure-split.py, .10/.11 JSON and endpoint ratios. Peak process RSS 1,758,724 KiB / 4,770,364 KiB respectively, no repeat evolution.
