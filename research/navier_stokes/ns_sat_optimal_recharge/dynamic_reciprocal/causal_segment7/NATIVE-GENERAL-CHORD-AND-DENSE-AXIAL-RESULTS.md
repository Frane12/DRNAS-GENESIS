# General 3D chord decomposition, four native fields and completed dense axial controls
[Chord audit 51853219471](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51853219471), 4/4 successful actual native fields with u and material pair hashes verified (three physical file SHA pins). Exact modal linear chord averages from full pressure (all generated 2K modes), independent endpoint acceleration, nonlinear GL32/64/128 direct Fourier sums. Chord interior is not assumed material. Floating point quadrature, not a continuum certificate.

| t / grid | b²/2 | a=K0_nn | −V | −Var/2 | −dev/3 | −2shear/3 | +Ω | −angle² | b′ |
|--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 0.58600 / N192 | 0.8339487865 | 1.229770358 | -0.003413175428 | -0.9349309652 | -9.088032166e-31 | -9.557530137e-31 | 5.649714385e-31 | -8.702560927e-31 | 1.125375004 |
| 0.59150 / N192 | 0.8419456226 | 1.208894066 | -0.003442208221 | -0.9264992133 | -1.129344347e-30 | -8.906774577e-31 | 6.959060391e-31 | -8.741917189e-31 | 1.120898267 |
| 0.72625 / N192 | 0.4286852229 | 0.6112597534 | 0.00003576488026 | -0.04599474064 | -0.05408942596 | -0.3327859545 | 0.6299339181 | -1.622937409 | -0.3858928706 |
| 0.75350 / N256 | 0.4361400685 | 0.6147955158 | 0.00003630553777 | -0.04539624369 | -0.05157830353 | -0.3080098754 | 0.6327542756 | -1.483303839 | -0.2045620958 |

| t | b | K_nn | raw pressure | critical pressure | S′ | H | H′ |
|--|--:|--:|--:|--:|--:|--:|--:|
| 0.58600 | 1.291471089 | -0.5391093940 | 0.2702496118 | 0.3681272534 | 83.56696048 | 2.984755061 | 1.453872627 |
| 0.59150 | 1.297648352 | -0.5595507695 | -0.3556460670 | -0.4949115042 | 84.90327578 | 2.992697163 | 1.434552266 |
| 0.72625 | -0.9259430036 | 0.3796383276 | not logged | -0.9905066394 | 0.4324746301 | 3.408592279 | 6.089953193 |
| 0.75350 | -0.9339593872 | 0.4064253003 | not logged | -1.341601331 | -0.9877172925 | 3.580337794 | 6.522453204 |

Exact modal mean s vs endpoint max error 2.45e−15, mean Dn ≤5.89e−16, pressure mean vs endpoint ≤1.12e−15, visc mean ≤6.08e−18; direct linear chord b′ agreement ≤1.12e−15. General GL128 b′ vs direct max5.56e−13; Poisson trace max1.66e−12. Native trace b′ comparison ≤2.54e−13 (expansion pre uses exactly embedded same input N256 trace). Native axial geometry angle, vorticity, dev and shear all ~1e−30; pressure sign changes yet b′>0 and H,H′,S′>0. Expansion b<0 and b′<0, angle term dominates yet weakens; Ω>0 and off-axis shear remain nonzero. S′ changes sign with H,H′>0. This distinguishes b′ from critical stock derivative and pressure production. No universal brake or D3 debit.

## Dense axial raw pressure forecast: independent space and time controls
[Run 51840558588](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51840558588), 3/3 success. True temporal half vs quarter dt6.25e−5/3.125e−5 (same exact .5615 parent) reaches target .592; N224 dt6.25e−5 independently embeds same parent and stops wall_budget .58925 AFTER both events, not physical stop. Every lane agrees numerical rawRate bracket [.587625,.58775] and rawPressure bracket [.58825,.588375]. Frozen rawPressure forecast point .5882951840697401 inside bracket; no refit.

| lane | rawRate lo/hi | rawPressure lo/hi | interpolated pressure zero (numerical) | terminal reason |
|--|--|--|--:|--|
| temporal-N192-half | 0.01395952417 / -0.0002851166788 | 0.01390089882 / -0.0003288112275 | 0.5883721115783 | target 0.592 |
| temporal-N192-quarter | 0.01395952417 / -0.0002851166855 | 0.01390089881 / -0.0003288112188 | 0.5883721115784 | target 0.592 |
| spatial-N224-half | 0.01395569234 / -0.0002889884051 | 0.01389785029 / -0.0003318932487 | 0.5883720845113 | wall_budget 0.58925 |

24 common temporal rows: max absolute rawPressure difference2.20e−11, rawRate2.23e−11,S′3.77e−11,H4.85e−14,H′9.58e−14,Db7.48e−13. 21 common spatial rows: rawPressure3.325e−6,rawRate4.375e−6,S′4.368e−6,H6.62e−12,H′1.183e−10,Db1.357e−7. All H,H′,S′ positive through accepted rows. Numerical convergence, not a rigorous continuous event-time enclosure. Native holdpoint/terminal hashes in JSON, including source archive checkpoint rows. Quarter artifact17875071105, spatial17874637993, half17874491936. No new simulation launched. 
