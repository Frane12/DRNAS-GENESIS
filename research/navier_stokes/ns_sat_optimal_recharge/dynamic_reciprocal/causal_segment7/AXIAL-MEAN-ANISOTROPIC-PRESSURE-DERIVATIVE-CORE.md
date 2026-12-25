# Exact axial anisotropic pressure mean can increase (actual full periodic NS)

All 40 prior strict actual symmetry-qualified fields (fixed catalog, not blind independent sample) reconstructed from their exact rational Fourier coefficients. For true axial material segment endpoints initially (0,0,0),(π/2,0,0), axial velocity U, s=∂₁U, C=K⁰₁₁, length ρ, a=ρ⁻¹∫C, Reynolds derivative:
 a′ = avg(∂t C)+avg(U∂₁C)+Cov(s,C)
     = avg(∂t C)+[UC]_ends/ρ−a[U]_ends/ρ.
Every term calculated exactly as finite polynomial in 1/π via exact quarter-turn Fourier integral, rational Machin π bounds. Full raw N modes, pressure through −div N, fully projected NS tangent, pressure_t via cross nonlinear convolution with NS tangent; ν terms included. Reflection symmetry preserves the axis while solution smooth. Exact endpoint identity and independent earlier chord identity for a matched EVERY selected row. No assumed weakening, no pointwise or all-time conclusion.

40 prior strict fields, ν=.001: 
- a>0 40.
- Eulerian pressure_t mean +38, −2.
- axial material transport term −40.
- covariance term +40.
- Eulerian+transport (material pressure derivative mean) +2, −38.
- actual a′ +2, −38, no zero or uncertain signs.
Broader deterministic sample (200 candidate choices, filtering actual H>0,b>0), 19 additional eligible fields. Joint 59 rows: 7 a>0,a′>0, 48 a>0,a′<0 (4 others outside positive-a condition). 5 of positive a′ also pass strict pressure and compression-support conditions. One positive a′ despite negative Eulerian component. No positive a′ with negative material mean in finite panel (NOT universal UNSAT). Native CORE0.1.2 7/7 verified, 6 model certificates checked clausewise and rational recomputation, 1 DRUP finite UNSAT, no CDCL fallback.

## Exact fixed field continuum viscosity witness
abc=(2,−2,2,2), h=3, with the original reflection-equivariant full 3D finite Fourier field (source axial_reflection_recharge_core.py). Physical ν=.001 example:
 H=47181/16000>0, relative axial velocity q=−1, pressure relative acceleration qp=−114/5, Δu endpoint difference −1. Both pressure and viscosity feed B′ in both original full and soft stocks by selection. a=91/12+168/(5π)>0; exact a′≈13.7907101709. Eulerian +23.9000970808, transport −11.6620349435, covariance +1.5526480336, all true signed terms not independent dissipation.

More strongly, for ANY 0<ν<νcrit=16/273, H>0 on the SAME fixed initial field:
 a′(ν)=−28/5+(365500741/9189180)/π+336/(5π²)+ν[−209/6−692/(5π)].
This affine ν relation is exact from complete NS tangent. Machin endpoint enclosures at ν=0 and νcrit give a′ >9 at both, hence >9 on entire interval. Relative q′=−114/5−ν, b>0,b′>0 all such ν. Bp independent of ν, Bν proportional to ν with positive coefficient verified in prior row, so both stocks undergo strict positive initial physical feed. Actual full unforced NS local smooth existence and strict continuity guarantee a nonzero initial time interval for each fixed allowed ν (length not claimed uniform). No reset or imposed forcing. Periodic actual full 3D, no R³ or unlimited reactivation claim.

Broad strongest a′ row abc=(2,−3,0,3),h=1,ν=.001,H=1441/3200, q=−1, a≈4.11648,a′≈52.95883. This broader row does NOT have qp<0 or positive b′; do not conflate. An actual row with negative Eulerian pressure change but positive net a′: abc=(0,0,−1,1),h=−3,ν=.001,H=11629/16000, a≈.63150,a′≈5.59975, Eulerian−.50533, transport+4.97327, covariance+1.13181. Here qp positive, not selected pressure-support conjunction. A broader positive a′ with qp<0,b′>0,B′>0: abc=(2,1,1,−3),h=2,ν=.001,H=5837/4000,a≈6.2980,a′≈3.8268.

Full source and selected row exact polynomial values in this file and companion JSON. Immutable native CNF, certificates, and all 59 exact rows artifact: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51830932577/artifacts/17866261034 SHA256 766106ed2f02cc6125c3139241ccb38d46fdf44698f210219c2a9931994ffb63. No universal axial pressure decay, no cumulative bound, ¾D3 undisturbed.
