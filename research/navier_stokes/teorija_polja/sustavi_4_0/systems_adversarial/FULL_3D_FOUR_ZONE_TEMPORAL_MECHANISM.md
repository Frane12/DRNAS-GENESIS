# Full 3D four-zone temporal mechanism: middle direction grows after net pressure export begins
2027-01-01. NUMERIČKI finite periodic full 3D Fourier Galerkin evolution; not continuum certification or global R³ result. One fluid, one actual path, no resets, all signs retained. ¾D₃ untouched. Uses full-field cover 1485e9ce, three-direction J ledger bf32d630, zonal Betchov flux 1348c4c9 and 7c3d0aa4. 

## Method, every point and every physical part
Initial field is the sign-reversed nonplanar four-carrier field −u from f86b8aa3 (same as 1485e9ce, NOT the previous +u particle path). ν=.01. E₀=1.75, Z₀=3.5. RK4, exact 2/3 spectral dealias velocity with K=(N−1)//3, canonical p independently reconstructed from stress on diagnostic 64³ (≥4K+1, full product frequencies). Initial soft material marker m₀=.25+.5 W₀(x)/max W₀, W=|ω|²; evolve m_t=−div(um) by the same spectral method, no imposed reset. Check actual marker residual D_t m on padded grid. Actual activity b=W/(W+Wref), Wref=7; use its actual derivative D_t b=2 Wref Y_act/(W+Wref)². Four zones in order (mb,m(1−b),(1−m)b,(1−m)(1−b)), covering every location with exact nonnegative partitions at measured nodes. They are SOFT retained/other active/inactive weights, not disjoint hard material parcels. Include actual D_t m and D_t b terms as zone recruitment, and derivative of each spectral gap mask. Three ordered principal S directions plus grouped collision region using smooth cutoff of 1485e9ce. Every tensor component uses full actual pressure, viscous directional term and intrinsic O² in J, and actual frame rate calculated independently from finite Galerkin D_t A and D_t ω.

Reproduce with full_3d_four_zones/global_zones.py:
```
python global_zones.py --N 32 --dt .005 --output N32.json
python global_zones.py --N 48 --dt .005 --output N48.json
python global_zones.py --N 32 --dt .0025 --sample .0125 --output N32_refined.json
python global_zones.py --N 48 --dt .005 --delta .4 --output N48_delta04.json
python global_zones.py --N 48 --dt .005 --output N48_flux.json
```
The archived current script additionally records direct Betchov flux in all runs; earlier raw results produced before that diagnostic extension have otherwise same method. All relevant node values archived.

## 1. Whole-field change, actual four-zone overlap
On t=0→.5 N48 δ=.2, Z=3.5→4.214626693 (no completed doubling). Actual storage changes for 4×(compression, middle, strongest extension, grouped), spatial volume normalized:
| zone | compressive | middle | strongest | grouped | total |
|---|---:|---:|---:|---:|---:|
| old-marker active | −.07609784 | +.47952890 | −.08833645 | −.00887819 | +.30621642 |
| old-marker inactive | −.04254236 | +.12497980 | −.04817808 | −.01151879 | +.02274057 |
| other active | −.07598149 | +.52862149 | −.08197324 | −.01277623 | +.35789053 |
| other inactive | −.05441119 | +.14407672 | −.04563484 | −.01625152 | +.02777917 |
| total | −.24903288 | +1.27720691 | −.26412261 | −.04942473 | +.71462669 |

Both active weights jointly account for ~92.93% of total rise. All four zone-INTEGRATED middle storage changes positive; both extreme direction changes negative. Not every individual point obeys these signs. δ=.4 changes component sizes and grouped remainder, as expected, but same signs on all four separated principal components: global changes (−.22251314,+1.21407816,−.17333566,−.10360267), same four zone totals. No universal characteristic component claim based on this single initial field.

## 2. Physical mechanism: separate own production, direction handoff, recruitment
At δ=.2 N48, t=0→.5 using 21 nodes, global middle contribution:
 own stretching +.74776132
 direct viscosity −.08145992
 pressure frame transfer −.07599037
 intrinsic rotation frame transfer +.38775459
 viscous frame transfer −.00605011
 spectral separation recruitment +.30451599
 spatial zone recruitment sums exactly zero.
The integral of actual middle rate +1.2765315 (storage change +1.27720691; quadrature error reflects coarse integration). On each separate zone the net integrated middle pressure is NEGATIVE: (−.02901899,−.00983310,−.02733562,−.00980267), whereas own stretching and intrinsic O² frame transfer both positive. The separated middle sector also acquires positive storage as eigenvalues become more separated; report that as diagnostic recruitment, not physical production. δ=.4 yields the same sign of net pressure transfer (−.0509956), own stretching (+.58298259) and intrinsic transfer (+.2175069), with larger spectral recruitment (+.53894326). This checks that the mechanism does not vanish merely by changing the gap cutoff.

Full sampled order δ=.2:
 - At t=0 global middle rate −.051764; both active zones negative, both inactive weakly positive. At t=.025 all four positive.
 - Intrinsic rotation frame exchange of middle negative in all four at .025, positive in all four at .05.
 - Net pressure frame exchange of middle positive initially, flips negative in the two active zones between .05 and .075, old inactive between .10 and .125, other inactive between .125 and .15. These are sample brackets, not certified exact zero times.
 - At t=.5 global middle rate +3.53227, own stretching +2.9840, pressure −.23473, intrinsic +.76523, with viscous and mask terms retained.
The sampled sequence illustrates one genuine mechanism: the middle can grow even while it exports via the net pressure frame channel; intrinsic rotation and its own stretching sustain it. This is not a causal intervention isolating pressure, and does not establish a universal event order. Spatial recruitment moves storage toward the active regions (integral zone totals +.06639549,−.06639549,+.07978575,−.07978575); these cancel globally and are not new production.

## 3. Exact zonal local-to-global production bridge on the same path
Independently compute both P_ω=ωᵀSω and C=−4det S at all grid points, plus B=A²−(tr A²/2)I. Direct zone integrals of P_ω−C agree with −4/3∫∇χ·Bu at all 21 N48 nodes, max residual 1.64e−15 (normalized periodic quadrature). Cumulative signed spatial Betchov mismatch (integrating same mask trajectory):
 (−.00174129,−.00479875,+.00905634,−.00251629), sum zero.
First zone mismatch changes −.0208494 at t=0 to +.00517439 at t=.5. The third receives positive discrepancy. This is exact local representation flux, not another kinetic transfer or power source. All geometry and actual pressure remain in full field. Actual cumulative P by four zones (.26876442,.10695802,.31273253,.13266003); C (.27050571,.11175678,.30367620,.13517632). Both descriptions yield same total.

## 4. Controls and limits
At fixed δ=.2: N32→N48 max storage node difference 9.73e−7 (same 64³ diagnostic grid); same initial state. N32 dt/2 time-matched storage diff 1.46e−10. N48 full vs actual local directional rate RMS residual ≤1.45e−5; trace ledger pointwise absolute remainder ≤4.62e−13, Poisson trace RMS ≤7.24e−13. Marker material residual RMS ≤2.97e−6, measured m range [.250003,.75], no clipping. N32 marker residual larger (.00024). Time quadrature residual max of 16 zone-direction rates/storage .0002062 for 21 nodes, .0001568 at 41 nodes on N32 dt/2; further refinement needed for strict error certification, signs robust. δ=.4 max quad residual .0002806; all 4×3 sign patterns persist.

DOKAZANO only exact identities of full field/zone decomposition and their algebraic complete sums; NUMERIČKI actual finite path and measured rates. OPEN: general recurrence, other initial configurations, global R³ extrapolation, A/B upper bounds. Mechanism to test next: which source maintains or breaks collective middle-strain geometry on later records and across distinct classes. No artificial uniform middle-dominance assumption and no ¾D₃.
