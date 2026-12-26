# Actual axial velocity-weight material feedback (early native snapshots)
From prior actual N192 spatial full order3 jets .5615 and .600, not new own-parent continuations. h(s)=s³/(s+1) for positive scalar axial speed; c=(U+V)/2,q=U−V,sθ=c+(θ−½)q, W=(13/4)∫h′(sθ)dθ. W′=(13/4)∫h″(sθ)sθ′, W″=(13/4)∫[h‴(sθ)(sθ′)²+h″(sθ)sθ″]. Actual h′=2s−1+(s+1)^−2,h″=2−2(s+1)^−3,h‴=6(s+1)^−4. Split common pressure cp, relative pressure rp, common viscosity cv, relative viscosity rv in both acceleration and material jerk; all ten square/cross and four jerk terms retained in JSON. No finite differences. GL32/64/128 and independent exact endpoint quotient derivative comparison ≤1.96e−14 absolute.

| t | W | W′ | W″ | square acceleration | material jerk |
|--|--:|--:|--:|--:|--:|
| 0.56150 | 11.380000307 | 10.314991121 | -15.339365324 | 0.60001662668 | -15.939381951 |
| 0.60000 | 11.765036257 | 9.6693664637 | -18.069160666 | 0.49357738957 | -18.562738055 |

| t | W′ common P | relative P | common ν | relative ν | W″ jerk common P | relative P | common ν | relative ν |
|--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0.56150 | 10.313946755 | -0.0081485230708 | 0.0092526692548 | -0.000059779643983 | -15.880790805 | -0.056622294156 | -0.0019572453576 | -0.000011606114809 |
| 0.60000 | 9.6695244996 | -0.0092855688855 | 0.0091823165981 | -0.000054783632254 | -18.513470404 | -0.046529626022 | -0.0027231821468 | -0.000014842714854 |

At both actual early samples W grows, but its curvature is negative; common pressure jerk dominates negative W″. Not a sustained sign or uniform bound. 
For axial critical S=W b²/ρ, r_C=(2/3)r_L−W′/(3bW); r_C′=(2/3)r_L′−W″/(3bW)+(W′)²/(3bW²)+W′b′/(3b²W). Actual r_C and derivative independently agree full critical force material calculation to 1.25e−16 and 8.89e−16 absolute. All derivative physical terms kept in JSON (including weights, pressure/viscous longitudinal components and denominator terms); no rotation or normalization called dissipation. Future extraction helper evaluates only actual numerically axial, positive-speed endpoint rows with full jerk data; if conditions fail, reports no scalar surrogate. No new run or D3 debit.
