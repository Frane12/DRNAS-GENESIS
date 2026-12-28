# C12 frozen four-degree third holdout: strict matched numerical PASS at 1.20

Run [52188539029](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52188539029), attempt 1, workflow admission `e6a62ed7bc14288207f834073006817e9cd88765`. Original finite-Galerkin field SHA `01999ff7bb6a215c032b50170a39c412b679b0fb715f183c55061d5bf16e38cd`. Four forecast coefficients remain exactly those pre-frozen in `766e43df6ae56889bd556cae59871ee232500b35`; no fitting after admission. The .90 anchor remained its own-history accepted gate (artifact 18005869075). Seven original/passive lanes and strict matched job 161401420384 all green, original strict temporal and spatial H² gates true and passive gate true.

**Actual sampled new finding:** original F changed sign, with sampled bracket `[1.135,1.1400000000000001]`, before `3.1993251316731888`, after `-7.653531127511965`, crossing down. F(1.20) = `-130.83269382102097` after F(.90) positive `587.3781258700006`. No activation branch change. The product log rate stays positive and rises to `0.4401026432605804`, Z = `1.360608410711156`. A sampled numerical down-crossing of shifted F is not a reversal of UZ nor a continuum root enclosure; no proof of global regularity, no exponent or root fitted.

| Frozen degree | F prediction @1.2 | predicted − actual | signed relative error | model down-root status |
|---|---:|---:|---:|---|
| 1 | 168.41418856124142 | 299.24688238226236 | 2.2872484976242395 | 1.288114145141322 (not_reached) |
| 2 | -744.0173867590992 | -613.1846929380782 | -4.686784893208073 | 1.0360160100489604 (not_confirmed_at_model_time) |
| 3 | -263.44888880503964 | -132.61619498401868 | -1.013631922655644 | 1.101448018572649 (not_confirmed_at_model_time) |
| 4 | 22.464229820861817 | 153.29692364188278 | 1.1717019589277347 | none |

All actual model errors and candidate roots (including non-confirmed and complex roots) remain in immutable verdict artifact. Quadratic/cubic predicted early roots not confirmed at forecast times; linear root beyond actual horizon; quartic has no real candidate. The fourth frozen target 1.50 remains unmodified; no post-hoc update.

## Strict comparisons
Original native H² relative maxima: temporal `1.3619757096612234e-14`, spatial `1.657475917402991e-11`. Original N64 native max H² edge `8.706378222394878e-28`, max CFL `0.014405590825381943`; native omitted full tangent measured, not continuum bound. Passive same-origin maximum comparisons:

| Control | u H² | omega_o H² | pressure | net |
|---|---:|---:|---:|---:|
| N48-half | 9.834313536614235e-15 | 1.196034517871829e-14 | 1.226164894445325e-17 | 2.740434582482167e-13 |
| N48-quarter | 9.967223923517460e-15 | 1.289226084337518e-14 | 1.267330695681884e-17 | 1.318684131910345e-13 |
| N64-spatial | 1.051542048643993e-11 | 2.515710474976184e-11 | 9.874710099090633e-18 | 3.388481709405265e-14 |

Passive/original overlap maxima u H² `2.78929357460157e-16`, net `3.162582928778348e-14`. Passive terminal field hashes:

- N48-primary: `659f10938569a9e4c3d487ebd8d355eacfbd2ebe9876853925eb0324cb44261f`
- N48-half: `1075f5a73425c18701c600db2438e050c1a3eccd515fb5d501786c24d473fcae`
- N48-quarter: `976d5b63385cdb38b0bc733b33cd3bfed7bd1821bfa3631bd87fa4f14b6e2f4e`
- N64-spatial: `e7fe761b35d43d68a8c2fc50d968eaf8744ef2e0492ec5cf230a93a2b18ff667`

N64 passive total pressure J`raw_IBP` `-1.3866202907143596e-5`, rr raw `-1.877211398740985e-10`, rr raw prime `-3.5366864467226193e-10`, rr J raw `-4.449511736997297e-10`. Native N64 sampled cumulative F telescope `1268.0408412844974`, cumulative log product `0.30729256040678143`; deficit `-1267.7335487240907`. Sign change of instantaneous F does not undo the current negative cumulative deficit. Signed sparse quadrature `1269.750669280938` is separate. All reserve unspent. Numerical periodic Galerkin only; no continuum exact bound or ℝ³ claim.

## Immutable artifact pins (GitHub API + job logs)
| artifact | ID | ZIP SHA256 |
|---|---:|---|
| C12-t120-original-passive-dt4-strict-matched-and-verdict | 18009876361 | `sha256:0954254a1f7895772930fc47d43fccc4b580bd5b7e5d5c8bd510c86a45dd5add` |
| C12-t120-original-N48-half | 18008471559 | `sha256:092ec3a6d1ddd873981b03978d9b16250abffe6c7d0254fd7f9d025e17e4b750` |
| C12-t120-original-N64-spatial | 18008428897 | `sha256:a990ba56c43c010c2e7e71bb69c16f93fc47a69846b6c1dfe6d775252753a442` |
| C12-t120-passive-N64-spatial | 18007948306 | `sha256:8f3a53bfcc3710c785be724876da9e8edf4dda829410ad2228758f3024f94ccf` |
| C12-t120-original-N48-primary | 18007831663 | `sha256:69f8bf4d4f09cda23237ea2ec24d079991abf5cfd9880cb25071c5349f000bd9` |
| C12-t120-passive-N48-quarter | 18007753510 | `sha256:f9a598e43ed79ad2a15a2aea13eee1500dfaa76c9e4dd3d7751dfc8ce5014f0b` |
| C12-t120-passive-N48-half | 18007014240 | `sha256:b7d2e6057891e6b89df159cd10739e6f16c53b16a2463e23931d58c3d25fef60` |
| C12-t120-passive-N48-primary | 18006099423 | `sha256:da8a30096746fda0f248868d9ef1a3998be3514e263dbbfeb44b703550c4c5f7` |
