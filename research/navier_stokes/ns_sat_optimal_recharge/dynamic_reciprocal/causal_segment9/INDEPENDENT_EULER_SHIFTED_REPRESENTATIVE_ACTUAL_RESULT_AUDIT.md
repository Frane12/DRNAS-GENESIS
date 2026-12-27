# Actual representative shifted Euler N197 result independently checked

CI52188740463 job161383180238 success, CORE code358d029d, frozen near_laplacian_gram_21 hash ddd3abef26baeabc43d1a7c0a457172e376c2c50cfbd092528d6cdb32ecf2c9a. Independent pre-output analytic/arithmetic audit ea4c756a. These are one-field Euler raw values under stated conditional IEEE longdouble assumptions, not full-panel proof.

Read actual pinned logs, extracted both final N197 JSON rows, parsed exact printed decimal values and rational analytic/arithmetic errors using BigInt. Unshifted values:
Qsp centered 0.05841847781828199113
QKsp centered -0.004738673090689087596
directional 0.021788315354096206058.
Shift (1/3,1/5,1/7):
Qsp centered 0.058418477818281991123
QKsp centered -0.004738673090689087603
directional 0.021788315354096206058.
Exact decimal differences 7/10^21,7/10^21,0. Both rows degree95, N197, max analytic+arithmetic radius preview3.4939491371327286e−12. All final ABS_guard true. For additional serialization safety allow 10^-18 per coordinate (larger than printed longdouble decimal uncertainty here). Independently exact check still finds each interval overlap and absdifference+sumradii<1e−10. N72 preceding shifted row ABS_guard false, not relabeled by final acceptance.

Outward interval intersections with denominator10^20 (including serialization allowance):
- Qsp center [5841847781825057487,5841847781831340739], strictly positive.
- QKsp center [-473867309074242212,-473867309063575308], strictly negative.
- Directional [2178831535060225592,2178831535759015620], strictly positive.
Euler all other ν-weighted leaves exactly zero. Add intervals:
- Qsp total [8020679316885283079,8020679317590356359], strictly positive.
- QKsp total [1704964225985983380,1704964226695440312], strictly positive.
Every endpoint denominator10^20. No ν=0 normalization. Exact analytic quadrature plus conditional controlled arithmetic applies to this actual field/implementation only. Conditional hardware assumption retained; no blanket replacement of previous numerical FAIL records. This is measured plus proven bound, unlike all512 analytic planners.
