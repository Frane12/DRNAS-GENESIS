# Exact arithmetic small subset execution

Frozen analytic Beltrami reference f4c0c387; independent JS BigInt execution of positive atanh partial sum at t=8/9, N=256, gave floor/ceiling at denominator 10^18:
log(17) ∈ [2833213344056216080/10^18, 2833213344056216081/10^18].
Tail bound 2(8/9)^513/[513(1−(8/9)^2)] < 10^-26 checked by integer cross multiplication. No floating log used for interval.

For ν=1/10^2,1/10^4,1/10^6,1/10^8, original raw total exact enclosure obtained by multiplying above interval by −4ν² (reverse endpoints); strictly negative each. Euler ν=0 raw total [0,0], normalized undefined. Directional nonzero 32ν²/17, V1 negative −4ν² log17, V5 negative −32ν²/17, other named coordinates exact zero. Cancellation between directional and V5 exact; numerical quadrature unnecessary for these manufactured cases.

Synthetic exact integer/rational stress with ratios R=10^6,10^9,10^12: coordinates (R+1)/2, −(R−1)/2 yield raw total 1, total absolute R. Add +1 to first and −1 to second: same raw total but wrong individual coordinates, disjoint singleton exact intervals. This is a scope-labeled arithmetic stress, not physical blind panel. Actual arbitrary field reference is empirical numerical envelope only (bafb45f6, a2f1f1cc).
