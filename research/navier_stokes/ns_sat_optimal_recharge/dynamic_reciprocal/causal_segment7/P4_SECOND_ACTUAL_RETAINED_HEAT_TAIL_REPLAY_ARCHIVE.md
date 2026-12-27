# Exact original P4 second retained heat-tail center: t=1/100..1/50

Run52140784056 success; artifact17987849543 SHA256 29fbcfd843d113c0f8b2e03548f1488ebfe56ed4bee12fba3b4dc74adee61ab3, file p4_exact_second_retained_replay.json. Code commit9741b95c77b3748e077c020e5691217be9d205c2. The exact original accepted .01 input is from gate52130765415, artifact17984358757 SHA46b4ff8d28f5dbbbc49bf0eca259f776666467c071aed47d7c9cffd7a4859775, exact center hash9ab0d0695828375bf030d4f3e21655b84e58f2bb0b898530ee650514ddc044a4. State17981846686 and signed chain17982097646 likewise SHA-pinned. Full actual historical rows100..199 retain dependency hashes and all poly_radii, no reset.

Initial attempts: 52139992219 failed setup only (original gmpy2 lacked wheel on default runner; corrected original Python3.12 pin). 52140486978 rebuilt all exact residuals, but failed a check expecting new metadata not present in legacy second segment. The successful run verified five specific newly derived metadata fields were genuinely absent, not numerically unequal: all present mathematical metadata still checked exactly, including all nine original residual hashes, original counts/squares/supports/norms, core/tail, and original four-block decomposition. Newly generated center moment polynomials independently proven equal to exact finite center moments at four rational times. No mathematical check was relaxed for actual stored data.

Original center representation is retained_heat_tail, force_tail false. Exact actual center at local τ=t−.01 is sum of 5 core Fourier maps C_j τ^j plus **all** 316 retained nonzero tail modes exp(−ν|k|²τ)T0. All core/heat tail coefficient orders verified by exact disjoint decomposition and heat Taylor recurrence. The full combined polynomial is only an approximation; historical poly_radii already include its thermal difference, but no second-center diagnostics may mistake it for full retained heat solution. Pressure material cubic full-center support max component6, so grid N>36 required, with larger independent spatial control. No finite mode of actual center discarded. This is center reconstruction, not new PDE trajectory or certification of pressure/jerk continuum sign. NEMESIS has exact artifact for actual center chronology and must separately account propagated errors.

```json
{
  "core": [
    {
      "count": 912,
      "hash": "62402f33166eb23ab232ba6d3cddf4103d38dd02d9d2578a53ae1100aa0c8833",
      "max_component": 5,
      "max_k2": 45
    },
    {
      "count": 980,
      "hash": "7f8dd2769c21bfc54b63204d0856ab64940346cf9290691a6aaf754724e07cbc",
      "max_component": 6,
      "max_k2": 46
    },
    {
      "count": 980,
      "hash": "f401e5eccad79cd82cd9b8c3bb0fa150d98cc7c2346dd9bb718224eca787b73f",
      "max_component": 6,
      "max_k2": 46
    },
    {
      "count": 980,
      "hash": "8809d4e3dc3c3b34843527e59df4a03cd5251a4e3f5c06e5e9215fe11845e176",
      "max_component": 6,
      "max_k2": 46
    },
    {
      "count": 980,
      "hash": "f9ab0fbaf13b9e6fed0670dc672742df33119cd05f3db4eb564d6015f14c4e86",
      "max_component": 6,
      "max_k2": 46
    }
  ],
  "end": {
    "exact": "1/50",
    "preview": 0.02
  },
  "full": [
    {
      "count": 1228,
      "hash": "9ab0d0695828375bf030d4f3e21655b84e58f2bb0b898530ee650514ddc044a4",
      "max_component": 5,
      "max_k2": 57
    },
    {
      "count": 1296,
      "hash": "8650f660673d97d6f94935702453ae38c0bc39ba06544280a2c4d83f120fdcbc",
      "max_component": 6,
      "max_k2": 57
    },
    {
      "count": 1296,
      "hash": "9fd1d86d4414baff54c09008b1d22d43ddd4f33219482c431ea4c07d7eb30da8",
      "max_component": 6,
      "max_k2": 57
    },
    {
      "count": 1296,
      "hash": "50c32a767fadf38308b7641649fea75b7315dd792999c4c425197d3242900550",
      "max_component": 6,
      "max_k2": 57
    },
    {
      "count": 1296,
      "hash": "5f948d1262386360f5c4ae0951f31f0a034162f976eb795c837f374d07a867cd",
      "max_component": 6,
      "max_k2": 57
    }
  ],
  "initialE": {
    "exact": "16613261/1000000000000000",
    "preview": 1.6613261e-8
  },
  "initialX": {
    "exact": "64972043/1000000000000000",
    "preview": 6.4972043e-8
  },
  "matched": [
    "degree",
    "threshold",
    "enrichment_modes",
    "promoted_heat_modes",
    "new_zero_modes",
    "promoted_amplitude_H1square",
    "force_tail",
    "forced_tail_q_H1squares",
    "exterior_forcing_before_H1square",
    "exterior_forcing_after_H1square",
    "core_modes",
    "tail_modes",
    "full_modes",
    "core_hash",
    "tail_hash",
    "tail0square",
    "tail1square",
    "coeff_counts",
    "residual_counts",
    "residual_supports",
    "R0",
    "R1",
    "R0square",
    "R1square",
    "M1",
    "M2",
    "M0l1",
    "tail_remainder_coeff",
    "residual_hashes",
    "four_n0_block_counts",
    "four_n0_block_H1square"
  ],
  "newly_derived": [
    "center_moment_polynomials",
    "center_coefficient_supports",
    "center_moment_tail_remainder_coeff",
    "center_moment_convention",
    "center_tail_top_derivative_l1mom"
  ],
  "start": {
    "exact": "1/100",
    "preview": 0.01
  },
  "tail": {
    "count": 316,
    "hash": "04de2896bdf81ed1c4a2b2019e6d857081c27db0dc26253df33ed370aa4a33b7",
    "max_component": 5,
    "max_k2": 57
  }
}
```

All nine residual hashes:
["8f902141bbc3d4dc2f2f05abda57a7a0b6228319d5ebee631d4a5d2848393fa8", "23e809d5e651f1d460626690d3e31943ea9e50d5c00907b792db35b76f271448", "60a51f29f11b801ea8e9e2759225dc41bb27c912957f6219110fd8054e78e5c2", "cb8aa12a079d708e61cd139759142176e4d924a5c0cac709a829e00fd8ba798c", "b4c2ed4dd6ca267ed88179e4339b91c2462471c23eecc798d3fb2cd6a098fdcb", "e86f21c220f266f8762f373da7926094cd722f312976475d1227f613a19eb258", "6e07e0d90659255a3b26b47b3e8f38edce237b969b56a7bc5c42febcbc38dd48", "0b9a9634f00d6c498737992d8a08ab7f61b22989fc30d7fd915c677354c6215e", "01828ca66df4dcdc5d49d0351cfd20a5e6fe2df6568445f47551be09ee3040b8"]

No extra JE/A or 3/4 D3; finite periodic reconstruction only, no R3 global proof.
