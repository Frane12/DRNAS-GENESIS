# C12 final immutable four-degree holdout — numerical PASS at 1.50

Run 52195546466 matched job 161423385203. All seven original/passive lanes succeeded, original strict temporal/spatial H² gates true and passive gate true. Same frozen .60 coefficients 766e43df6ae56889bd556cae59871ee232500b35. No refit, no future target.

Actual F = -533.966701035759. Sampled downcross remains [{"bracket":[1.135,1.1400000000000001],"before":3.1993251316731888,"after":-7.653531127511965,"crossing":"down"}], no actual activation branch change. Frozen model roots not confirmed at forecast times; quartic no candidate and wrong sign at 1.50. Product log rate 0.47837707398324736 remains positive; Z=1.562840762732435, U=0.9992872123284346. Instantaneous negative F does not imply UZ reversal nor continuum root certification.

Frozen actual errors at t=1.50: 
```json
[
  {
    "degree": "1",
    "actual": -533.966701035759,
    "predicted": -404.98133706451335,
    "signed_error": 128.98536397124565,
    "relative_error": 0.241560688561753,
    "root": [
      {
        "root": {
          "t": 1.288114145141322,
          "slope": -1911.3184187525162,
          "crossing": "down"
        },
        "status": "not_confirmed_at_model_time"
      }
    ]
  },
  {
    "degree": "2",
    "actual": -533.966701035759,
    "predicted": -2457.95238153528,
    "signed_error": -1923.985680499521,
    "relative_error": -3.603194125715106,
    "root": [
      {
        "root": {
          "t": 1.0360160100489604,
          "slope": -4121.511612718419,
          "crossing": "down"
        },
        "status": "not_confirmed_at_model_time"
      }
    ]
  },
  {
    "degree": "3",
    "actual": -533.966701035759,
    "predicted": -836.0337009403286,
    "signed_error": -302.06699990456957,
    "relative_error": -0.5657038150855414,
    "root": [
      {
        "root": {
          "t": 1.101448018572649,
          "slope": -2774.8711684230675,
          "crossing": "down"
        },
        "status": "not_confirmed_at_model_time"
      }
    ]
  },
  {
    "degree": "4",
    "actual": -533.966701035759,
    "predicted": 611.4014621032977,
    "signed_error": 1145.3681631390568,
    "relative_error": 2.14501795883027,
    "root": []
  }
]
```

Full unchanged frozen verdict over all 4 target times in pinned matched artifact. Original native H² maximum temporal 1.4800042169942177e-14, spatial 5.023394526752008e-10. Passive maxima {"N48-half":{"uh":1.1545974834130417e-14,"omega_o":1.384882959899706e-14,"pressure":1.2261648944453252e-17,"net":2.7404345824821667e-13},"N48-quarter":{"uh":1.1460813617262714e-14,"omega_o":1.4919993713837194e-14,"pressure":1.2673306956818842e-17,"net":1.3186841319103452e-13},"N64-spatial":{"uh":3.4529621596649725e-10,"omega_o":8.831969396105331e-10,"pressure":3.2341411992063696e-17,"net":3.3884817094052655e-14}}. Sampled cumulative record, all same-origin segments (not just last interval) N64: {"A_rec_net_quadrature":1161.1382158726224,"A_rec_sampled_telescope":1159.4259475152542,"I_b_quadrature":757.6169950435718,"I_b_sampled_telescope":758.1894893314739,"L":0.4456906970640227,"O_sampled":0,"deficit_quadrature":-1160.6925251755583,"deficit_telescope":-1158.9802568181901,"net_rhs_minus_reaction":1161.1382158726224,"net_rhs_quadrature":1161.1382158726224,"net_storage_endpoint":1159.4259475152542,"positive_log_product_variation":0.4456906970640227}. Negative cumulative deficit persists. Numerical periodic Galerkin only.

Actual passive terminal pressure total Jraw_IBP=-0.000011661143620519193, rr raw=-2.830716318080212e-10, rr raw prime=-2.56942259082133e-10, rr Jraw_IBP=-4.060327831013697e-10. All reserve unspent. Immutable artifacts:
- C12-t150-original-passive-dt4-strict-matched-and-verdict | 18012088384 | sha256:1919e52a12266e4d68cec1286a79744f8e0879770ebba66c61b383eaf761cd25
- C12-t150-passive-N64-spatial | 18011628494 | sha256:6b11065df687c5a3f86440f9e6fecadbeac3cc754497d4b6dc5fd21b1e7d57a0
- C12-t150-original-N64-spatial | 18010949299 | sha256:dce822a9b67640bda9373be439ca2f1c6585183bc81fd2327d191547e8fff68c
- C12-t150-original-N48-primary | 18010652250 | sha256:c6c0252657c6e26c3bedce22237c3f70468ea4b96c49fc4eee4f6de2e341cb6f
- C12-t150-passive-N48-half | 18010008441 | sha256:85e00e3e0e1102d6d9d5bccb7d9e4b4566f1e414c7ea1ca5f55653b2b87708e7
- C12-t150-passive-N48-quarter | 18009999199 | sha256:413d5a9ab487d912384ce0b34aef1c7f05c9f277f1d4c3dcb5bd87e93fc36e9c
- C12-t150-passive-N48-primary | 18009918177 | sha256:85cc18073ed9402a68abf600afb78c436b5c3d0661abb1d692dbc896def6f691
- C12-t150-original-N48-half | 18009754608 | sha256:8ac0987926ae84f0abe11a67995b95c395969d16a07f100fe3a54a27f1235ab5
