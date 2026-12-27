# C12 actual .725–.75 discrete adjoint full controls, raw sampled-M issue retained

Run52182355939 all4 native own t0 passive histories. Exact actual .725 replay endpoint .75 error zero on every lane. Full spatial N64 source−1.06907329025676e−7, inherited boundary−1.04439404607432e−7, fresh qPhi−2.46792441822712e−9. All sampled signed source negative; direct dual residual≤1.538e−13, gradient IBP≤2.347e−15. Z² actual adjoint gradient action N64 .0029999072258, quarter .0029999107766; signed ZZ′ drift+.0009681486021, Z² forcing+.173599079622, actual Z² weighted energy relative residual 3.244e−8 primary→2.090e−9 half→1.326e−10 quarter; N64 matches primary. No new physical pressure debit.

Raw sampled M² energy residual ~.001859 on every lane, does not converge with time refinement: RK4 same-time midpoint stage boolean record classification is not the AC running record derivative. Preserve failed diagnostic and its Dlambda values; separate artifact-only discrete Stieltjes M² repair from actual stage sequence prepared4417550e...; no continuum M′ or corrected Dlambda claim without actual modal force. No infer cumulative global regularity from negative local donor.

```json
{
  "artifacts": [
    {
      "id": 18008310647,
      "name": "C12-middle-donor-adjoint-window-N64-spatial",
      "digest": "sha256:9dde9f2c14c5c525b4d376aab0e814e5488dc5f304daa82dbde200e2ff77e796"
    },
    {
      "id": 18005535826,
      "name": "C12-middle-donor-adjoint-window-N48-half",
      "digest": "sha256:63dcec05c881c6c2870396e078945215bb6130655f3bd39f77a6feed82055ea7"
    },
    {
      "id": 18004904559,
      "name": "C12-middle-donor-adjoint-window-N48-quarter",
      "digest": "sha256:a1b137a41e95667befcf2da219bc0e2f00120ebe12c377e041f5901bfd4b9fda"
    },
    {
      "id": 18004379925,
      "name": "C12-middle-donor-adjoint-window-N48-primary",
      "digest": "sha256:98ab2dd00cbbd63760d722ddfc08c46e60c4e702cd679d509cafdc616cc04c21"
    }
  ],
  "lanes": [
    {
      "lane": "audit (N48-half, 18002887903, 69c3fe55184daa119d902aab5946ccfffb427bb66c5886abe1e000cbeeadddb5)",
      "scope": "Same accepted actual native .725→.75 replay, pressure full padded signed source. Finite Galerkin exact discrete adjoint J with inherited boundary. Stage weighted-energy quadrature numerical; sampled record M not continuum and unit diagnostic cutoff constants. No pressure/D3 debit.",
      "N": 48,
      "dt": 0.0005,
      "L": 96,
      "start": 0.725,
      "end": 0.75,
      "sha0": "8cb87bd9c81f03d7492098f8b24500ac36dcba524880afb7f2863d25d1b868ab",
      "sha1": "0ad8133b934e0dee40ba6333d364ada369510d4ff4c16406d013786d4e1977d8",
      "replay_error": 0,
      "nsteps": 50,
      "source_direct": -1.0690736779393563e-7,
      "source_native": -1.0690736779393562e-7,
      "source_positive": 0,
      "source_negative": -1.0690736779393563e-7,
      "boundary": -1.0443944256177967e-7,
      "actual_qPhi": -2.467925232160458e-9,
      "actual_signed_IBP": -2.467925232160461e-9,
      "Jreconstructed": -1.0690736779394013e-7,
      "dual_relative_error": 4.209122930574611e-14,
      "IBP_relative_error": 1.3406899070907436e-15,
      "stage_q_relative_error": 2.1588492758792873e-15,
      "weighted": {
        "Z": {
          "gradient": 0.002999910204571645,
          "drift": 0.0009681484176567376,
          "forcing": 0.17359904939325,
          "Dlam": 23291.859391602535,
          "endpoint": 0.17263030063077414,
          "energy_lhs": 0.1735990490304718,
          "energy_residual": -3.627781963722043e-10,
          "energy_relative_residual": 2.0897475973523973e-9
        },
        "M": {
          "gradient": 0.002999910267118766,
          "drift": 0.0006454528531641133,
          "forcing": 0.1735990530134424,
          "Dlam": 23291.86084679777,
          "endpoint": 0.17263030063077436,
          "energy_lhs": 0.1732763534659919,
          "energy_residual": -0.00032269954745048346,
          "energy_relative_residual": 0.0018588785010566601
        }
      }
    },
    {
      "lane": "audit (N48-quarter, 18004082246, 56129c4c41add2a74f32b7525f42c19c5474459c7335ac27d5fde5eb76b40e82)",
      "scope": "Same accepted actual native .725→.75 replay, pressure full padded signed source. Finite Galerkin exact discrete adjoint J with inherited boundary. Stage weighted-energy quadrature numerical; sampled record M not continuum and unit diagnostic cutoff constants. No pressure/D3 debit.",
      "N": 48,
      "dt": 0.00025,
      "L": 96,
      "start": 0.725,
      "end": 0.75,
      "sha0": "59215cc2bdec9bb2ef6db209beb7f2ed66af96b95e7d85203149044646cfbc06",
      "sha1": "db43a19b6121b206e45cc5002eec0a8cf0bc3c487f77b2a774b3fea2f3ebcb55",
      "replay_error": 0,
      "nsteps": 100,
      "source_direct": -1.0690737718662315e-7,
      "source_native": -1.0690737718662315e-7,
      "source_positive": 0,
      "source_negative": -1.0690737718662315e-7,
      "boundary": -1.0443945174580419e-7,
      "actual_qPhi": -2.467925440820879e-9,
      "actual_signed_IBP": -2.4679254408208805e-9,
      "Jreconstructed": -1.0690737718662507e-7,
      "dual_relative_error": 1.7950669744455327e-14,
      "IBP_relative_error": 6.703448968684331e-16,
      "stage_q_relative_error": 2.0518228054028647e-15,
      "weighted": {
        "Z": {
          "gradient": 0.0029999107765767657,
          "drift": 0.0009681486021248828,
          "forcing": 0.1735990796220408,
          "Dlam": 23288.527356975595,
          "endpoint": 0.17263033101474853,
          "energy_lhs": 0.17359907959902873,
          "energy_residual": -2.3012064476191085e-11,
          "energy_relative_residual": 1.3255867788177713e-10
        },
        "M": {
          "gradient": 0.0029999107922152636,
          "drift": 0.0006454375465705719,
          "forcing": 0.17359908052705628,
          "Dlam": 23288.527720744398,
          "endpoint": 0.1726303310147487,
          "energy_lhs": 0.17327636854347772,
          "energy_residual": -0.00032271198357855524,
          "energy_relative_residual": 0.0018589498435059913
        }
      }
    },
    {
      "lane": "audit (N64-spatial, 18004965500, 705faff610320d4a778118149186e1256cdadd76ce82a5371607884bdbcc0deb)",
      "scope": "Same accepted actual native .725→.75 replay, pressure full padded signed source. Finite Galerkin exact discrete adjoint J with inherited boundary. Stage weighted-energy quadrature numerical; sampled record M not continuum and unit diagnostic cutoff constants. No pressure/D3 debit.",
      "N": 64,
      "dt": 0.001,
      "L": 128,
      "start": 0.725,
      "end": 0.75,
      "sha0": "a9e3be70094fe72da424eb350c48f17efddbe664909c7bcbc87ca5fa01b8b709",
      "sha1": "9db8117992548726b0fd00c88c95549a899b7a82070de35c8faf76be56dd80ad",
      "replay_error": 0,
      "nsteps": 25,
      "source_direct": -1.0690732902567596e-7,
      "source_native": -1.0690732902567596e-7,
      "source_positive": 0,
      "source_negative": -1.0690732902567596e-7,
      "boundary": -1.044394046074324e-7,
      "actual_qPhi": -2.46792441822712e-9,
      "actual_signed_IBP": -2.467924418227126e-9,
      "Jreconstructed": -1.0690732902565952e-7,
      "dual_relative_error": 1.5375684045670912e-13,
      "IBP_relative_error": 2.3462081111992586e-15,
      "stage_q_relative_error": 2.366503451506509e-15,
      "weighted": {
        "Z": {
          "gradient": 0.0029999072258048718,
          "drift": 0.0009681474584121146,
          "forcing": 0.17359892813389682,
          "Dlam": 23305.189114257766,
          "endpoint": 0.1726301750629386,
          "energy_lhs": 0.17359892250279588,
          "energy_residual": -5.631100946645873e-9,
          "energy_relative_residual": 3.2437417714368634e-8
        },
        "M": {
          "gradient": 0.0029999074759136423,
          "drift": 0.0006455138541288472,
          "forcing": 0.17359894261850706,
          "Dlam": 23305.194937667125,
          "endpoint": 0.1726301750629387,
          "energy_lhs": 0.17327628889856272,
          "energy_residual": -0.00032265371994433245,
          "energy_relative_residual": 0.0018586156982152893
        }
      }
    },
    {
      "lane": "audit (N48-primary, 18003611492, 539dfff053b8c3f571c617c1688ed8ef4bca6e34f9b72df6248d797d88d2bda4)",
      "scope": "Same accepted actual native .725→.75 replay, pressure full padded signed source. Finite Galerkin exact discrete adjoint J with inherited boundary. Stage weighted-energy quadrature numerical; sampled record M not continuum and unit diagnostic cutoff constants. No pressure/D3 debit.",
      "N": 48,
      "dt": 0.001,
      "L": 96,
      "start": 0.725,
      "end": 0.75,
      "sha0": "58a95a9b23c4d9dfd238bc9dd788504a3b95bd59558d10be751f8076c5927246",
      "sha1": "6567589a20adfde50396ee054d52847027e5b2bad82c67c6727b0a3961642278",
      "replay_error": 0,
      "nsteps": 25,
      "source_direct": -1.0690732902554123e-7,
      "source_native": -1.0690732902554123e-7,
      "source_positive": 0,
      "source_negative": -1.0690732902554123e-7,
      "boundary": -1.0443940460730433e-7,
      "actual_qPhi": -2.4679244182245686e-9,
      "actual_signed_IBP": -2.4679244182245666e-9,
      "Jreconstructed": -1.0690732902552889e-7,
      "dual_relative_error": 1.1537952923175e-13,
      "IBP_relative_error": 8.379314682863177e-16,
      "stage_q_relative_error": 2.1346005635937382e-15,
      "weighted": {
        "Z": {
          "gradient": 0.0029999072257990292,
          "drift": 0.0009681474584102271,
          "forcing": 0.17359892813360464,
          "Dlam": 23305.18911422024,
          "endpoint": 0.17263017506264816,
          "energy_lhs": 0.17359892250250356,
          "energy_residual": -5.631101085423751e-9,
          "energy_relative_residual": 3.243741851383991e-8
        },
        "M": {
          "gradient": 0.002999907475907799,
          "drift": 0.0006455138541275942,
          "forcing": 0.17359894261821493,
          "Dlam": 23305.19493762961,
          "endpoint": 0.17263017506264836,
          "energy_lhs": 0.17327628889827112,
          "energy_residual": -0.0003226537199438051,
          "energy_relative_residual": 0.0018586156982153793
        }
      }
    }
  ]
}
```
