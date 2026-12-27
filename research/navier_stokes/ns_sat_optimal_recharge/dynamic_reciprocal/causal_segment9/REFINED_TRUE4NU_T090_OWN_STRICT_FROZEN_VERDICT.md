# True exact4ν independent t0 three-lane strict .90 gate and frozen full Euler model verdict
Run52190471465 artifact-only PASS own exact new true4ν=6.264893319202176e−6, temporal H2 1.60465e−12 and spatial1.12636e−12. Old .60 roundedν=6.26489331920218e−6 remains distinct parameter, SAME-PARAMETER PREFIX GATE FALSE preserved; cross-parameter historical field difference1.92781e−12 reported as numerical comparison only, not same trajectory. No rerun or tolerance change. Frozen Euler model exact true4ν at .90 actual separation4.51731071685e−5, first field model error6.20258882323e−9, second8.25734373759e−13. Other exact levels ν0 separation1.12942734678e−5, ν0/4 2.82363066526e−6; separation near ratio1:4:16, first-jet error near ratio1:16:256 as expected quadratic-in-ν in this finite smooth window; second jet errors at small ν near numerical uncertainty. No threshold0.1% or1% reached, all right-censored .90. True4ν raw P′+.254860274, K′+.037301381, p+x′+.153365178, no physical geometric reversal despite slowing. Actual Euler and all positive viscosities finite periodic numerical only; no uniform ν→0 or singularity inference, no next evolution triggered here.

```json
{
  "artifacts": [
    {
      "id": 18007469995,
      "name": "refined-true4nu-t090-own-strict-matched",
      "digest": "sha256:7202c36f93bca6f7b2063ea6346335c71b7a53a407e599b07b8f72e03cf05028"
    }
  ],
  "matched": {
    "scope": "Independent finite periodic numerical high-resolution histories at exact new true4ν parameter, same frozen initial datum; old roundedν .60 is DIFFERENT parameter and not admitted as same-history prefix. Same RK tangent jets at ν=0 only, relative numerical H2 gates for v,a,b. No continuum regularity or exact reversal-time claim.",
    "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
    "nu": 0.000006264893319202176,
    "jets": false,
    "controls": {
      "N80-half": {
        "uh": {
          "max": 1.6046517549404683e-12,
          "last": 1.6046517549404683e-12
        }
      },
      "N96-spatial": {
        "uh": {
          "max": 1.1263633786098614e-12,
          "last": 1.1263633786098614e-12
        }
      }
    },
    "old_N64_cross_parameter_only": {
      "times": [
        0,
        0.05,
        0.1,
        0.15,
        0.2,
        0.25,
        0.3,
        0.35,
        0.4,
        0.45,
        0.5,
        0.55,
        0.6
      ],
      "relative": [
        0,
        9.687464225843784e-16,
        1.80207584917048e-15,
        2.5170425679327875e-15,
        3.0174145790952095e-15,
        3.716129132569063e-15,
        7.497629789342551e-15,
        2.0316094184467857e-14,
        4.893548979437268e-14,
        1.0222184702132497e-13,
        2.1656926361880147e-13,
        5.885709090070184e-13,
        1.927809205583422e-12
      ],
      "max": 1.927809205583422e-12,
      "old_nu": 0.00000626489331920218,
      "new_nu": 0.000006264893319202176,
      "same_parameter": false,
      "old_exact_prefix_gate": false
    },
    "gate": {
      "temporal": true,
      "spatial": true
    },
    "lanes": {
      "N80-primary": {
        "summary": {
          "K": 26,
          "N": 80,
          "T": 0.9,
          "T0": 0,
          "dt": 0.001,
          "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
          "gates": {
            "U_relative_max": 0.000012226440919309775,
            "energy_balance_residual": 4.769897686193996e-13,
            "max_H2_edge": 4.4242503237918415e-23,
            "max_cfl": 0.018300616767148753,
            "periodic_small_Z_gate_sampled": null
          },
          "integrals": {
            "A": {
              "initial": 1.208745546890901,
              "last": 1.9613157771280822,
              "maximum": 1.9613157771280822,
              "minimum": 1.208745546890901,
              "negative": 0,
              "positive": 1.3017309875215384,
              "signed": 1.3017309875215384
            },
            "A_prime": {
              "initial": 0.0026506124591108406,
              "last": 1.913569495259655,
              "maximum": 1.913569495259655,
              "minimum": 0.0026506124591108406,
              "negative": 0,
              "positive": 0.7529088953172541,
              "signed": 0.7529088953172541
            },
            "B": {
              "initial": 2.969528938393466,
              "last": 2.995849773580362,
              "maximum": 2.995849773580362,
              "minimum": 2.967490137758951,
              "negative": 0,
              "positive": 2.6778341067699487,
              "signed": 2.6778341067699487
            },
            "B_endpoint_error": 0.000009556792096049316,
            "B_prod": {
              "initial": 1.0281022430196007,
              "last": 1.2388469892746659,
              "maximum": 1.2388469892746659,
              "minimum": 1.0281022430196007,
              "negative": 0,
              "positive": 0.9890501131661618,
              "signed": 0.9890501131661618
            },
            "Be": {
              "initial": 2.1369641981183216,
              "last": 2.161633973374968,
              "maximum": 2.161633973374968,
              "minimum": 2.1350275747020886,
              "negative": 0,
              "positive": 1.928175334262838,
              "signed": 1.928175334262838
            },
            "Beprime": {
              "initial": -0.02132722640554955,
              "last": 0.06980800368190497,
              "maximum": 0.06980800368190497,
              "minimum": -0.02132722640554955,
              "negative": -0.0019825325467015048,
              "positive": 0.0266432751710531,
              "signed": 0.024660742624351598
            },
            "Beprime_error": {
              "initial": 1.27675647831893e-15,
              "last": 1.1102230246251565e-16,
              "maximum": 1.8132197132647576e-15,
              "minimum": -1.691355389077387e-15,
              "negative": -3.3315364356134577e-16,
              "positive": 2.823479297586751e-16,
              "signed": -5.080571380267068e-17
            },
            "Bprime": {
              "initial": -0.02256828536394699,
              "last": 0.07434419726579561,
              "maximum": 0.07434419726579561,
              "minimum": -0.02256828536394699,
              "negative": -0.002090031609514116,
              "positive": 0.028401310004314277,
              "signed": 0.02631127839480016
            },
            "Bprime_error": {
              "initial": 1.891195533509915e-14,
              "last": 2.0539125955565396e-15,
              "maximum": 2.163460383064475e-14,
              "minimum": -2.0353510543635878e-14,
              "negative": -4.158045435742607e-15,
              "positive": 3.759731241614883e-15,
              "signed": -3.9831419412772395e-16
            },
            "Cp": {
              "initial": -0.010664334835051973,
              "last": 0.03490314491637686,
              "maximum": 0.03490314491637686,
              "minimum": -0.010664334835051973,
              "negative": -0.000991405261786706,
              "positive": 0.013320954729324045,
              "signed": 0.012329549467537339
            },
            "Cpprime": {
              "initial": 0.058939572051731545,
              "last": 0.03726321990786651,
              "maximum": 0.058939572051731545,
              "minimum": 0.03726321990786651,
              "negative": 0,
              "positive": 0.04556035662638027,
              "signed": 0.04556035662638027
            },
            "Cpprime.mean_drift": {
              "initial": 0.00006785281554694951,
              "last": -0.026208005507835766,
              "maximum": 0.0005105730947498638,
              "minimum": -0.026208005507835766,
              "negative": -0.007802253142068111,
              "positive": 0.000064047145945903,
              "signed": -0.007738205996122209
            },
            "Cpprime.positive_covariance": {
              "initial": 0.003953633677443509,
              "last": 0.015031525897219735,
              "maximum": 0.015031525897219735,
              "minimum": 0.002489124267733802,
              "negative": 0,
              "positive": 0.006111271349376227,
              "signed": 0.006111271349376227
            },
            "Cpprime.pressure": {
              "initial": 0.000001420766232245018,
              "last": 0.0000014790334979292714,
              "maximum": 0.0000014790334979292714,
              "minimum": 0.0000013519936971211626,
              "negative": 0,
              "positive": 0.0000012480996868479605,
              "signed": 0.0000012480996868479605
            },
            "Cpprime.q2": {
              "initial": 0.054916015450003415,
              "last": 0.04843845436518934,
              "maximum": 0.054916015450003415,
              "minimum": 0.04843845436518934,
              "negative": 0,
              "positive": 0.04718586291896089,
              "signed": 0.04718586291896089
            },
            "Cpprime.viscous_directional": {
              "initial": 6.493425051812065e-7,
              "last": -2.3388020438803482e-7,
              "maximum": 6.493425051812065e-7,
              "minimum": -2.3388020438803482e-7,
              "negative": -2.7045063761981805e-8,
              "positive": 2.0729954225384054e-7,
              "signed": 1.8025447849185875e-7
            },
            "Cpprime_identity_error": {
              "initial": 2.42861286636753e-16,
              "last": -3.400058012914542e-16,
              "maximum": 1.429412144204889e-15,
              "minimum": -1.2975731600306517e-15,
              "negative": -2.9472951856845954e-16,
              "positive": 3.179748131465487e-16,
              "signed": 2.324529457808917e-17
            },
            "Db": {
              "initial": 2.78248984993558,
              "last": 3.75090610561631,
              "maximum": 3.75090610561631,
              "minimum": 2.779026702901836,
              "negative": 0,
              "positive": 2.7736782972497327,
              "signed": 2.7736782972497327
            },
            "Dbprime": {
              "initial": -0.13711641363467453,
              "last": 2.3647757112646475,
              "maximum": 2.3647757112646475,
              "minimum": -0.13711641363467453,
              "negative": -0.003516147967384633,
              "positive": 0.9720204844440381,
              "signed": 0.9685043364766535
            },
            "I": {
              "initial": 1.2341933079026735,
              "last": 1.774235929233168,
              "maximum": 1.774235929233168,
              "minimum": 1.2313482427407667,
              "negative": 0,
              "positive": 1.2508747007003942,
              "signed": 1.2508747007003942
            },
            "Iprime": {
              "initial": -0.09155217079029154,
              "last": 1.4840505833931144,
              "maximum": 1.4840505833931144,
              "minimum": -0.09155217079029154,
              "negative": -0.00341161285860232,
              "positive": 0.5437065094829452,
              "signed": 0.5402948966243428
            },
            "J_e": {
              "initial": -3.533507576006208e-7,
              "last": 8.70589197453366e-7,
              "maximum": 8.70589197453366e-7,
              "minimum": -3.533507576006208e-7,
              "negative": -4.0456360707028e-8,
              "positive": 3.17623516953622e-7,
              "signed": 2.7716715624659394e-7
            },
            "K": {
              "initial": -0.010621017109222912,
              "last": 0.03496211529297623,
              "maximum": 0.03496211529297623,
              "minimum": -0.010621017109222912,
              "negative": -0.00098380925044637,
              "positive": 0.013356770756445882,
              "signed": 0.012372961505999511
            },
            "K_endpoint_error": 0.000007120562637449868,
            "Kprime": {
              "initial": 0.05893823746273587,
              "last": 0.0373013812918058,
              "maximum": 0.05893823746273587,
              "minimum": 0.0373013812918058,
              "negative": 0,
              "positive": 0.04557601183956169,
              "signed": 0.04557601183956169
            },
            "P": {
              "initial": 0.001624423464064568,
              "last": 0.23100492388388474,
              "maximum": 0.23100492388388474,
              "minimum": 0.001624423464064568,
              "negative": 0,
              "positive": 0.1046840760422689,
              "signed": 0.1046840760422689
            },
            "P_negative": {
              "initial": -0.018683007687010082,
              "last": -0.000003178446943807728,
              "maximum": -0.000003178446943807728,
              "minimum": -0.018683007687010082,
              "negative": -0.001176317575316015,
              "positive": 0,
              "signed": -0.001176317575316015
            },
            "P_positive": {
              "initial": 0.02030743115107465,
              "last": 0.23100810233082852,
              "maximum": 0.23100810233082852,
              "minimum": 0.02030743115107465,
              "negative": 0,
              "positive": 0.10586039361758492,
              "signed": 0.10586039361758492
            },
            "Pprime": {
              "initial": 0.25487344151371644,
              "last": 0.25486027436100006,
              "maximum": 0.25487344151371644,
              "minimum": 0.25486027436100006,
              "negative": 0,
              "positive": 0.22938049940417024,
              "signed": 0.22938049940417024
            },
            "Qgeom": {
              "initial": 0.000036123303025298464,
              "last": 0.04183413197936874,
              "maximum": 0.04183413197936874,
              "minimum": 0.000036123303025298464,
              "negative": 0,
              "positive": 0.014302126421853464,
              "signed": 0.014302126421853464
            },
            "Qmin": {
              "initial": 0.0000012650806806041375,
              "last": 0.017619307840114506,
              "maximum": 0.017619307840114506,
              "minimum": 0.0000012650806806041375,
              "negative": 0,
              "positive": 0.006177671944860559,
              "signed": 0.006177671944860559
            },
            "RK_viscous": {
              "initial": -3.899258414590329e-7,
              "last": 0.00005936908896869708,
              "maximum": 0.00005936908896869708,
              "minimum": -3.899258414590329e-7,
              "negative": -9.748146036475822e-9,
              "positive": 0.000025047079874982658,
              "signed": 0.000025037331728946183
            },
            "Rg": {
              "initial": 0.0589035755352204,
              "last": 0.05036597750849123,
              "maximum": 0.0589035755352204,
              "minimum": 0.05036597750849123,
              "negative": 0,
              "positive": 0.04942803127027601,
              "signed": 0.04942803127027601
            },
            "Rgeom": {
              "initial": 0.27713498359045385,
              "last": 0.19517157124934661,
              "maximum": 0.27713498359045385,
              "minimum": 0.19517157124934661,
              "negative": 0,
              "positive": 0.2215220209934142,
              "signed": 0.2215220209934142
            },
            "Rgeom_covariance": {
              "initial": 0.0018501169467063764,
              "last": 0.00695377944756806,
              "maximum": 0.00695377944756806,
              "minimum": 0.0011658511099469626,
              "negative": 0,
              "positive": 0.002846240174272171,
              "signed": 0.002846240174272171
            },
            "Rgeom_weighted": {
              "initial": 0.27528486664374746,
              "last": 0.18821779180177856,
              "maximum": 0.27528486664374746,
              "minimum": 0.18821779180177856,
              "negative": 0,
              "positive": 0.21867578081914202,
              "signed": 0.21867578081914202
            },
            "U": {
              "initial": 1.0067257154335256,
              "last": 1.006713406761044,
              "maximum": 1.0067257154335256,
              "minimum": 1.006713406761044,
              "negative": 0,
              "positive": 0.906047781503172,
              "signed": 0.906047781503172
            },
            "Uprime": {
              "initial": -0.00001279584056512384,
              "last": -0.000015418974604926917,
              "maximum": -0.00001279584056512384,
              "minimum": -0.000015418974604926917,
              "negative": -0.000012309869992034008,
              "positive": 0,
              "signed": -0.000012309869992034008
            },
            "Vp_nu": {
              "initial": 5.326945887872936e-9,
              "last": -0.000002298496453111804,
              "maximum": 5.326945887872936e-9,
              "minimum": -0.000002298496453111804,
              "negative": -0.0000010641500084750663,
              "positive": 1.3317364719682342e-10,
              "signed": -0.0000010640168348278694
            },
            "Vs_over_Z": {
              "initial": 0.2495708458350869,
              "last": 0.17187161476788243,
              "maximum": 0.2495708458350869,
              "minimum": 0.17187161476788243,
              "negative": 0,
              "positive": 0.1984475870427171,
              "signed": 0.1984475870427171
            },
            "Z": {
              "initial": 1.02123371565697,
              "last": 1.2305855678037292,
              "maximum": 1.2305855678037292,
              "minimum": 1.02123371565697,
              "negative": 0,
              "positive": 0.98244849232401,
              "signed": 0.98244849232401
            },
            "Zprime": {
              "initial": 0.0032337016043264767,
              "last": 0.4619852728995515,
              "maximum": 0.4619852728995515,
              "minimum": 0.0032337016043264767,
              "negative": 0,
              "positive": 0.20935184167300358,
              "signed": 0.20935184167300358
            },
            "de": {
              "initial": 0.000009966496769110483,
              "last": 0.000013442019495342477,
              "maximum": 0.000013442019495342477,
              "minimum": 0.000009956457167951539,
              "negative": 0,
              "positive": 0.000009936302641300334,
              "signed": 0.000009936302641300334
            },
            "geom_direct": {
              "initial": 0.2770997753704608,
              "last": 0.15336517774438543,
              "maximum": 0.2770997753704608,
              "minimum": 0.15336517774438543,
              "negative": 0,
              "positive": 0.20723206035603045,
              "signed": 0.20723206035603045
            },
            "geom_identity_error": {
              "initial": 5.551115123125783e-17,
              "last": -1.6653345369377348e-16,
              "maximum": 6.661338147750939e-16,
              "minimum": -5.551115123125783e-16,
              "negative": -1.2767564783189302e-16,
              "positive": 1.4432899320127033e-16,
              "signed": 1.6653345369377326e-17
            },
            "geom_net": {
              "initial": 0.27709977537046077,
              "last": 0.1533651777443856,
              "maximum": 0.27709977537046077,
              "minimum": 0.1533651777443856,
              "negative": 0,
              "positive": 0.20723206035603045,
              "signed": 0.20723206035603045
            },
            "geom_viscous": {
              "initial": -4.4898918446716536e-7,
              "last": 0.00002635905197098267,
              "maximum": 0.00002635905197098267,
              "minimum": -4.4898918446716536e-7,
              "negative": -1.1224729611679135e-8,
              "positive": 0.0000109881790092785,
              "signed": 0.00001097695427966682
            },
            "native_omitted_N_H2_relative": {
              "initial": 5.647052578707902e-13,
              "last": 1.5861458026870987e-11,
              "maximum": 1.5861458026870987e-11,
              "minimum": 5.647052578707902e-13,
              "negative": 0,
              "positive": 1.5336123133276706e-12,
              "signed": 1.5336123133276706e-12
            },
            "p": {
              "initial": 0.00159064809471117,
              "last": 0.18771951331768633,
              "maximum": 0.18771951331768633,
              "minimum": 0.00159064809471117,
              "negative": 0,
              "positive": 0.0932232509025149,
              "signed": 0.0932232509025149
            },
            "p0": {
              "initial": 6.992196031058438e-7,
              "last": 6.952022976561344e-7,
              "maximum": 6.992196031058438e-7,
              "minimum": 6.612758662324854e-7,
              "negative": 0,
              "positive": 6.06298330466115e-7,
              "signed": 6.06298330466115e-7
            },
            "p_plus_x": {
              "initial": -0.0033794946519830056,
              "last": 0.20389344272646118,
              "maximum": 0.20389344272646118,
              "minimum": -0.0033794946519830056,
              "negative": -0.00008448736629957515,
              "positive": 0.09906444868348803,
              "signed": 0.09897996131718846
            },
            "pb": {
              "initial": 0.0000034971190779598145,
              "last": 0.00000356175514395495,
              "maximum": 0.00000356175514395495,
              "minimum": 0.000003316145889733255,
              "negative": 0,
              "positive": 0.000003052098809486069,
              "signed": 0.000003052098809486069
            },
            "physical_viscous_stock": {
              "initial": 0.00004331772582906152,
              "last": 0.00005897037659936596,
              "maximum": 0.00005897037659936596,
              "minimum": 0.00004330193849621834,
              "negative": 0,
              "positive": 0.000043412038462173005,
              "signed": 0.000043412038462173005
            },
            "physical_viscous_stock_prime": {
              "initial": -0.0000013345889956770604,
              "last": 0.000038161383939292844,
              "maximum": 0.000038161383939292844,
              "minimum": -0.0000013345889956770604,
              "negative": -3.3364724891926513e-8,
              "positive": 0.00001568857790631347,
              "signed": 0.000015655213181421546
            },
            "pprime": {
              "initial": 0.24956902022027475,
              "last": 0.13663139579349798,
              "maximum": 0.24956902022027475,
              "minimum": 0.13663139579349798,
              "negative": 0,
              "positive": 0.18609178543449162,
              "signed": 0.18609178543449162
            },
            "pressure_in_negative_stretch": {
              "initial": 7.579053524068435e-7,
              "last": -6.9821332530350915e-9,
              "maximum": 0.0000011998752420984281,
              "minimum": -3.6688968105118326e-8,
              "negative": -7.543374005423564e-9,
              "positive": 1.1408734535465856e-7,
              "signed": 1.06543971349235e-7
            },
            "pressure_in_positive_stretch": {
              "initial": -5.868574930099988e-8,
              "last": 7.021844309091695e-7,
              "maximum": 7.195219360887208e-7,
              "minimum": -5.234865116068213e-7,
              "negative": -2.7641469312866065e-8,
              "positive": 5.273958284297461e-7,
              "signed": 4.997543591168801e-7
            },
            "pressure_jerk.p0_t": {
              "initial": -1.8687496766825706e-7,
              "last": 1.1533203647069441e-7,
              "maximum": 1.1533203647069441e-7,
              "minimum": -1.8687496766825706e-7,
              "negative": -3.812383088721886e-8,
              "positive": 3.4028669245315025e-8,
              "signed": -4.095161641903837e-9
            },
            "pressure_jerk.pw_t": {
              "initial": -3.500705519365723e-7,
              "last": 4.646319065905668e-7,
              "maximum": 4.646319065905668e-7,
              "minimum": -3.500705519365723e-7,
              "negative": -6.915923184406389e-8,
              "positive": 1.2739096932641844e-7,
              "signed": 5.8231737482354546e-8
            },
            "pw": {
              "initial": 0.000001420766232245018,
              "last": 0.0000014790334979292714,
              "maximum": 0.0000014790334979292714,
              "minimum": 0.0000013519936971211626,
              "negative": 0,
              "positive": 0.0000012480996868479605,
              "signed": 0.0000012480996868479605
            },
            "viscous_mean_return": {
              "initial": -2.7184894545677117e-7,
              "last": 0.0000011926354462493473,
              "maximum": 0.0000011926354462493473,
              "minimum": -2.7184894545677117e-7,
              "negative": -2.520865451800814e-8,
              "positive": 4.0438028199974313e-7,
              "signed": 3.79171627481735e-7
            },
            "x": {
              "initial": -0.0049701427466941756,
              "last": 0.01617392940877485,
              "maximum": 0.01617392940877485,
              "minimum": -0.0049701427466941756,
              "negative": -0.0004605746871502356,
              "positive": 0.0062172851018237755,
              "signed": 0.005756710414673539
            },
            "xprime": {
              "initial": 0.02753075515018607,
              "last": 0.01673378195088746,
              "maximum": 0.02753075515018607,
              "minimum": 0.01673378195088746,
              "negative": 0,
              "positive": 0.0211402749215388,
              "signed": 0.0211402749215388
            },
            "z_e": {
              "initial": 0.000001364072216685452,
              "last": 0.0000013794224367484389,
              "maximum": 0.0000013794224367484389,
              "minimum": 0.0000012937574238087873,
              "negative": 0,
              "positive": 0.000001188830190033328,
              "signed": 0.000001188830190033328
            },
            "z_eprime": {
              "initial": -3.4405639823045536e-7,
              "last": 3.0818053429048034e-7,
              "maximum": 3.0818053429048034e-7,
              "minimum": -3.4405639823045536e-7,
              "negative": -7.04583973111144e-8,
              "positive": 8.571417907505998e-8,
              "signed": 1.525578176394556e-8
            }
          },
          "nu": 0.000006264893319202176,
          "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
          "viscosity_jets": false
        },
        "events": {
          "P": [],
          "Pprime": [],
          "Zprime": [],
          "K": [
            [
              0.15,
              0.2,
              -0.0019014744461416891,
              0.0009405420314422685
            ]
          ],
          "Kprime": [],
          "Cp": [
            [
              0.15,
              0.2,
              -0.0019450467405496537,
              0.0008966851421428661
            ]
          ],
          "Cpprime": [],
          "Bprime": [
            [
              0.15,
              0.2,
              -0.004035523383655649,
              0.0020058730136470826
            ]
          ]
        },
        "pressure_jerk_events": {
          "p0_t": [
            [
              0.4,
              0.45,
              -6.734611214338087e-9,
              1.2492884204565998e-8
            ]
          ],
          "pw_t": [
            [
              0.35000000000000003,
              0.4,
              -3.2307004325497676e-8,
              1.6718559711894175e-8
            ]
          ]
        },
        "last": {
          "A": 1.9613157771280822,
          "A_prime": 1.913569495259655,
          "B": 2.995849773580362,
          "B_prod": 1.2388469892746659,
          "Be": 2.161633973374968,
          "Beprime": 0.06980800368190497,
          "Beprime_error": 1.1102230246251565e-16,
          "Bprime": 0.07434419726579561,
          "Bprime_error": 2.0539125955565396e-15,
          "C0": 0.8342158002053941,
          "C0prime": 0.004536193583890638,
          "Cp": 0.03490314491637686,
          "Cpprime": 0.03726321990786651,
          "Cpprime_identity_error": -3.400058012914542e-16,
          "Cpprime_terms": {
            "mean_drift": -0.026208005507835766,
            "positive_covariance": 0.015031525897219735,
            "pressure": 0.0000014790334979292714,
            "q2": 0.04843845436518934,
            "viscous_directional": -2.3388020438803482e-7
          },
          "Db": 3.75090610561631,
          "Dbprime": 2.3647757112646475,
          "I": 1.774235929233168,
          "Iprime": 1.4840505833931144,
          "J_e": 8.70589197453366e-7,
          "K": 0.03496211529297623,
          "Kprime": 0.0373013812918058,
          "Kprime_error": -3.400058012914542e-16,
          "Kprime_terms": null,
          "P": 0.23100492388388474,
          "P_negative": -0.000003178446943807728,
          "P_positive": 0.23100810233082852,
          "Pprime": 0.25486027436100006,
          "Qgeom": 0.04183413197936874,
          "Qmin": 0.017619307840114506,
          "RK_viscous": 0.00005936908896869708,
          "Rg": 0.05036597750849123,
          "Rg_covariance": 0.015031525897219735,
          "Rg_weighted": 0.035334451611271495,
          "Rgeom": 0.19517157124934661,
          "Rgeom_covariance": 0.00695377944756806,
          "Rgeom_weighted": 0.18821779180177856,
          "U": 1.006713406761044,
          "Uprime": -0.000015418974604926917,
          "Vp_nu": -0.000002298496453111804,
          "Vs_over_Z": 0.17187161476788243,
          "Z": 1.2305855678037292,
          "Zprime": 0.4619852728995515,
          "centered_stretching_covariance": [
            [
              0.14298602873698857,
              -0.0006119127615453907,
              7.968620838381321e-8
            ],
            [
              -0.0006119127615453907,
              0.014567921957312989,
              -0.000012781365609694422
            ],
            [
              7.968620838381321e-8,
              -0.000012781365609694422,
              0.014317664073580871
            ]
          ],
          "centered_stretching_covariance_eigenvalues": [
            0.01431700540676508,
            0.014565664923566387,
            0.14298894443755095
          ],
          "centered_stretching_rank1_fraction": 0.8319520627688385,
          "de": 0.000013442019495342477,
          "density": {
            "omega_grid_max": 1.7006904930857425,
            "rho_grid_max": 2.3503836132535705,
            "rho_mass_above": {
              "1": 0.6764297657221859,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_above": {
              "1": 0.44859375,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_quantiles": {
              "50": 0.9193276338135288,
              "90": 1.8105409245140207,
              "99": 2.156497300059068,
              "99.9": 2.3276342389873497
            },
            "scale_c": 1.2223792387576935,
            "scale_m": 1.5938069066001757,
            "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
          },
          "diag_grid": 160,
          "field_file": "state_000900.npz",
          "field_sha": "0b022afcf59447b641ddcff65ad79ea371ac90356c2b300e11e8df26064c07d8",
          "geom_direct": 0.15336517774438543,
          "geom_identity_error": -1.6653345369377348e-16,
          "geom_net": 0.1533651777443856,
          "geom_viscous": 0.00002635905197098267,
          "k": 0.18770952828744508,
          "native_omitted_N_H2_relative": 1.5861458026870987e-11,
          "p": 0.18771951331768633,
          "p0": 6.952022976561344e-7,
          "p_plus_x": 0.20389344272646118,
          "pb": 0.00000356175514395495,
          "pfield_zero_mass": 0,
          "physical_viscous_stock": 0.00005897037659936596,
          "physical_viscous_stock_prime": 0.000038161383939292844,
          "pprime": 0.13663139579349798,
          "pressure_in_negative_stretch": -6.9821332530350915e-9,
          "pressure_in_positive_stretch": 7.021844309091695e-7,
          "pressure_jerk": {
            "p0_t": 1.1533203647069441e-7,
            "p0_t_error": null,
            "pw_t": 4.646319065905668e-7,
            "pw_t_error": null
          },
          "pw": 0.0000014790334979292714,
          "t": 0.9,
          "viscous_mean_return": 0.0000011926354462493473,
          "vorticity_q2": 0.25486686053395047,
          "x": 0.01617392940877485,
          "xprime": 0.01673378195088746,
          "z_e": 0.0000013794224367484389,
          "z_eprime": 3.0818053429048034e-7
        }
      },
      "N80-half": {
        "summary": {
          "K": 26,
          "N": 80,
          "T": 0.9,
          "T0": 0,
          "dt": 0.0005,
          "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
          "gates": {
            "U_relative_max": 0.000012226440917104163,
            "energy_balance_residual": 1.1995654849213805e-13,
            "max_H2_edge": 4.4242635034136526e-23,
            "max_cfl": 0.009150308383574361,
            "periodic_small_Z_gate_sampled": null
          },
          "integrals": {
            "A": {
              "initial": 1.208745546890901,
              "last": 1.9613157771281955,
              "maximum": 1.9613157771281955,
              "minimum": 1.208745546890901,
              "negative": 0,
              "positive": 1.3017309875215741,
              "signed": 1.3017309875215741
            },
            "A_prime": {
              "initial": 0.0026506124591108406,
              "last": 1.913569495259782,
              "maximum": 1.913569495259782,
              "minimum": 0.0026506124591108406,
              "negative": 0,
              "positive": 0.7529088953173064,
              "signed": 0.7529088953173064
            },
            "B": {
              "initial": 2.969528938393466,
              "last": 2.9958497735803897,
              "maximum": 2.9958497735803897,
              "minimum": 2.9674901377589595,
              "negative": 0,
              "positive": 2.677834106769962,
              "signed": 2.677834106769962
            },
            "B_endpoint_error": 0.00000955679212726046,
            "B_prod": {
              "initial": 1.0281022430196007,
              "last": 1.2388469892746754,
              "maximum": 1.2388469892746754,
              "minimum": 1.0281022430196007,
              "negative": 0,
              "positive": 0.9890501131661668,
              "signed": 0.9890501131661668
            },
            "Be": {
              "initial": 2.1369641981183216,
              "last": 2.161633973374991,
              "maximum": 2.161633973374991,
              "minimum": 2.135027574702096,
              "negative": 0,
              "positive": 1.9281753342628494,
              "signed": 1.9281753342628494
            },
            "Beprime": {
              "initial": -0.02132722640554955,
              "last": 0.06980800368189533,
              "maximum": 0.06980800368189533,
              "minimum": -0.02132722640554955,
              "negative": -0.0019825325467015477,
              "positive": 0.02664327517104976,
              "signed": 0.02466074262434821
            },
            "Beprime_error": {
              "initial": 1.27675647831893e-15,
              "last": 1.6653345369377348e-16,
              "maximum": 1.8002092871949316e-15,
              "minimum": -1.7139067942650854e-15,
              "negative": -3.1528599175878464e-16,
              "positive": 2.6470796041233596e-16,
              "signed": -5.057803134644871e-17
            },
            "Bprime": {
              "initial": -0.02256828536394699,
              "last": 0.07434419726578503,
              "maximum": 0.07434419726578503,
              "minimum": -0.02256828536394699,
              "negative": -0.002090031609514164,
              "positive": 0.02840131000431064,
              "signed": 0.02631127839479648
            },
            "Bprime_error": {
              "initial": 1.891195533509915e-14,
              "last": 2.0539125955565396e-15,
              "maximum": 2.1638073277596703e-14,
              "minimum": -2.03517758201599e-14,
              "negative": -4.134886877338317e-15,
              "positive": 3.746070294241566e-15,
              "signed": -3.888165830967506e-16
            },
            "Cp": {
              "initial": -0.010664334835051973,
              "last": 0.03490314491637202,
              "maximum": 0.03490314491637202,
              "minimum": -0.010664334835051973,
              "negative": -0.0009914052617867265,
              "positive": 0.013320954729322373,
              "signed": 0.012329549467535646
            },
            "Cpprime": {
              "initial": 0.058939572051731545,
              "last": 0.03726321990786495,
              "maximum": 0.058939572051731545,
              "minimum": 0.03726321990786495,
              "negative": 0,
              "positive": 0.04556035662637857,
              "signed": 0.04556035662637857
            },
            "Cpprime.mean_drift": {
              "initial": 0.00006785281554694951,
              "last": -0.026208005507832272,
              "maximum": 0.0005105730947498809,
              "minimum": -0.026208005507832272,
              "negative": -0.007802253142067175,
              "positive": 0.0000640471459459061,
              "signed": -0.007738205996121269
            },
            "Cpprime.positive_covariance": {
              "initial": 0.003953633677443509,
              "last": 0.015031525897219568,
              "maximum": 0.015031525897219568,
              "minimum": 0.0024891242677338105,
              "negative": 0,
              "positive": 0.006111271349376185,
              "signed": 0.006111271349376185
            },
            "Cpprime.pressure": {
              "initial": 0.000001420766232245018,
              "last": 0.000001479033497929172,
              "maximum": 0.000001479033497929172,
              "minimum": 0.0000013519936971210953,
              "negative": 0,
              "positive": 0.0000012480996868479017,
              "signed": 0.0000012480996868479017
            },
            "Cpprime.q2": {
              "initial": 0.054916015450003415,
              "last": 0.04843845436518454,
              "maximum": 0.054916015450003415,
              "minimum": 0.04843845436518454,
              "negative": 0,
              "positive": 0.04718586291895832,
              "signed": 0.04718586291895832
            },
            "Cpprime.viscous_directional": {
              "initial": 6.493425051812065e-7,
              "last": -2.338802043870078e-7,
              "maximum": 6.493425051812065e-7,
              "minimum": -2.338802043870078e-7,
              "negative": -2.704506376178036e-8,
              "positive": 2.0729954225406485e-7,
              "signed": 1.8025447849228447e-7
            },
            "Cpprime_identity_error": {
              "initial": 2.42861286636753e-16,
              "last": -4.3021142204224816e-16,
              "maximum": 1.3600232051658168e-15,
              "minimum": -1.3808398868775384e-15,
              "negative": -2.8865798640254076e-16,
              "positive": 2.7287200277115173e-16,
              "signed": -1.5785983631388996e-17
            },
            "Db": {
              "initial": 2.78248984993558,
              "last": 3.7509061056163966,
              "maximum": 3.7509061056163966,
              "minimum": 2.779026702901836,
              "negative": 0,
              "positive": 2.773678297249765,
              "signed": 2.773678297249765
            },
            "Dbprime": {
              "initial": -0.13711641363467453,
              "last": 2.3647757112646572,
              "maximum": 2.3647757112646572,
              "minimum": -0.13711641363467453,
              "negative": -0.0035161479673842966,
              "positive": 0.9720204844440629,
              "signed": 0.9685043364766786
            },
            "I": {
              "initial": 1.2341933079026735,
              "last": 1.774235929233379,
              "maximum": 1.774235929233379,
              "minimum": 1.2313482427407885,
              "negative": 0,
              "positive": 1.2508747007005234,
              "signed": 1.2508747007005234
            },
            "Iprime": {
              "initial": -0.09155217079029154,
              "last": 1.4840505833928268,
              "maximum": 1.4840505833928268,
              "minimum": -0.09155217079029154,
              "negative": -0.003411612858602615,
              "positive": 0.5437065094828363,
              "signed": 0.5402948966242336
            },
            "J_e": {
              "initial": -3.533507576006208e-7,
              "last": 8.705891974576098e-7,
              "maximum": 8.705891974576098e-7,
              "minimum": -3.533507576006208e-7,
              "negative": -4.0456360707018954e-8,
              "positive": 3.1762351695383004e-7,
              "signed": 2.771671562468111e-7
            },
            "K": {
              "initial": -0.010621017109222912,
              "last": 0.034962115292971385,
              "maximum": 0.034962115292971385,
              "minimum": -0.010621017109222912,
              "negative": -0.0009838092504463904,
              "positive": 0.013356770756444212,
              "signed": 0.01237296150599782
            },
            "K_endpoint_error": 0.000007120562634306549,
            "Kprime": {
              "initial": 0.05893823746273587,
              "last": 0.03730138129180424,
              "maximum": 0.05893823746273587,
              "minimum": 0.03730138129180424,
              "negative": 0,
              "positive": 0.04557601183955999,
              "signed": 0.04557601183955999
            },
            "P": {
              "initial": 0.001624423464064568,
              "last": 0.23100492388388721,
              "maximum": 0.23100492388388721,
              "minimum": 0.001624423464064568,
              "negative": 0,
              "positive": 0.10468407604226995,
              "signed": 0.10468407604226995
            },
            "P_negative": {
              "initial": -0.018683007687010082,
              "last": -0.0000031784469437571145,
              "maximum": -0.0000031784469437571145,
              "minimum": -0.018683007687010082,
              "negative": -0.0011763175753159822,
              "positive": 0,
              "signed": -0.0011763175753159822
            },
            "P_positive": {
              "initial": 0.02030743115107465,
              "last": 0.23100810233083094,
              "maximum": 0.23100810233083094,
              "minimum": 0.02030743115107465,
              "negative": 0,
              "positive": 0.10586039361758594,
              "signed": 0.10586039361758594
            },
            "Pprime": {
              "initial": 0.25487344151371644,
              "last": 0.2548602743610014,
              "maximum": 0.25487344151371644,
              "minimum": 0.2548602743610014,
              "negative": 0,
              "positive": 0.22938049940417116,
              "signed": 0.22938049940417116
            },
            "Qgeom": {
              "initial": 0.000036123303025298464,
              "last": 0.04183413197936809,
              "maximum": 0.04183413197936809,
              "minimum": 0.000036123303025298464,
              "negative": 0,
              "positive": 0.014302126421853339,
              "signed": 0.014302126421853339
            },
            "Qmin": {
              "initial": 0.0000012650806806041375,
              "last": 0.0176193078401147,
              "maximum": 0.0176193078401147,
              "minimum": 0.0000012650806806041375,
              "negative": 0,
              "positive": 0.006177671944860633,
              "signed": 0.006177671944860633
            },
            "RK_viscous": {
              "initial": -3.899258414590329e-7,
              "last": 0.000059369088968698816,
              "maximum": 0.000059369088968698816,
              "minimum": -3.899258414590329e-7,
              "negative": -9.748146036475822e-9,
              "positive": 0.000025047079874984247,
              "signed": 0.00002503733172894777
            },
            "Rg": {
              "initial": 0.0589035755352204,
              "last": 0.05036597750848796,
              "maximum": 0.0589035755352204,
              "minimum": 0.05036597750848796,
              "negative": 0,
              "positive": 0.04942803127027388,
              "signed": 0.04942803127027388
            },
            "Rgeom": {
              "initial": 0.27713498359045385,
              "last": 0.19517157124934448,
              "maximum": 0.27713498359045385,
              "minimum": 0.19517157124934448,
              "negative": 0,
              "positive": 0.22152202099341312,
              "signed": 0.22152202099341312
            },
            "Rgeom_covariance": {
              "initial": 0.0018501169467063764,
              "last": 0.006953779447567908,
              "maximum": 0.006953779447567908,
              "minimum": 0.0011658511099469626,
              "negative": 0,
              "positive": 0.002846240174272129,
              "signed": 0.002846240174272129
            },
            "Rgeom_weighted": {
              "initial": 0.27528486664374746,
              "last": 0.18821779180177656,
              "maximum": 0.27528486664374746,
              "minimum": 0.18821779180177656,
              "negative": 0,
              "positive": 0.218675780819141,
              "signed": 0.218675780819141
            },
            "U": {
              "initial": 1.0067257154335256,
              "last": 1.0067134067610464,
              "maximum": 1.0067257154335256,
              "minimum": 1.0067134067610464,
              "negative": 0,
              "positive": 0.9060477815031738,
              "signed": 0.9060477815031738
            },
            "Uprime": {
              "initial": -0.00001279584056512384,
              "last": -0.00001541897460491981,
              "maximum": -0.00001279584056512384,
              "minimum": -0.00001541897460491981,
              "negative": -0.000012309869992037338,
              "positive": 0,
              "signed": -0.000012309869992037338
            },
            "Vp_nu": {
              "initial": 5.326945887872936e-9,
              "last": -0.0000022984964531118933,
              "maximum": 5.326945887872936e-9,
              "minimum": -0.0000022984964531118933,
              "negative": -0.0000010641500084751466,
              "positive": 1.3317364719682342e-10,
              "signed": -0.0000010640168348279497
            },
            "Vs_over_Z": {
              "initial": 0.2495708458350869,
              "last": 0.17187161476788204,
              "maximum": 0.2495708458350869,
              "minimum": 0.17187161476788204,
              "negative": 0,
              "positive": 0.19844758704271717,
              "signed": 0.19844758704271717
            },
            "Z": {
              "initial": 1.02123371565697,
              "last": 1.2305855678037356,
              "maximum": 1.2305855678037356,
              "minimum": 1.02123371565697,
              "negative": 0,
              "positive": 0.9824484923240131,
              "signed": 0.9824484923240131
            },
            "Zprime": {
              "initial": 0.0032337016043264767,
              "last": 0.46198527289955643,
              "maximum": 0.46198527289955643,
              "minimum": 0.0032337016043264767,
              "negative": 0,
              "positive": 0.2093518416730057,
              "signed": 0.2093518416730057
            },
            "de": {
              "initial": 0.000009966496769110483,
              "last": 0.00001344201949534289,
              "maximum": 0.00001344201949534289,
              "minimum": 0.000009956457167951564,
              "negative": 0,
              "positive": 0.000009936302641300554,
              "signed": 0.000009936302641300554
            },
            "geom_direct": {
              "initial": 0.2770997753704608,
              "last": 0.1533651777443839,
              "maximum": 0.2770997753704608,
              "minimum": 0.1533651777443839,
              "negative": 0,
              "positive": 0.20723206035602945,
              "signed": 0.20723206035602945
            },
            "geom_identity_error": {
              "initial": 5.551115123125783e-17,
              "last": -2.220446049250313e-16,
              "maximum": 6.661338147750939e-16,
              "minimum": -5.551115123125783e-16,
              "negative": -1.2212453270876723e-16,
              "positive": 1.3322676295501878e-16,
              "signed": 1.1102230246251548e-17
            },
            "geom_net": {
              "initial": 0.27709977537046077,
              "last": 0.15336517774438413,
              "maximum": 0.27709977537046077,
              "minimum": 0.15336517774438413,
              "negative": 0,
              "positive": 0.20723206035602945,
              "signed": 0.20723206035602945
            },
            "geom_viscous": {
              "initial": -4.4898918446716536e-7,
              "last": 0.000026359051970982954,
              "maximum": 0.000026359051970982954,
              "minimum": -4.4898918446716536e-7,
              "negative": -1.1224729611679135e-8,
              "positive": 0.000010988179009279028,
              "signed": 0.000010976954279667348
            },
            "native_omitted_N_H2_relative": {
              "initial": 5.647052578707902e-13,
              "last": 1.586104359288399e-11,
              "maximum": 1.586104359288399e-11,
              "minimum": 5.647052578707902e-13,
              "negative": 0,
              "positive": 1.5359055533590762e-12,
              "signed": 1.5359055533590762e-12
            },
            "p": {
              "initial": 0.00159064809471117,
              "last": 0.18771951331768735,
              "maximum": 0.18771951331768735,
              "minimum": 0.00159064809471117,
              "negative": 0,
              "positive": 0.09322325090251547,
              "signed": 0.09322325090251547
            },
            "p0": {
              "initial": 6.992196031058438e-7,
              "last": 6.952022976561201e-7,
              "maximum": 6.992196031058438e-7,
              "minimum": 6.612758662324863e-7,
              "negative": 0,
              "positive": 6.062983304661114e-7,
              "signed": 6.062983304661114e-7
            },
            "p_plus_x": {
              "initial": -0.0033794946519830056,
              "last": 0.2038934427264598,
              "maximum": 0.2038934427264598,
              "minimum": -0.0033794946519830056,
              "negative": -0.00008448736629957515,
              "positive": 0.09906444868348774,
              "signed": 0.09897996131718817
            },
            "pb": {
              "initial": 0.0000034971190779598145,
              "last": 0.000003561755143954828,
              "maximum": 0.000003561755143954828,
              "minimum": 0.0000033161458897332017,
              "negative": 0,
              "positive": 0.000003052098809486008,
              "signed": 0.000003052098809486008
            },
            "physical_viscous_stock": {
              "initial": 0.00004331772582906152,
              "last": 0.00005897037659936901,
              "maximum": 0.00005897037659936901,
              "minimum": 0.00004330193849621843,
              "negative": 0,
              "positive": 0.000043412038462174245,
              "signed": 0.000043412038462174245
            },
            "physical_viscous_stock_prime": {
              "initial": -0.0000013345889956770604,
              "last": 0.00003816138393929323,
              "maximum": 0.00003816138393929323,
              "minimum": -0.0000013345889956770604,
              "negative": -3.3364724891926513e-8,
              "positive": 0.00001568857790631395,
              "signed": 0.000015655213181422024
            },
            "pprime": {
              "initial": 0.24956902022027475,
              "last": 0.1366313957934972,
              "maximum": 0.24956902022027475,
              "minimum": 0.1366313957934972,
              "negative": 0,
              "positive": 0.18609178543449156,
              "signed": 0.18609178543449156
            },
            "pressure_in_negative_stretch": {
              "initial": 7.579053524068435e-7,
              "last": -6.982133253033831e-9,
              "maximum": 0.0000011998752420984328,
              "minimum": -3.668896810512208e-8,
              "negative": -7.5433740054229e-9,
              "positive": 1.1408734535465888e-7,
              "signed": 1.0654397134923598e-7
            },
            "pressure_in_positive_stretch": {
              "initial": -5.868574930099988e-8,
              "last": 7.021844309091541e-7,
              "maximum": 7.195219360887266e-7,
              "minimum": -5.234865116068236e-7,
              "negative": -2.764146931286618e-8,
              "positive": 5.273958284297416e-7,
              "signed": 4.997543591168754e-7
            },
            "pressure_jerk.p0_t": {
              "initial": -1.8687496766825706e-7,
              "last": 1.1533203647372311e-7,
              "maximum": 1.1533203647372311e-7,
              "minimum": -1.8687496766825706e-7,
              "negative": -3.812383088719982e-8,
              "positive": 3.402866924545092e-8,
              "signed": -4.095161641748899e-9
            },
            "pressure_jerk.pw_t": {
              "initial": -3.500705519365723e-7,
              "last": 4.646319065932554e-7,
              "maximum": 4.646319065932554e-7,
              "minimum": -3.500705519365723e-7,
              "negative": -6.915923184399944e-8,
              "positive": 1.2739096932650796e-7,
              "signed": 5.823173748250851e-8
            },
            "pw": {
              "initial": 0.000001420766232245018,
              "last": 0.000001479033497929172,
              "maximum": 0.000001479033497929172,
              "minimum": 0.0000013519936971210953,
              "negative": 0,
              "positive": 0.0000012480996868479017,
              "signed": 0.0000012480996868479017
            },
            "viscous_mean_return": {
              "initial": -2.7184894545677117e-7,
              "last": 0.0000011926354462492135,
              "maximum": 0.0000011926354462492135,
              "minimum": -2.7184894545677117e-7,
              "negative": -2.5208654518008713e-8,
              "positive": 4.0438028199970157e-7,
              "signed": 3.791716274816928e-7
            },
            "x": {
              "initial": -0.0049701427466941756,
              "last": 0.01617392940877244,
              "maximum": 0.01617392940877244,
              "minimum": -0.0049701427466941756,
              "negative": -0.00046057468715024485,
              "positive": 0.006217285101822946,
              "signed": 0.0057567104146727015
            },
            "xprime": {
              "initial": 0.02753075515018607,
              "last": 0.016733781950886706,
              "maximum": 0.02753075515018607,
              "minimum": 0.016733781950886706,
              "negative": 0,
              "positive": 0.021140274921537926,
              "signed": 0.021140274921537926
            },
            "z_e": {
              "initial": 0.000001364072216685452,
              "last": 0.0000013794224367483713,
              "maximum": 0.0000013794224367483713,
              "minimum": 0.0000012937574238087532,
              "negative": 0,
              "positive": 0.0000011888301900332933,
              "signed": 0.0000011888301900332933
            },
            "z_eprime": {
              "initial": -3.4405639823045536e-7,
              "last": 3.0818053429475553e-7,
              "maximum": 3.0818053429475553e-7,
              "minimum": -3.4405639823045536e-7,
              "negative": -7.04583973110572e-8,
              "positive": 8.571417907523059e-8,
              "signed": 1.5255781764173406e-8
            }
          },
          "nu": 0.000006264893319202176,
          "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
          "viscosity_jets": false
        },
        "events": {
          "P": [],
          "Pprime": [],
          "Zprime": [],
          "K": [
            [
              0.15,
              0.2,
              -0.0019014744461419372,
              0.0009405420314418578
            ]
          ],
          "Kprime": [],
          "Cp": [
            [
              0.15,
              0.2,
              -0.001945046740549902,
              0.0008966851421424549
            ]
          ],
          "Cpprime": [],
          "Bprime": [
            [
              0.15,
              0.2,
              -0.004035523383656215,
              0.002005873013646152
            ]
          ]
        },
        "pressure_jerk_events": {
          "p0_t": [
            [
              0.4,
              0.45,
              -6.7346112142229584e-9,
              1.249288420466126e-8
            ]
          ],
          "pw_t": [
            [
              0.35000000000000003,
              0.4,
              -3.230700432378236e-8,
              1.6718559712227003e-8
            ]
          ]
        },
        "last": {
          "A": 1.9613157771281955,
          "A_prime": 1.913569495259782,
          "B": 2.9958497735803897,
          "B_prod": 1.2388469892746754,
          "Be": 2.161633973374991,
          "Beprime": 0.06980800368189533,
          "Beprime_error": 1.6653345369377348e-16,
          "Bprime": 0.07434419726578503,
          "Bprime_error": 2.0539125955565396e-15,
          "C0": 0.8342158002053985,
          "C0prime": 0.004536193583889708,
          "Cp": 0.03490314491637202,
          "Cpprime": 0.03726321990786495,
          "Cpprime_identity_error": -4.3021142204224816e-16,
          "Cpprime_terms": {
            "mean_drift": -0.026208005507832272,
            "positive_covariance": 0.015031525897219568,
            "pressure": 0.000001479033497929172,
            "q2": 0.04843845436518454,
            "viscous_directional": -2.338802043870078e-7
          },
          "Db": 3.7509061056163966,
          "Dbprime": 2.3647757112646572,
          "I": 1.774235929233379,
          "Iprime": 1.4840505833928268,
          "J_e": 8.705891974576098e-7,
          "K": 0.034962115292971385,
          "Kprime": 0.03730138129180424,
          "Kprime_error": -4.3021142204224816e-16,
          "Kprime_terms": null,
          "P": 0.23100492388388721,
          "P_negative": -0.0000031784469437571145,
          "P_positive": 0.23100810233083094,
          "Pprime": 0.2548602743610014,
          "Qgeom": 0.04183413197936809,
          "Qmin": 0.0176193078401147,
          "RK_viscous": 0.000059369088968698816,
          "Rg": 0.05036597750848796,
          "Rg_covariance": 0.015031525897219568,
          "Rg_weighted": 0.03533445161126839,
          "Rgeom": 0.19517157124934448,
          "Rgeom_covariance": 0.006953779447567908,
          "Rgeom_weighted": 0.18821779180177656,
          "U": 1.0067134067610464,
          "Uprime": -0.00001541897460491981,
          "Vp_nu": -0.0000022984964531118933,
          "Vs_over_Z": 0.17187161476788204,
          "Z": 1.2305855678037356,
          "Zprime": 0.46198527289955643,
          "centered_stretching_covariance": [
            [
              0.14298602873698796,
              -0.0006119127615454316,
              7.96862083866998e-8
            ],
            [
              -0.0006119127615454316,
              0.014567921957313174,
              -0.000012781365609694483
            ],
            [
              7.96862083866998e-8,
              -0.000012781365609694483,
              0.014317664073580923
            ]
          ],
          "centered_stretching_covariance_eigenvalues": [
            0.014317005406765133,
            0.014565664923566571,
            0.14298894443755034
          ],
          "centered_stretching_rank1_fraction": 0.8319520627688368,
          "de": 0.00001344201949534289,
          "density": {
            "omega_grid_max": 1.700690493085745,
            "rho_grid_max": 2.3503836132535656,
            "rho_mass_above": {
              "1": 0.6764297657221806,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_above": {
              "1": 0.44859375,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_quantiles": {
              "50": 0.9193276338132751,
              "90": 1.8105409245140176,
              "99": 2.156497300059063,
              "99.9": 2.3276342389873443
            },
            "scale_c": 1.222379238757697,
            "scale_m": 1.5938069066002594,
            "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
          },
          "diag_grid": 160,
          "field_file": "state_001800.npz",
          "field_sha": "54fc815feaf25e66af125fed27fdc573b0205fb0510f66b3b3b9cf44f89b2660",
          "geom_direct": 0.1533651777443839,
          "geom_identity_error": -2.220446049250313e-16,
          "geom_net": 0.15336517774438413,
          "geom_viscous": 0.000026359051970982954,
          "k": 0.1877095282874461,
          "native_omitted_N_H2_relative": 1.586104359288399e-11,
          "p": 0.18771951331768735,
          "p0": 6.952022976561201e-7,
          "p_plus_x": 0.2038934427264598,
          "pb": 0.000003561755143954828,
          "pfield_zero_mass": 0,
          "physical_viscous_stock": 0.00005897037659936901,
          "physical_viscous_stock_prime": 0.00003816138393929323,
          "pprime": 0.1366313957934972,
          "pressure_in_negative_stretch": -6.982133253033831e-9,
          "pressure_in_positive_stretch": 7.021844309091541e-7,
          "pressure_jerk": {
            "p0_t": 1.1533203647372311e-7,
            "p0_t_error": null,
            "pw_t": 4.646319065932554e-7,
            "pw_t_error": null
          },
          "pw": 0.000001479033497929172,
          "t": 0.9,
          "viscous_mean_return": 0.0000011926354462492135,
          "vorticity_q2": 0.25486686053395174,
          "x": 0.01617392940877244,
          "xprime": 0.016733781950886706,
          "z_e": 0.0000013794224367483713,
          "z_eprime": 3.0818053429475553e-7
        }
      },
      "N96-spatial": {
        "summary": {
          "K": 31,
          "N": 96,
          "T": 0.9,
          "T0": 0,
          "dt": 0.001,
          "field_sha": "5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972",
          "gates": {
            "U_relative_max": 0.000012226440919309777,
            "energy_balance_residual": 4.769897686193996e-13,
            "max_H2_edge": 1.0295318416686142e-26,
            "max_cfl": 0.021960734036301773,
            "periodic_small_Z_gate_sampled": null
          },
          "integrals": {
            "A": {
              "initial": 1.208745546890901,
              "last": 1.9613157771280827,
              "maximum": 1.9613157771280827,
              "minimum": 1.208745546890901,
              "negative": 0,
              "positive": 1.3017309875215384,
              "signed": 1.3017309875215384
            },
            "A_prime": {
              "initial": 0.002650612459110731,
              "last": 1.913569495259654,
              "maximum": 1.913569495259654,
              "minimum": 0.002650612459110731,
              "negative": 0,
              "positive": 0.7529088953172537,
              "signed": 0.7529088953172537
            },
            "B": {
              "initial": 2.9695289383934655,
              "last": 2.995849773580362,
              "maximum": 2.995849773580362,
              "minimum": 2.967490137758952,
              "negative": 0,
              "positive": 2.6778341067699487,
              "signed": 2.6778341067699487
            },
            "B_endpoint_error": 0.000009556792096195033,
            "B_prod": {
              "initial": 1.0281022430196005,
              "last": 1.2388469892746656,
              "maximum": 1.2388469892746656,
              "minimum": 1.0281022430196005,
              "negative": 0,
              "positive": 0.9890501131661615,
              "signed": 0.9890501131661615
            },
            "Be": {
              "initial": 2.1369641981183225,
              "last": 2.161633973374968,
              "maximum": 2.161633973374968,
              "minimum": 2.135027574702089,
              "negative": 0,
              "positive": 1.9281753342628385,
              "signed": 1.9281753342628385
            },
            "Beprime": {
              "initial": -0.02132722640555083,
              "last": 0.06980800368190472,
              "maximum": 0.06980800368190472,
              "minimum": -0.02132722640555083,
              "negative": -0.0019825325467015043,
              "positive": 0.026643275171053065,
              "signed": 0.024660742624351563
            },
            "Beprime_error": {
              "initial": 3.469446951953614e-18,
              "last": -9.71445146547012e-17,
              "maximum": 7.632783294297951e-17,
              "minimum": -2.7755575615628914e-16,
              "negative": -5.033950686850198e-17,
              "positive": 1.1535911115245765e-17,
              "signed": -3.8803595753256214e-17
            },
            "Bprime": {
              "initial": -0.022568285363965934,
              "last": 0.07434419726579343,
              "maximum": 0.07434419726579343,
              "minimum": -0.022568285363965934,
              "negative": -0.002090031609514052,
              "positive": 0.02840131000431451,
              "signed": 0.026311278394800457
            },
            "Bprime_error": {
              "initial": -2.0816681711721685e-17,
              "last": -9.71445146547012e-17,
              "maximum": 1.249000902703301e-16,
              "minimum": -3.5388358909926865e-16,
              "negative": -7.209944447028604e-17,
              "positive": 2.8579569266717893e-17,
              "signed": -4.351987520356816e-17
            },
            "Cp": {
              "initial": -0.010664334835051976,
              "last": 0.03490314491637684,
              "maximum": 0.03490314491637684,
              "minimum": -0.010664334835051976,
              "negative": -0.0009914052617867055,
              "positive": 0.01332095472932402,
              "signed": 0.012329549467537317
            },
            "Cpprime": {
              "initial": 0.058939572051731275,
              "last": 0.03726321990786697,
              "maximum": 0.058939572051731275,
              "minimum": 0.03726321990786697,
              "negative": 0,
              "positive": 0.045560356626380215,
              "signed": 0.045560356626380215
            },
            "Cpprime.mean_drift": {
              "initial": 0.00006785281554694955,
              "last": -0.02620800550783575,
              "maximum": 0.0005105730947498646,
              "minimum": -0.02620800550783575,
              "negative": -0.007802253142068097,
              "positive": 0.00006404714594590292,
              "signed": -0.007738205996122193
            },
            "Cpprime.positive_covariance": {
              "initial": 0.003953633677443509,
              "last": 0.01503152589721973,
              "maximum": 0.01503152589721973,
              "minimum": 0.002489124267733794,
              "negative": 0,
              "positive": 0.006111271349376227,
              "signed": 0.006111271349376227
            },
            "Cpprime.pressure": {
              "initial": 0.0000014207662322450175,
              "last": 0.0000014790334979295505,
              "maximum": 0.0000014790334979295505,
              "minimum": 0.0000013519936971212028,
              "negative": 0,
              "positive": 0.0000012480996868480321,
              "signed": 0.0000012480996868480321
            },
            "Cpprime.q2": {
              "initial": 0.05491601545000355,
              "last": 0.04843845436518937,
              "maximum": 0.05491601545000355,
              "minimum": 0.04843845436518937,
              "negative": 0,
              "positive": 0.04718586291896083,
              "signed": 0.04718586291896083
            },
            "Cpprime.viscous_directional": {
              "initial": 6.49342505181206e-7,
              "last": -2.338802043880428e-7,
              "maximum": 6.49342505181206e-7,
              "minimum": -2.338802043880428e-7,
              "negative": -2.7045063761982143e-8,
              "positive": 2.0729954225384147e-7,
              "signed": 1.8025447849185933e-7
            },
            "Cpprime_identity_error": {
              "initial": -1.5959455978986625e-16,
              "last": 7.632783294297951e-17,
              "maximum": 2.5673907444456745e-16,
              "minimum": -1.8735013540549517e-16,
              "negative": -3.833738881908744e-17,
              "positive": 4.666406150377611e-17,
              "signed": 8.326672684688675e-18
            },
            "Db": {
              "initial": 2.7824898499355886,
              "last": 3.750906105616311,
              "maximum": 3.750906105616311,
              "minimum": 2.7790267029018394,
              "negative": 0,
              "positive": 2.773678297249733,
              "signed": 2.773678297249733
            },
            "Dbprime": {
              "initial": -0.13711641363391575,
              "last": 2.3647757112647203,
              "maximum": 2.3647757112647203,
              "minimum": -0.13711641363391575,
              "negative": -0.0035161479674336946,
              "positive": 0.9720204844440601,
              "signed": 0.9685043364766264
            },
            "I": {
              "initial": 1.2341933079029006,
              "last": 1.7742359292331797,
              "maximum": 1.7742359292331797,
              "minimum": 1.231348242740931,
              "negative": 0,
              "positive": 1.2508747007003982,
              "signed": 1.2508747007003982
            },
            "Iprime": {
              "initial": -0.09155217075864036,
              "last": 1.4840505833965265,
              "maximum": 1.4840505833965265,
              "minimum": -0.09155217075864036,
              "negative": -0.003411612859813883,
              "positive": 0.5437065094833821,
              "signed": 0.5402948966235682
            },
            "J_e": {
              "initial": -3.5335075760073066e-7,
              "last": 8.705891974579882e-7,
              "maximum": 8.705891974579882e-7,
              "minimum": -3.5335075760073066e-7,
              "negative": -4.0456360707014607e-8,
              "positive": 3.17623516953601e-7,
              "signed": 2.771671562465864e-7
            },
            "K": {
              "initial": -0.010621017109222914,
              "last": 0.03496211529297621,
              "maximum": 0.03496211529297621,
              "minimum": -0.010621017109222914,
              "negative": -0.0009838092504463694,
              "positive": 0.01335677075644586,
              "signed": 0.01237296150599949
            },
            "K_endpoint_error": 0.000007120562637491501,
            "Kprime": {
              "initial": 0.0589382374627357,
              "last": 0.037301381291806275,
              "maximum": 0.0589382374627357,
              "minimum": 0.037301381291806275,
              "negative": 0,
              "positive": 0.04557601183956163,
              "signed": 0.04557601183956163
            },
            "P": {
              "initial": 0.001624423464064568,
              "last": 0.23100492388388466,
              "maximum": 0.23100492388388466,
              "minimum": 0.001624423464064568,
              "negative": 0,
              "positive": 0.10468407604226887,
              "signed": 0.10468407604226887
            },
            "P_negative": {
              "initial": -0.01868266329889625,
              "last": -0.0000032129856434253457,
              "maximum": -0.0000032129856434253457,
              "minimum": -0.01868266329889625,
              "negative": -0.0011763570111294507,
              "positive": 0,
              "signed": -0.0011763570111294507
            },
            "P_positive": {
              "initial": 0.02030708676296081,
              "last": 0.23100813686952812,
              "maximum": 0.23100813686952812,
              "minimum": 0.02030708676296081,
              "negative": 0,
              "positive": 0.10586043305339833,
              "signed": 0.10586043305339833
            },
            "Pprime": {
              "initial": 0.2548734415137164,
              "last": 0.254860274361,
              "maximum": 0.2548734415137164,
              "minimum": 0.254860274361,
              "negative": 0,
              "positive": 0.22938049940417019,
              "signed": 0.22938049940417019
            },
            "Qgeom": {
              "initial": 0.00003612330302529844,
              "last": 0.04183413197936873,
              "maximum": 0.04183413197936873,
              "minimum": 0.00003612330302529844,
              "negative": 0,
              "positive": 0.014302126421853455,
              "signed": 0.014302126421853455
            },
            "Qmin": {
              "initial": 0.0000012650806806041382,
              "last": 0.017619307840114503,
              "maximum": 0.017619307840114503,
              "minimum": 0.0000012650806806041382,
              "negative": 0,
              "positive": 0.006177671944860555,
              "signed": 0.006177671944860555
            },
            "RK_viscous": {
              "initial": -3.8992584135527473e-7,
              "last": 0.00005936908896870749,
              "maximum": 0.00005936908896870749,
              "minimum": -3.8992584135527473e-7,
              "negative": -9.74814603388187e-9,
              "positive": 0.00002504707987497784,
              "signed": 0.00002503733172894396
            },
            "Rg": {
              "initial": 0.058903575535220534,
              "last": 0.050365977508491255,
              "maximum": 0.058903575535220534,
              "minimum": 0.050365977508491255,
              "negative": 0,
              "positive": 0.049428031270275966,
              "signed": 0.049428031270275966
            },
            "Rgeom": {
              "initial": 0.2771349835904538,
              "last": 0.19517157124934664,
              "maximum": 0.2771349835904538,
              "minimum": 0.19517157124934664,
              "negative": 0,
              "positive": 0.22152202099341417,
              "signed": 0.22152202099341417
            },
            "Rgeom_covariance": {
              "initial": 0.0018501169467063756,
              "last": 0.0069537794475680575,
              "maximum": 0.0069537794475680575,
              "minimum": 0.0011658511099469587,
              "negative": 0,
              "positive": 0.002846240174272169,
              "signed": 0.002846240174272169
            },
            "Rgeom_weighted": {
              "initial": 0.2752848666437474,
              "last": 0.18821779180177858,
              "maximum": 0.2752848666437474,
              "minimum": 0.18821779180177858,
              "negative": 0,
              "positive": 0.21867578081914202,
              "signed": 0.21867578081914202
            },
            "U": {
              "initial": 1.0067257154335256,
              "last": 1.006713406761044,
              "maximum": 1.0067257154335256,
              "minimum": 1.006713406761044,
              "negative": 0,
              "positive": 0.9060477815031719,
              "signed": 0.9060477815031719
            },
            "Uprime": {
              "initial": -0.000012795840565124051,
              "last": -0.000015418974604935405,
              "maximum": -0.000012795840565124051,
              "minimum": -0.000015418974604935405,
              "negative": -0.000012309869992051936,
              "positive": 0,
              "signed": -0.000012309869992051936
            },
            "Vp_nu": {
              "initial": 5.3269458878729396e-9,
              "last": -0.0000022984964531118035,
              "maximum": 5.3269458878729396e-9,
              "minimum": -0.0000022984964531118035,
              "negative": -0.000001064150008475066,
              "positive": 1.331736471968235e-10,
              "signed": -0.0000010640168348278692
            },
            "Vs_over_Z": {
              "initial": 0.24957084583508696,
              "last": 0.17187161476788246,
              "maximum": 0.24957084583508696,
              "minimum": 0.17187161476788246,
              "negative": 0,
              "positive": 0.19844758704271714,
              "signed": 0.19844758704271714
            },
            "Z": {
              "initial": 1.0212337156569697,
              "last": 1.230585567803729,
              "maximum": 1.230585567803729,
              "minimum": 1.0212337156569697,
              "negative": 0,
              "positive": 0.9824484923240098,
              "signed": 0.9824484923240098
            },
            "Zprime": {
              "initial": 0.0032337016043264646,
              "last": 0.4619852728995513,
              "maximum": 0.4619852728995513,
              "minimum": 0.0032337016043264646,
              "negative": 0,
              "positive": 0.2093518416730035,
              "signed": 0.2093518416730035
            },
            "de": {
              "initial": 0.000009966496769110837,
              "last": 0.000013442019495342497,
              "maximum": 0.000013442019495342497,
              "minimum": 0.000009956457167951788,
              "negative": 0,
              "positive": 0.000009936302641300339,
              "signed": 0.000009936302641300339
            },
            "geom_direct": {
              "initial": 0.2770997753704607,
              "last": 0.15336517774438566,
              "maximum": 0.2770997753704607,
              "minimum": 0.15336517774438566,
              "negative": 0,
              "positive": 0.2072320603560304,
              "signed": 0.2072320603560304
            },
            "geom_identity_error": {
              "initial": 0,
              "last": 0,
              "maximum": 5.551115123125783e-17,
              "minimum": -1.3877787807814457e-16,
              "negative": -1.942890293094024e-17,
              "positive": 2.7755575615628915e-18,
              "signed": -1.6653345369377347e-17
            },
            "geom_net": {
              "initial": 0.2770997753704607,
              "last": 0.15336517774438566,
              "maximum": 0.2770997753704607,
              "minimum": 0.15336517774438566,
              "negative": 0,
              "positive": 0.2072320603560304,
              "signed": 0.2072320603560304
            },
            "geom_viscous": {
              "initial": -4.4898918441861824e-7,
              "last": 0.000026359051970987487,
              "maximum": 0.000026359051970987487,
              "minimum": -4.4898918441861824e-7,
              "negative": -1.1224729610465457e-8,
              "positive": 0.00001098817900927624,
              "signed": 0.000010976954279665777
            },
            "native_omitted_N_H2_relative": {
              "initial": 7.272284070641966e-13,
              "last": 8.416201045033485e-13,
              "maximum": 8.469205001576116e-13,
              "minimum": 7.272284070641966e-13,
              "negative": 0,
              "positive": 7.327807339182395e-13,
              "signed": 7.327807339182395e-13
            },
            "p": {
              "initial": 0.0015906480947111704,
              "last": 0.1877195133176863,
              "maximum": 0.1877195133176863,
              "minimum": 0.0015906480947111704,
              "negative": 0,
              "positive": 0.09322325090251488,
              "signed": 0.09322325090251488
            },
            "p0": {
              "initial": 6.992196031058433e-7,
              "last": 6.952022976565851e-7,
              "maximum": 6.992196031058433e-7,
              "minimum": 6.612758662325183e-7,
              "negative": 0,
              "positive": 6.062983304662146e-7,
              "signed": 6.062983304662146e-7
            },
            "p_plus_x": {
              "initial": -0.0033794946519830043,
              "last": 0.20389344272646115,
              "maximum": 0.20389344272646115,
              "minimum": -0.0033794946519830043,
              "negative": -0.00008448736629957511,
              "positive": 0.09906444868348799,
              "signed": 0.0989799613171884
            },
            "pb": {
              "initial": 0.0000034971190779598145,
              "last": 0.000003561755143956575,
              "maximum": 0.000003561755143956575,
              "minimum": 0.000003316145889733398,
              "negative": 0,
              "positive": 0.0000030520988094864372,
              "signed": 0.0000030520988094864372
            },
            "physical_viscous_stock": {
              "initial": 0.000043317725829062285,
              "last": 0.000058970376599366024,
              "maximum": 0.000058970376599366024,
              "minimum": 0.00004330193849621889,
              "negative": 0,
              "positive": 0.00004341203846217302,
              "signed": 0.00004341203846217302
            },
            "physical_viscous_stock_prime": {
              "initial": -0.0000013345889955733033,
              "last": 0.000038161383939303957,
              "maximum": 0.000038161383939303957,
              "minimum": -0.0000013345889955733033,
              "negative": -3.336472488933259e-8,
              "positive": 0.00001568857790630828,
              "signed": 0.000015655213181418947
            },
            "pprime": {
              "initial": 0.24956902022027475,
              "last": 0.13663139579349798,
              "maximum": 0.24956902022027475,
              "minimum": 0.13663139579349798,
              "negative": 0,
              "positive": 0.18609178543449165,
              "signed": 0.18609178543449165
            },
            "pressure_in_negative_stretch": {
              "initial": 6.684411362075575e-7,
              "last": -5.563859914276483e-9,
              "maximum": 0.0000011968878033783858,
              "minimum": -9.04481449911808e-9,
              "negative": -4.723641518307949e-9,
              "positive": 1.1451429761964839e-7,
              "signed": 1.0979065610134043e-7
            },
            "pressure_in_positive_stretch": {
              "initial": 3.077846689828616e-8,
              "last": 7.007661575708615e-7,
              "maximum": 7.007661575708615e-7,
              "minimum": -5.204990728867734e-7,
              "negative": -2.602495364433867e-8,
              "positive": 5.225326280092127e-7,
              "signed": 4.965076743648741e-7
            },
            "pressure_jerk.p0_t": {
              "initial": -1.868749676682259e-7,
              "last": 1.1533203647371837e-7,
              "maximum": 1.1533203647371837e-7,
              "minimum": -1.868749676682259e-7,
              "negative": -3.812383088717851e-8,
              "positive": 3.4028669245281204e-8,
              "signed": -4.095161641897297e-9
            },
            "pressure_jerk.pw_t": {
              "initial": -3.5007055193687476e-7,
              "last": 4.646319065935198e-7,
              "maximum": 4.646319065935198e-7,
              "minimum": -3.5007055193687476e-7,
              "negative": -6.915923184398816e-8,
              "positive": 1.2739096932621579e-7,
              "signed": 5.8231737482227636e-8
            },
            "pw": {
              "initial": 0.0000014207662322450175,
              "last": 0.0000014790334979295505,
              "maximum": 0.0000014790334979295505,
              "minimum": 0.0000013519936971212028,
              "negative": 0,
              "positive": 0.0000012480996868480321,
              "signed": 0.0000012480996868480321
            },
            "viscous_mean_return": {
              "initial": -2.7184894545677816e-7,
              "last": 0.0000011926354462493484,
              "maximum": 0.0000011926354462493484,
              "minimum": -2.7184894545677816e-7,
              "negative": -2.5208654518008273e-8,
              "positive": 4.0438028199974233e-7,
              "signed": 3.791716274817341e-7
            },
            "x": {
              "initial": -0.004970142746694175,
              "last": 0.016173929408774844,
              "maximum": 0.016173929408774844,
              "minimum": -0.004970142746694175,
              "negative": -0.0004605746871502352,
              "positive": 0.006217285101823764,
              "signed": 0.00575671041467353
            },
            "xprime": {
              "initial": 0.027530755150185975,
              "last": 0.016733781950887677,
              "maximum": 0.027530755150185975,
              "minimum": 0.016733781950887677,
              "negative": 0,
              "positive": 0.02114027492153877,
              "signed": 0.02114027492153877
            },
            "z_e": {
              "initial": 0.000001364072216685451,
              "last": 0.0000013794224367490187,
              "maximum": 0.0000013794224367490187,
              "minimum": 0.000001293757423808839,
              "negative": 0,
              "positive": 0.0000011888301900334605,
              "signed": 0.0000011888301900334605
            },
            "z_eprime": {
              "initial": -3.4405639823056526e-7,
              "last": 3.081805342948663e-7,
              "maximum": 3.081805342948663e-7,
              "minimum": -3.4405639823056526e-7,
              "negative": -7.04583973110401e-8,
              "positive": 8.571417907493286e-8,
              "signed": 1.5255781763892767e-8
            }
          },
          "nu": 0.000006264893319202176,
          "scope": "Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.",
          "viscosity_jets": false
        },
        "events": {
          "P": [],
          "Pprime": [],
          "Zprime": [],
          "K": [
            [
              0.15,
              0.2,
              -0.0019014744461416746,
              0.0009405420314422681
            ]
          ],
          "Kprime": [],
          "Cp": [
            [
              0.15,
              0.2,
              -0.0019450467405496387,
              0.0008966851421428648
            ]
          ],
          "Cpprime": [],
          "Bprime": [
            [
              0.15,
              0.2,
              -0.00403552338367723,
              0.002005873013641207
            ]
          ]
        },
        "pressure_jerk_events": {
          "p0_t": [
            [
              0.4,
              0.45,
              -6.734611214364321e-9,
              1.2492884205096327e-8
            ]
          ],
          "pw_t": [
            [
              0.35000000000000003,
              0.4,
              -3.2307004325187086e-8,
              1.6718559711830525e-8
            ]
          ]
        },
        "last": {
          "A": 1.9613157771280827,
          "A_prime": 1.913569495259654,
          "B": 2.995849773580362,
          "B_prod": 1.2388469892746656,
          "Be": 2.161633973374968,
          "Beprime": 0.06980800368190472,
          "Beprime_error": -9.71445146547012e-17,
          "Bprime": 0.07434419726579343,
          "Bprime_error": -9.71445146547012e-17,
          "C0": 0.8342158002053942,
          "C0prime": 0.004536193583888709,
          "Cp": 0.03490314491637684,
          "Cpprime": 0.03726321990786697,
          "Cpprime_identity_error": 7.632783294297951e-17,
          "Cpprime_terms": {
            "mean_drift": -0.02620800550783575,
            "positive_covariance": 0.01503152589721973,
            "pressure": 0.0000014790334979295505,
            "q2": 0.04843845436518937,
            "viscous_directional": -2.338802043880428e-7
          },
          "Db": 3.750906105616311,
          "Dbprime": 2.3647757112647203,
          "I": 1.7742359292331797,
          "Iprime": 1.4840505833965265,
          "J_e": 8.705891974579882e-7,
          "K": 0.03496211529297621,
          "Kprime": 0.037301381291806275,
          "Kprime_error": 7.632783294297951e-17,
          "Kprime_terms": null,
          "P": 0.23100492388388466,
          "P_negative": -0.0000032129856434253457,
          "P_positive": 0.23100813686952812,
          "Pprime": 0.254860274361,
          "Qgeom": 0.04183413197936873,
          "Qmin": 0.017619307840114503,
          "RK_viscous": 0.00005936908896870749,
          "Rg": 0.050365977508491255,
          "Rg_covariance": 0.01503152589721973,
          "Rg_weighted": 0.03533445161127152,
          "Rgeom": 0.19517157124934664,
          "Rgeom_covariance": 0.0069537794475680575,
          "Rgeom_weighted": 0.18821779180177858,
          "U": 1.006713406761044,
          "Uprime": -0.000015418974604935405,
          "Vp_nu": -0.0000022984964531118035,
          "Vs_over_Z": 0.17187161476788246,
          "Z": 1.230585567803729,
          "Zprime": 0.4619852728995513,
          "centered_stretching_covariance": [
            [
              0.1429860287369886,
              -0.0006119127615453911,
              7.968620838678043e-8
            ],
            [
              -0.0006119127615453911,
              0.014567921957312985,
              -0.000012781365609694444
            ],
            [
              7.968620838678043e-8,
              -0.000012781365609694444,
              0.01431766407358087
            ]
          ],
          "centered_stretching_covariance_eigenvalues": [
            0.014317005406765079,
            0.014565664923566382,
            0.142988944437551
          ],
          "centered_stretching_rank1_fraction": 0.8319520627688386,
          "de": 0.000013442019495342497,
          "density": {
            "omega_grid_max": 1.7006904930857665,
            "rho_grid_max": 2.3503836132536375,
            "rho_mass_above": {
              "1": 0.6759680925284806,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_above": {
              "1": 0.4481336805555556,
              "4": 0,
              "16": 0,
              "64": 0
            },
            "rho_volume_quantiles": {
              "50": 0.9191908279328648,
              "90": 1.8107528515604627,
              "99": 2.1571401924435305,
              "99.9": 2.3318225092329063
            },
            "scale_c": 1.2223792387576933,
            "scale_m": 1.5938069066001763,
            "scope": "Actual padded-grid density/max proxies, not certified continuum L-infinity"
          },
          "diag_grid": 192,
          "field_file": "state_000900.npz",
          "field_sha": "b45d5c231cee5d197333db1dc4ccc319556de096e425967d1ac5c30474731574",
          "geom_direct": 0.15336517774438566,
          "geom_identity_error": 0,
          "geom_net": 0.15336517774438566,
          "geom_viscous": 0.000026359051970987487,
          "k": 0.18770952828744505,
          "native_omitted_N_H2_relative": 8.416201045033485e-13,
          "p": 0.1877195133176863,
          "p0": 6.952022976565851e-7,
          "p_plus_x": 0.20389344272646115,
          "pb": 0.000003561755143956575,
          "pfield_zero_mass": 0,
          "physical_viscous_stock": 0.000058970376599366024,
          "physical_viscous_stock_prime": 0.000038161383939303957,
          "pprime": 0.13663139579349798,
          "pressure_in_negative_stretch": -5.563859914276483e-9,
          "pressure_in_positive_stretch": 7.007661575708615e-7,
          "pressure_jerk": {
            "p0_t": 1.1533203647371837e-7,
            "p0_t_error": null,
            "pw_t": 4.646319065935198e-7,
            "pw_t_error": null
          },
          "pw": 0.0000014790334979295505,
          "t": 0.9,
          "viscous_mean_return": 0.0000011926354462493484,
          "vorticity_q2": 0.2548668605339504,
          "x": 0.016173929408774844,
          "xprime": 0.016733781950887677,
          "z_e": 0.0000013794224367490187,
          "z_eprime": 3.081805342948663e-7
        }
      }
    }
  },
  "verdict": {
    "scope": "Actual periodic finite Galerkin frozen full field model verdict. No continuum remainder or inference from a finite smooth viscosity limit.",
    "level": "quadruple",
    "lanes": {
      "N80-primary": [
        {
          "t": 0.6,
          "actual_separation": 0.000030015552255060424,
          "first_model_error": 2.2547991777856393e-9,
          "second_model_error": 1.6013115447067844e-13,
          "model_difference": 2.254950657812846e-9,
          "actual_Pprime": 0.2548652390870842,
          "actual_Kprime": 0.04812546796129495,
          "actual_geometry": 0.21239919173791122
        },
        {
          "t": 0.65,
          "actual_separation": 0.00003252451815906674,
          "first_model_error": 2.731564451662483e-9,
          "second_model_error": 2.1839628321071934e-13,
          "model_difference": 2.7317710451364744e-9,
          "actual_Pprime": 0.25486447864661954,
          "actual_Kprime": 0.046632480757727766,
          "actual_geometry": 0.20305310383566164
        },
        {
          "t": 0.7000000000000001,
          "actual_separation": 0.00003503812957861401,
          "first_model_error": 3.2732140230646275e-9,
          "second_model_error": 2.92781148760394e-13,
          "model_difference": 3.273491025572135e-9,
          "actual_Pprime": 0.2548636947537363,
          "actual_Kprime": 0.04501290680752564,
          "actual_geometry": 0.1934168508962579
        },
        {
          "t": 0.75,
          "actual_separation": 0.00003755790019123319,
          "first_model_error": 3.885271653179873e-9,
          "second_model_error": 3.8658947820122696e-13,
          "model_difference": 3.88563753832759e-9,
          "actual_Pprime": 0.25486288489704434,
          "actual_Kprime": 0.04326564673598264,
          "actual_geometry": 0.18356182304479746
        },
        {
          "t": 0.8,
          "actual_separation": 0.00004008559850459113,
          "first_model_error": 4.573496291695164e-9,
          "second_model_error": 5.037033559330947e-13,
          "model_difference": 4.573973267061779e-9,
          "actual_Pprime": 0.2548620465604145,
          "actual_Kprime": 0.04139327688324766,
          "actual_geometry": 0.17355752575486183
        },
        {
          "t": 0.85,
          "actual_separation": 0.0000426232457178104,
          "first_model_error": 5.343869888187098e-9,
          "second_model_error": 6.4842781240559e-13,
          "model_difference": 5.344484292486883e-9,
          "actual_Pprime": 0.2548611772232899,
          "actual_Kprime": 0.039401998827080155,
          "actual_geometry": 0.16347081056724763
        },
        {
          "t": 0.9,
          "actual_separation": 0.00004517310716843428,
          "first_model_error": 6.202588825042773e-9,
          "second_model_error": 8.257400534051228e-13,
          "model_difference": 6.203371775073038e-9,
          "actual_Pprime": 0.25486027436100006,
          "actual_Kprime": 0.0373013812918058,
          "actual_geometry": 0.1533651777443856
        }
      ],
      "N80-half": [
        {
          "t": 0.6,
          "actual_separation": 0.000030015552255444435,
          "first_model_error": 2.254799000225895e-9,
          "second_model_error": 1.6039141955042863e-13,
          "model_difference": 2.254950657812899e-9,
          "actual_Pprime": 0.25486523908708486,
          "actual_Kprime": 0.04812546796129242,
          "actual_geometry": 0.21239919173790925
        },
        {
          "t": 0.65,
          "actual_separation": 0.00003252451815943336,
          "first_model_error": 2.731564277185991e-9,
          "second_model_error": 2.1864730093310243e-13,
          "model_difference": 2.731771045136442e-9,
          "actual_Pprime": 0.2548644786466207,
          "actual_Kprime": 0.046632480757724845,
          "actual_geometry": 0.20305310383565983
        },
        {
          "t": 0.7000000000000001,
          "actual_separation": 0.00003503812957917686,
          "first_model_error": 3.2732137953291167e-9,
          "second_model_error": 2.9306891286177596e-13,
          "model_difference": 3.273491025572546e-9,
          "actual_Pprime": 0.2548636947537376,
          "actual_Kprime": 0.04501290680752324,
          "actual_geometry": 0.19341685089625624
        },
        {
          "t": 0.75,
          "actual_separation": 0.00003755790019192751,
          "first_model_error": 3.885271378827364e-9,
          "second_model_error": 3.869085586259979e-13,
          "model_difference": 3.88563753832762e-9,
          "actual_Pprime": 0.2548628848970456,
          "actual_Kprime": 0.04326564673598033,
          "actual_geometry": 0.18356182304479582
        },
        {
          "t": 0.8,
          "actual_separation": 0.00004008559850533051,
          "first_model_error": 4.5734960173186515e-9,
          "second_model_error": 5.040136606346111e-13,
          "model_difference": 4.5739732670647376e-9,
          "actual_Pprime": 0.25486204656041583,
          "actual_Kprime": 0.04139327688324551,
          "actual_geometry": 0.17355752575486014
        },
        {
          "t": 0.85,
          "actual_separation": 0.000042623245718513924,
          "first_model_error": 5.343869597177791e-9,
          "second_model_error": 6.487644983188996e-13,
          "model_difference": 5.344484293044491e-9,
          "actual_Pprime": 0.2548611772232913,
          "actual_Kprime": 0.03940199882707854,
          "actual_geometry": 0.16347081056724616
        },
        {
          "t": 0.9,
          "actual_separation": 0.000045173107169339933,
          "first_model_error": 6.202588480887462e-9,
          "second_model_error": 8.261086826546866e-13,
          "model_difference": 6.2033717750730185e-9,
          "actual_Pprime": 0.2548602743610014,
          "actual_Kprime": 0.03730138129180424,
          "actual_geometry": 0.15336517774438413
        }
      ],
      "N96-spatial": [
        {
          "t": 0.6,
          "actual_separation": 0.000030015552255119303,
          "first_model_error": 2.2547991589518783e-9,
          "second_model_error": 1.601499417503556e-13,
          "model_difference": 2.254950657812846e-9,
          "actual_Pprime": 0.25486523908708414,
          "actual_Kprime": 0.04812546796129373,
          "actual_geometry": 0.2123991917379112
        },
        {
          "t": 0.65,
          "actual_separation": 0.00003252451815912549,
          "first_model_error": 2.731564436702991e-9,
          "second_model_error": 2.1840594091839585e-13,
          "model_difference": 2.731771045136474e-9,
          "actual_Pprime": 0.2548644786466196,
          "actual_Kprime": 0.046632480757727066,
          "actual_geometry": 0.20305310383566164
        },
        {
          "t": 0.7000000000000001,
          "actual_separation": 0.00003503812957867644,
          "first_model_error": 3.273214009091023e-9,
          "second_model_error": 2.92785208311044e-13,
          "model_difference": 3.273491025572135e-9,
          "actual_Pprime": 0.2548636947537363,
          "actual_Kprime": 0.04501290680752647,
          "actual_geometry": 0.19341685089625793
        },
        {
          "t": 0.75,
          "actual_separation": 0.00003755790019130095,
          "first_model_error": 3.885271640248751e-9,
          "second_model_error": 3.865924954460958e-13,
          "model_difference": 3.88563753832759e-9,
          "actual_Pprime": 0.25486288489704434,
          "actual_Kprime": 0.04326564673598275,
          "actual_geometry": 0.1835618230447975
        },
        {
          "t": 0.8,
          "actual_separation": 0.000040085598504651465,
          "first_model_error": 4.573496285880217e-9,
          "second_model_error": 5.03697594757381e-13,
          "model_difference": 4.5739732670617796e-9,
          "actual_Pprime": 0.2548620465604145,
          "actual_Kprime": 0.04139327688324701,
          "actual_geometry": 0.17355752575486189
        },
        {
          "t": 0.85,
          "actual_separation": 0.000042623245717862624,
          "first_model_error": 5.343869885583615e-9,
          "second_model_error": 6.484203897511796e-13,
          "model_difference": 5.344484292486883e-9,
          "actual_Pprime": 0.2548611772232898,
          "actual_Kprime": 0.03940199882708034,
          "actual_geometry": 0.16347081056724772
        },
        {
          "t": 0.9,
          "actual_separation": 0.00004517310716848551,
          "first_model_error": 6.202588823225287e-9,
          "second_model_error": 8.257343737586266e-13,
          "model_difference": 6.203371775073039e-9,
          "actual_Pprime": 0.254860274361,
          "actual_Kprime": 0.037301381291806275,
          "actual_geometry": 0.15336517774438566
        }
      ]
    }
  }
}
``
