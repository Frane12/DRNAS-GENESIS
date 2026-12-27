# C12 full PS bilinear ledger, 12 actual signed snapshots

Run 52178431845: all four native saved-field diagnostic jobs succeeded, time 0,.3,.6 and lanes primary, dt/2, dt/4, independently evolved spatial N64, same exact initial datum (not new PDE). Source bb8f8b322e30ad2e19c791e4fb8d9bf14bea533a, workflow608b78df, admissioncf0937c. Original shifted F is separate and unchanged. PS uses entropy Be instead of B. Full unfiltered instantaneous tangent on zero-padded grids L96/128; not a continuum R³ proof. Unit cutoff constants and sampled M are diagnostic. Qsp and QKsp recovered algebraically from actual raw tangents, not a separately measured spatial partition. All signs retained; no new dissipation or reserve debit.

At t=.60 physical pressure stock E_p falls 2.499867797e-5 -> 2.498628161e-5. Signed transport C=-1.15742810e-9, strain=-3.87380110e-10, differentiated Reynolds=-7.70047990e-10, C−4pE=-1.37970381e-5. Normalized physical pressure stock derivative negative -1.16044583e-5; scalar and normalization reactions are negative contributions (-1.91922476e6 and -331417.059 per s); activation return +3212.357 (much smaller than at origin 2.50114855e8). Signed geometry cross −.06550494 and actual combined N_h −.000654119, not the negative square alone. Huge completed squares −277669743.843 and +277663452.440 nearly cancel, net −6291.40275. Even with this favorable pressure and geometric response, PS net physical +1701.37279 remains positive, while original frozen shifted F +1315.20524. Both must remain distinct. All sampled PS net rates positive but no claim of sign on whole intervals or later. No rigorous integral from three snapshots; especially early activation varies rapidly, so sparse trapezoid not meaningful as cumulative evidence.

All four lane diagnostics agree with max scaled difference (denominator max(1,abs(values))) ≤1.467e−13. Maximum actual relative/absolute identity residuals in computed units below; PS ledger equality checks representation, not a new physics estimate. 

```json
{
  "metrics": {
    "errs": {
      "audit (N48-half, 96, 18000594479, e50e89d3f2c221e26da1c9a9098fcb9e77ad6408d19ea0a166ca9f41b6d64be6)": {
        "max_scaled": 1.698742652068668e-14,
        "field": ".normalization.activation_return"
      },
      "audit (N48-quarter, 96, 18002662028, e8102d38b7a4e2243628dee3df4431a4045400c1942d71bd4d0ab0e3c43a...": {
        "max_scaled": 1.5161049248236808e-14,
        "field": ".joint_geometry.QV_norm2"
      },
      "audit (N64-spatial, 128, 18000749710, b8f63559ca00cf9e974cb0099d389941ecbf0190815b03d18fd9e96e8ed...": {
        "max_scaled": 1.466256068931749e-13,
        "field": ".normalization.eh_s"
      },
      "audit (N48-primary, 96, 17999794745, bc6ffabfc955045f4508fe0fb6a70477fb7ac7831ea820618f015fd24c82...": {
        "max_scaled": 0,
        "field": ""
      }
    },
    "identity": {
      "E_p": 1.7546155153474823e-20,
      "E_h": 1.7546155153474823e-20,
      "donor": 0,
      "Reynolds_legs": 5.3497906116867065e-22,
      "transport_merge": 8.41738991333961e-19,
      "projection_pair": 9.75781955236954e-19,
      "one_square": 9.627606871454031e-15,
      "PS_total_ledger": 2.5555861436401495e-14
    }
  },
  "artifacts": [
    {
      "id": 18004091042,
      "name": "C12-actual-PS-bilinear-N48-half",
      "digest": "sha256:85245fbc7ea20b172afdc3cf584ac4e52de0f4ef83f3ed873edc5b2770d711e1"
    },
    {
      "id": 18003792325,
      "name": "C12-actual-PS-bilinear-N48-quarter",
      "digest": "sha256:31b0d3b6c4e1fbdb4eccd231aedf3ee4a782b33e3f8c313b28f719bfa3e8da59"
    },
    {
      "id": 18002733028,
      "name": "C12-actual-PS-bilinear-N64-spatial",
      "digest": "sha256:f99f9779587f8338c06bbe82559f515442a3352d2b1c7bdb58cd956016e32c36"
    },
    {
      "id": 18001949701,
      "name": "C12-actual-PS-bilinear-N48-primary",
      "digest": "sha256:a5f58c0dc9dcb38d9fd0b7e42bdb61873df9517fd2cf0e85eaf392545deb0abb"
    }
  ],
  "lanes": [
    {
      "lane": "audit (N48-half, 96, 18000594479, e50e89d3f2c221e26da1c9a9098fcb9e77ad6408d19ea0a166ca9f41b6d64be6)",
      "rows": [
        {
          "t": 0,
          "N": 48,
          "L": 96,
          "field_sha": "03e91c8d6c0b120f278060a96a897d7a90253127f2d2814040b277b8b60a29c2",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9999999999999997,
          "Z": 1.0001014332539198,
          "A": 1.0006042828775081,
          "p": 0.0005999603396955693,
          "c": 1.0001014332539202,
          "chi": 1.999096125029897,
          "Y": 3.0755698363473023,
          "xi": 0.4997739290875547,
          "Kc": 1.0004013246615013,
          "De": 1.3897131823009645,
          "cutoffs": {
            "K": 1.0000202858277376,
            "D": 1.0000000000000002,
            "B": 1.000025357348971,
            "M_sampled": 1.0001014332539202,
            "Mprime_diagnostic": 0.00079980067809909,
            "K_log_prime": 0.00015994391198838044,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024998677970304006,
            "Eprime": -2.000494289800602e-8,
            "full_C": -6.000253208747921e-12,
            "full_D": 0.000099994713223953,
            "full_JAA": -4.9567113209696096e-21,
            "C_minus_4pE": -5.99988615612237e-8,
            "normalized_physical_derivative": -6.997509553288974e-8,
            "Eh": 0.000024998677970304006,
            "Ehprime": -2.000494289800602e-8,
            "Dh": 0.000099994713223953,
            "Hnorm2": 0.000099994713223953,
            "edge": 0,
            "C_h": -6.000253208747921e-12,
            "C_low_donor": 0,
            "C_high_donor": -6.000253208747921e-12,
            "JAA": -4.9567113209696096e-21,
            "Pex": 0,
            "Mmotion": 0
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 0,
            "LH": 0,
            "HH": -6.000253208828155e-12
          },
          "joint_geometry": {
            "QG_norm2": 0.013847341340380157,
            "QV_norm2": 56.27960440064727,
            "signed_cross": -0.00006323488775638976,
            "QW_norm2": 56.29338850709989,
            "pressure_G": -0.00008990241088483688,
            "pressure_transport": -1.500063302161611e-8,
            "actual_signed_Nh": -0.000139914768129835,
            "negative_square": -28.146834168318072,
            "positive_square": 28.146694253549946,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 312.420091841391,
            "eh_s": -2186.49995159802,
            "pressure_R_after_damp": -1654.2208147491865,
            "scalar_reaction": 17.149426705584958,
            "normalization_reaction": 780.4148231059035,
            "activation_return": 250114855.03908733,
            "Sp": 159.89865841767207,
            "Sp_s": 250362857.6676124,
            "Ib_s": 1561383.1691330138,
            "PS_net_s": 251924240.8367454,
            "PS_net_physical": 100779.91773289395,
            "original_shifted_F_physical": 2316.310704842803,
            "signed_terms": {
              "spatial_Q_recovered": 1716030.8052587684,
              "spatial_YQK_recovered": 95026.36264078126,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 0,
              "moving_output": 0,
              "negative_completed_square": -175784677.13460532,
              "positive_completed_square": 175783803.32861367,
              "negative_edge": 0,
              "normalization_reaction": -780.4148231059035,
              "scalar_reaction": -17.149426705584958,
              "activation": 250114855.03908733
            },
            "Qsp_recovered": 3433614.091058638,
            "QKsp_recovered": 309111.3274213474
          },
          "identity_errors": {
            "E_p": 6.673693182077827e-21,
            "E_h": 6.673693182077827e-21,
            "donor": 0,
            "Reynolds_legs": 8.023409603694285e-23,
            "transport_merge": 2.5368967642511316e-19,
            "projection_pair": 1.3552527156068805e-20,
            "one_square": 2.920840652675949e-15,
            "PS_total_ledger": 0
          }
        },
        {
          "t": 0.3,
          "N": 48,
          "L": 96,
          "field_sha": "182d5debc99f2611f2582fea39c96f1db172d0d1ac223264425dd5b4fb1d3a00",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9998790735825469,
          "Z": 1.0228359891536922,
          "A": 1.0706721174214997,
          "p": 0.07389771363090657,
          "c": 1.0229596920044453,
          "chi": 360.17235371304605,
          "Y": 39.008300739689616,
          "xi": 0.9972235514755896,
          "Kc": 1.023274074140726,
          "De": 1.4253147507348394,
          "cutoffs": {
            "K": 1.0045260418683006,
            "D": 1.0000725628703429,
            "B": 1.005721560501748,
            "M_sampled": 1.0228359891536924,
            "Mprime_diagnostic": 0.15074221318876052,
            "K_log_prime": 0.029475344001825082,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024992568227349092,
            "Eprime": -2.070378668686537e-8,
            "full_C": -7.097314807185338e-10,
            "full_D": 0.00009997042254414763,
            "full_JAA": -7.325672893731056e-11,
            "C_minus_4pE": -0.000007388284330542868,
            "normalized_physical_derivative": -0.000007070089345809902,
            "Eh": 0.000024992568227349092,
            "Ehprime": -2.070378668686537e-8,
            "Dh": 0.00009997042254414763,
            "Hnorm2": 0.00009997042254414763,
            "edge": 0,
            "C_h": -7.097314807185338e-10,
            "C_low_donor": 0,
            "C_high_donor": -7.097314807185338e-10,
            "JAA": -7.325672893731056e-11,
            "Pex": 4.28415373086854e-73,
            "Mmotion": -3.450244279257241e-70
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -2.3630212158169794e-10,
            "derivative_Reynolds": -4.734293591370849e-10,
            "identity_error": 2.4908476195503046e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": -1.417201657052891e-73,
            "strain": -2.3630212158169794e-10,
            "derivative_Reynolds": -4.734293591370849e-10,
            "identity_error": 2.4908476195503046e-22
          },
          "alternative_Reynolds_legs": {
            "LL": -5.897635785737346e-103,
            "LH": -3.888846585419725e-38,
            "HH": -7.097314807184948e-10
          },
          "joint_geometry": {
            "QG_norm2": 0.45119176109245623,
            "QV_norm2": 56.25951636244274,
            "signed_cross": -0.02960214061287369,
            "QW_norm2": 56.68110598292232,
            "pressure_G": -0.0003765981058613708,
            "pressure_transport": -0.0000017743287017963096,
            "actual_signed_Nh": -0.00042835764583524095,
            "negative_square": -28.340981349106993,
            "positive_square": 28.34055299146116,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 298.57701878458886,
            "eh_s": -215981.42505853449,
            "pressure_R_after_damp": -219767.6535172175,
            "scalar_reaction": 453431.36087927816,
            "normalization_reaction": 214778.96923803166,
            "activation_return": 10104.722135920827,
            "Sp": 491.9037982038765,
            "Sp_s": 2202879.8551985207,
            "Ib_s": 2650384.355222174,
            "PS_net_s": 4853264.210420694,
            "PS_net_physical": 1985.8774647632604,
            "original_shifted_F_physical": 1619.7916440016224,
            "signed_terms": {
              "spatial_Q_recovered": 3148915.02926748,
              "spatial_YQK_recovered": 2367443.4734137882,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 1.2473391437385275e-62,
              "moving_output": -1.0045448915543452e-59,
              "negative_completed_square": -330061128.79649556,
              "positive_completed_square": 330056140.11221635,
              "negative_edge": 0,
              "normalization_reaction": -214778.96923803166,
              "scalar_reaction": -453431.36087927816,
              "activation": 10104.722135920827
            },
            "Qsp_recovered": 3157682.1712724664,
            "QKsp_recovered": 304298.6766890161
          },
          "identity_errors": {
            "E_p": 8.883919778819517e-21,
            "E_h": 8.883919778819517e-21,
            "donor": 0,
            "Reynolds_legs": 3.898088636656143e-23,
            "transport_merge": 2.4775713707188285e-20,
            "projection_pair": 2.168404344971009e-19,
            "one_square": 1.086695837482221e-15,
            "PS_total_ledger": 3.837922413602737e-15
          }
        },
        {
          "t": 0.6,
          "N": 48,
          "L": 96,
          "field_sha": "7a01b5c4947f3f779c836f69a1045b98251abef64c8dd5725fcdc3a0b44cbd11",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9997527208651809,
          "Z": 1.090532728099416,
          "A": 1.2972872382332445,
          "p": 0.13803455147203916,
          "c": 1.0908024607881783,
          "chi": 631.6296412516343,
          "Y": 68.12273510407543,
          "xi": 0.9984167937432157,
          "Kc": 1.090564441245595,
          "De": 1.5303721416869493,
          "cutoffs": {
            "K": 1.0174843563728644,
            "D": 1.0001483968377287,
            "B": 1.0220293753905672,
            "M_sampled": 1.090532728099416,
            "Mprime_diagnostic": 0.3005434770822708,
            "K_log_prime": 0.05511865335872294,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.00002498628161129597,
            "Eprime": -2.1146461654974954e-8,
            "full_C": -1.1574280999736566e-9,
            "full_D": 0.0000999456794299876,
            "full_JAA": -2.558274817312638e-10,
            "C_minus_4pE": -0.000013797038128777171,
            "normalized_physical_derivative": -0.000011604458270946467,
            "Eh": 0.00002498628161129597,
            "Ehprime": -2.1146461654974954e-8,
            "Dh": 0.0000999456794299876,
            "Hnorm2": 0.0000999456794299876,
            "edge": 0,
            "C_h": -1.1574280999736566e-9,
            "C_low_donor": 0,
            "C_high_donor": -1.1574280999736566e-9,
            "JAA": -2.558274817312638e-10,
            "Pex": 2.2535928428001543e-45,
            "Mmotion": -3.248513549299087e-43
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -3.8738010974165597e-10,
            "derivative_Reynolds": -7.700479902322613e-10,
            "identity_error": 2.6076868810734197e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": -1.0315937303220198e-45,
            "strain": -3.8738010974165597e-10,
            "derivative_Reynolds": -7.700479902322613e-10,
            "identity_error": 2.6076868810734197e-22
          },
          "alternative_Reynolds_legs": {
            "LL": -2.368302720898204e-58,
            "LH": -8.234146856903476e-17,
            "HH": -1.157428017632723e-9
          },
          "joint_geometry": {
            "QG_norm2": 1.5633786320899925,
            "QV_norm2": 56.23959588491377,
            "signed_cross": -0.06550494322369588,
            "QW_norm2": 57.73746957378006,
            "pressure_G": -0.000601252221474036,
            "pressure_transport": -0.00000289357024993395,
            "actual_signed_Nh": -0.0006541186314389638,
            "negative_square": -28.869388905521475,
            "positive_square": 28.86873478689003,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 262.55895226158884,
            "eh_s": -332451.8728212675,
            "pressure_R_after_damp": -337708.4617644435,
            "scalar_reaction": 1919224.759993988,
            "normalization_reaction": 331417.0590115471,
            "activation_return": 3212.357212549044,
            "Sp": 797.0790140505269,
            "Sp_s": 2295959.779221579,
            "Ib_s": 1603400.67598553,
            "PS_net_s": 3899360.455207109,
            "PS_net_physical": 1701.3727920160104,
            "original_shifted_F_physical": 1315.205239812744,
            "signed_terms": {
              "spatial_Q_recovered": 2472639.54300812,
              "spatial_YQK_recovered": 3680441.776744872,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 5.418841297911971e-35,
              "moving_output": -7.811162266514847e-33,
              "negative_completed_square": -277669743.84306604,
              "positive_completed_square": 277663452.4403131,
              "negative_edge": 0,
              "normalization_reaction": -331417.0590115471,
              "scalar_reaction": -1919224.759993988,
              "activation": 3212.357212549044
            },
            "Qsp_recovered": 2476560.449006291,
            "QKsp_recovered": 270561.5026593098
          },
          "identity_errors": {
            "E_p": 3.533715576826534e-21,
            "E_h": 3.533715576826534e-21,
            "donor": 0,
            "Reynolds_legs": 5.3497906116867065e-22,
            "transport_merge": 1.9142944607947188e-19,
            "projection_pair": 6.505213034913027e-19,
            "one_square": 6.080422623733206e-15,
            "PS_total_ledger": 1.0150692626608057e-14
          }
        }
      ]
    },
    {
      "lane": "audit (N48-quarter, 96, 18002662028, e8102d38b7a4e2243628dee3df4431a4045400c1942d71bd4d0ab0e3c43a...",
      "rows": [
        {
          "t": 0,
          "N": 48,
          "L": 96,
          "field_sha": "1477f4f1d00e1a3382515e5234d6d44775d07ff54c86125e1b1000320adea7ec",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9999999999999997,
          "Z": 1.0001014332539198,
          "A": 1.0006042828775081,
          "p": 0.0005999603396955693,
          "c": 1.0001014332539202,
          "chi": 1.999096125029897,
          "Y": 3.0755698363473023,
          "xi": 0.4997739290875547,
          "Kc": 1.0004013246615013,
          "De": 1.3897131823009645,
          "cutoffs": {
            "K": 1.0000202858277376,
            "D": 1.0000000000000002,
            "B": 1.000025357348971,
            "M_sampled": 1.0001014332539202,
            "Mprime_diagnostic": 0.00079980067809909,
            "K_log_prime": 0.00015994391198838044,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024998677970304006,
            "Eprime": -2.000494289800602e-8,
            "full_C": -6.000253208747921e-12,
            "full_D": 0.000099994713223953,
            "full_JAA": -4.9567113209696096e-21,
            "C_minus_4pE": -5.99988615612237e-8,
            "normalized_physical_derivative": -6.997509553288974e-8,
            "Eh": 0.000024998677970304006,
            "Ehprime": -2.000494289800602e-8,
            "Dh": 0.000099994713223953,
            "Hnorm2": 0.000099994713223953,
            "edge": 0,
            "C_h": -6.000253208747921e-12,
            "C_low_donor": 0,
            "C_high_donor": -6.000253208747921e-12,
            "JAA": -4.9567113209696096e-21,
            "Pex": 0,
            "Mmotion": 0
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 0,
            "LH": 0,
            "HH": -6.000253208828155e-12
          },
          "joint_geometry": {
            "QG_norm2": 0.013847341340380159,
            "QV_norm2": 56.27960440064727,
            "signed_cross": -0.0000632348877563895,
            "QW_norm2": 56.29338850709989,
            "pressure_G": -0.00008990241088483686,
            "pressure_transport": -1.500063302161611e-8,
            "actual_signed_Nh": -0.00013991476812983498,
            "negative_square": -28.146834168318072,
            "positive_square": 28.146694253549946,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 312.420091841391,
            "eh_s": -2186.49995159802,
            "pressure_R_after_damp": -1654.220814749186,
            "scalar_reaction": 17.149426705584958,
            "normalization_reaction": 780.4148231059035,
            "activation_return": 250114855.03908733,
            "Sp": 159.89865841767207,
            "Sp_s": 250362857.6676124,
            "Ib_s": 1561383.1691330138,
            "PS_net_s": 251924240.8367454,
            "PS_net_physical": 100779.91773289395,
            "original_shifted_F_physical": 2316.310704842803,
            "signed_terms": {
              "spatial_Q_recovered": 1716030.8052587684,
              "spatial_YQK_recovered": 95026.36264078126,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 0,
              "moving_output": 0,
              "negative_completed_square": -175784677.13460532,
              "positive_completed_square": 175783803.32861367,
              "negative_edge": 0,
              "normalization_reaction": -780.4148231059035,
              "scalar_reaction": -17.149426705584958,
              "activation": 250114855.03908733
            },
            "Qsp_recovered": 3433614.091058638,
            "QKsp_recovered": 309111.3274213474
          },
          "identity_errors": {
            "E_p": 6.673693182077827e-21,
            "E_h": 6.673693182077827e-21,
            "donor": 0,
            "Reynolds_legs": 8.023409603694285e-23,
            "transport_merge": 2.5368967642511316e-19,
            "projection_pair": 2.710505431213761e-20,
            "one_square": 2.920813547621637e-15,
            "PS_total_ledger": 0
          }
        },
        {
          "t": 0.3,
          "N": 48,
          "L": 96,
          "field_sha": "f72ce8c8e556660628d940fc941bfe199f0c57ac0c4e69160388574ee0e568b2",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9998790735825434,
          "Z": 1.0228359891536882,
          "A": 1.0706721174214953,
          "p": 0.0738977136309062,
          "c": 1.0229596920044448,
          "chi": 360.17235371304446,
          "Y": 39.0083007396894,
          "xi": 0.9972235514755896,
          "Kc": 1.0232740741407262,
          "De": 1.4253147507348394,
          "cutoffs": {
            "K": 1.0045260418683,
            "D": 1.0000725628703448,
            "B": 1.0057215605017489,
            "M_sampled": 1.0228359891536885,
            "Mprime_diagnostic": 0.1507422131887593,
            "K_log_prime": 0.02947534400182496,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024992568227349018,
            "Eprime": -2.0703786686838916e-8,
            "full_C": -7.097314807185535e-10,
            "full_D": 0.00009997042254414733,
            "full_JAA": -7.325672889259036e-11,
            "C_minus_4pE": -0.000007388284330542811,
            "normalized_physical_derivative": -0.000007070089345809857,
            "Eh": 0.000024992568227349018,
            "Ehprime": -2.0703786686838916e-8,
            "Dh": 0.00009997042254414733,
            "Hnorm2": 0.00009997042254414733,
            "edge": 0,
            "C_h": -7.097314807185535e-10,
            "C_low_donor": 0,
            "C_high_donor": -7.097314807185535e-10,
            "JAA": -7.325672889259036e-11,
            "Pex": 4.641166541774252e-73,
            "Mmotion": -3.552130745398343e-70
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -2.363021215817087e-10,
            "derivative_Reynolds": -4.734293591367712e-10,
            "identity_error": 7.351567694065033e-23
          },
          "first_gradient_high": {
            "mixed_low_pressure": -1.7291784482342583e-73,
            "strain": -2.363021215817087e-10,
            "derivative_Reynolds": -4.734293591367712e-10,
            "identity_error": 7.351567694065033e-23
          },
          "alternative_Reynolds_legs": {
            "LL": -1.1372665991496081e-102,
            "LH": -3.888846585458026e-38,
            "HH": -7.097314807186319e-10
          },
          "joint_geometry": {
            "QG_norm2": 0.45119176109244874,
            "QV_norm2": 56.259516362442554,
            "signed_cross": -0.02960214061287345,
            "QW_norm2": 56.68110598292213,
            "pressure_G": -0.00037659810586136716,
            "pressure_transport": -0.0000017743287017968229,
            "actual_signed_Nh": -0.00042835764583523764,
            "negative_square": -28.340981349106897,
            "positive_square": 28.340552991461067,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 298.5770187845892,
            "eh_s": -215981.425058533,
            "pressure_R_after_damp": -219767.6535172168,
            "scalar_reaction": 453431.3608792725,
            "normalization_reaction": 214778.96923803096,
            "activation_return": 10104.722135920867,
            "Sp": 491.90379820387494,
            "Sp_s": 2202879.8551985025,
            "Ib_s": 2650384.3552221684,
            "PS_net_s": 4853264.210420671,
            "PS_net_physical": 1985.8774647632501,
            "original_shifted_F_physical": 1619.7916440016152,
            "signed_terms": {
              "spatial_Q_recovered": 3148915.029267473,
              "spatial_YQK_recovered": 2367443.4734137664,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 1.3512840723834115e-62,
              "moving_output": -1.0342093213154227e-59,
              "negative_completed_square": -330061128.796496,
              "positive_completed_square": 330056140.1122169,
              "negative_edge": 0,
              "normalization_reaction": -214778.96923803096,
              "scalar_reaction": -453431.3608792725,
              "activation": 10104.722135920867
            },
            "Qsp_recovered": 3157682.1712724594,
            "QKsp_recovered": 304298.67668901494
          },
          "identity_errors": {
            "E_p": 1.7546155153474823e-20,
            "E_h": 1.7546155153474823e-20,
            "donor": 0,
            "Reynolds_legs": 7.84787606159685e-23,
            "transport_merge": 4.393983413881683e-19,
            "projection_pair": 9.75781955236954e-19,
            "one_square": 4.636102699656641e-15,
            "PS_total_ledger": 2.0916677154134576e-14
          }
        },
        {
          "t": 0.6,
          "N": 48,
          "L": 96,
          "field_sha": "2ba0da101da2e1ed4fc40132bf6ae59dcb794ff9603ca158ef403728d042acb1",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9997527208651762,
          "Z": 1.0905327280994104,
          "A": 1.2972872382332368,
          "p": 0.1380345514720384,
          "c": 1.0908024607881777,
          "chi": 631.6296412516313,
          "Y": 68.12273510407526,
          "xi": 0.9984167937432157,
          "Kc": 1.0905644412455948,
          "De": 1.5303721416869482,
          "cutoffs": {
            "K": 1.0174843563728633,
            "D": 1.0001483968377316,
            "B": 1.0220293753905683,
            "M_sampled": 1.0905327280994106,
            "Mprime_diagnostic": 0.3005434770822678,
            "K_log_prime": 0.05511865335872268,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024986281611296112,
            "Eprime": -2.1146461654970345e-8,
            "full_C": -1.1574280999735919e-9,
            "full_D": 0.00009994567942998817,
            "full_JAA": -2.5582748174459673e-10,
            "C_minus_4pE": -0.000013797038128777174,
            "normalized_physical_derivative": -0.00001160445827094654,
            "Eh": 0.000024986281611296112,
            "Ehprime": -2.1146461654970345e-8,
            "Dh": 0.00009994567942998817,
            "Hnorm2": 0.00009994567942998817,
            "edge": 0,
            "C_h": -1.1574280999735919e-9,
            "C_low_donor": 0,
            "C_high_donor": -1.1574280999735919e-9,
            "JAA": -2.5582748174459673e-10,
            "Pex": 7.92285069239205e-46,
            "Mmotion": -2.9415792501438306e-43
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -3.8738010974162557e-10,
            "derivative_Reynolds": -7.700479902320339e-10,
            "identity_error": 6.762201507621001e-23
          },
          "first_gradient_high": {
            "mixed_low_pressure": -4.4383574407162986e-46,
            "strain": -3.8738010974162557e-10,
            "derivative_Reynolds": -7.700479902320339e-10,
            "identity_error": 6.762201507621001e-23
          },
          "alternative_Reynolds_legs": {
            "LL": -2.907774571370796e-58,
            "LH": -8.234146856909862e-17,
            "HH": -1.1574280176320808e-9
          },
          "joint_geometry": {
            "QG_norm2": 1.5633786320899694,
            "QV_norm2": 56.239595884914195,
            "signed_cross": -0.06550494322369604,
            "QW_norm2": 57.73746957378047,
            "pressure_G": -0.0006012522214740339,
            "pressure_transport": -0.0000028935702499345947,
            "actual_signed_Nh": -0.0006541186314389626,
            "negative_square": -28.869388905521678,
            "positive_square": 28.868734786890236,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 262.55895226159186,
            "eh_s": -332451.8728212696,
            "pressure_R_after_damp": -337708.4617644457,
            "scalar_reaction": 1919224.7599939697,
            "normalization_reaction": 331417.0590115493,
            "activation_return": 3212.3572125490805,
            "Sp": 797.0790140505275,
            "Sp_s": 2295959.779221574,
            "Ib_s": 1603400.6759855305,
            "PS_net_s": 3899360.4552071043,
            "PS_net_physical": 1701.3727920160072,
            "original_shifted_F_physical": 1315.205239812742,
            "signed_terms": {
              "spatial_Q_recovered": 2472639.543008114,
              "spatial_YQK_recovered": 3680441.776744858,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 1.9050766275854727e-35,
              "moving_output": -7.073128215101432e-33,
              "negative_completed_square": -277669743.84306973,
              "positive_completed_square": 277663452.4403168,
              "negative_edge": 0,
              "normalization_reaction": -331417.0590115493,
              "scalar_reaction": -1919224.7599939697,
              "activation": 3212.3572125490805
            },
            "Qsp_recovered": 2476560.4490062855,
            "QKsp_recovered": 270561.5026593094
          },
          "identity_errors": {
            "E_p": 8.18247061937455e-21,
            "E_h": 8.18247061937455e-21,
            "donor": 0,
            "Reynolds_legs": 4.239300639334267e-23,
            "transport_merge": 6.14945919706622e-19,
            "projection_pair": 7.589415207398531e-19,
            "one_square": 2.528901567322439e-15,
            "PS_total_ledger": 9.792432886845431e-15
          }
        }
      ]
    },
    {
      "lane": "audit (N64-spatial, 128, 18000749710, b8f63559ca00cf9e974cb0099d389941ecbf0190815b03d18fd9e96e8ed...",
      "rows": [
        {
          "t": 0,
          "N": 64,
          "L": 128,
          "field_sha": "eb82f1973b60e2e1259680877da6eeb07da4775348cfac3eb8dac07a2f0ec87d",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9999999999999997,
          "Z": 1.00010143325392,
          "A": 1.0006042828775081,
          "p": 0.0005999603396955693,
          "c": 1.0001014332539204,
          "chi": 1.999096125029897,
          "Y": 3.075569836347302,
          "xi": 0.4997739290875547,
          "Kc": 1.000401324661501,
          "De": 1.3897131823009647,
          "cutoffs": {
            "K": 1.0000202858277376,
            "D": 1.0000000000000002,
            "B": 1.0000253573489712,
            "M_sampled": 1.0001014332539202,
            "Mprime_diagnostic": 0.0007998006780990923,
            "K_log_prime": 0.00015994391198838085,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024998677970304023,
            "Eprime": -2.0004942897995767e-8,
            "full_C": -6.000253208693782e-12,
            "full_D": 0.00009999471322395307,
            "full_JAA": 2.0709576460624037e-21,
            "C_minus_4pE": -5.999886156122367e-8,
            "normalized_physical_derivative": -6.99750955328796e-8,
            "Eh": 0.000024998677970304023,
            "Ehprime": -2.0004942897995767e-8,
            "Dh": 0.00009999471322395307,
            "Hnorm2": 0.00009999471322395307,
            "edge": 0,
            "C_h": -6.000253208693782e-12,
            "C_low_donor": 0,
            "C_high_donor": -6.000253208693782e-12,
            "JAA": 2.0709576460624037e-21,
            "Pex": 0,
            "Mmotion": 0
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479335034e-12,
            "derivative_Reynolds": -4.000568729483398e-12,
            "identity_error": 1.246498175219191e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479335034e-12,
            "derivative_Reynolds": -4.000568729483398e-12,
            "identity_error": 1.246498175219191e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 0,
            "LH": 0,
            "HH": -6.000253208727143e-12
          },
          "joint_geometry": {
            "QG_norm2": 0.01384734134038131,
            "QV_norm2": 56.279604400647315,
            "signed_cross": -0.0000632348877561296,
            "QW_norm2": 56.293388507099934,
            "pressure_G": -0.00008990241088483902,
            "pressure_transport": -1.5000633022015437e-8,
            "actual_signed_Nh": -0.00013991476812983758,
            "negative_square": -28.146834168318094,
            "positive_square": 28.146694253549967,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 312.420091841391,
            "eh_s": -2186.4999515976992,
            "pressure_R_after_damp": -1654.220814749202,
            "scalar_reaction": 17.149426705584943,
            "normalization_reaction": 780.4148231059035,
            "activation_return": 250114855.03908727,
            "Sp": 159.89865841767207,
            "Sp_s": 250362857.66761234,
            "Ib_s": 1561383.1691330136,
            "PS_net_s": 251924240.83674535,
            "PS_net_physical": 100779.91773289394,
            "original_shifted_F_physical": 2316.310704842803,
            "signed_terms": {
              "spatial_Q_recovered": 1716030.8052587681,
              "spatial_YQK_recovered": 95026.36264078123,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 0,
              "moving_output": 0,
              "negative_completed_square": -175784677.13460535,
              "positive_completed_square": 175783803.3286137,
              "negative_edge": 0,
              "normalization_reaction": -780.4148231059035,
              "scalar_reaction": -17.149426705584943,
              "activation": 250114855.03908727
            },
            "Qsp_recovered": 3433614.0910586375,
            "QKsp_recovered": 309111.32742134726
          },
          "identity_errors": {
            "E_p": 3.5436417441771706e-21,
            "E_h": 3.5436417441771706e-21,
            "donor": 0,
            "Reynolds_legs": 3.336025872774896e-23,
            "transport_merge": 2.8098332791691286e-19,
            "projection_pair": 2.574980159653073e-19,
            "one_square": 2.923415632835602e-15,
            "PS_total_ledger": 0
          }
        },
        {
          "t": 0.3,
          "N": 64,
          "L": 128,
          "field_sha": "b1fa5d90508f43de500992442136399e1d4d033e17ad41484ebb6a0ce9507be2",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9998790735825428,
          "Z": 1.0228359891536876,
          "A": 1.0706721174214948,
          "p": 0.07389771363090604,
          "c": 1.0229596920044448,
          "chi": 360.1723537130436,
          "Y": 39.00830073968958,
          "xi": 0.9972235514755896,
          "Kc": 1.0232740741407265,
          "De": 1.4253147507348392,
          "cutoffs": {
            "K": 1.0045260418682997,
            "D": 1.0000725628703453,
            "B": 1.0057215605017489,
            "M_sampled": 1.0228359891536878,
            "Mprime_diagnostic": 0.1507422131887588,
            "K_log_prime": 0.02947534400182488,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.00002499256822734895,
            "Eprime": -2.070378668684742e-8,
            "full_C": -7.097314807187365e-10,
            "full_D": 0.00009997042254414703,
            "full_JAA": -7.325672890998099e-11,
            "C_minus_4pE": -0.000007388284330542773,
            "normalized_physical_derivative": -0.000007070089345809832,
            "Eh": 0.00002499256822734895,
            "Ehprime": -2.070378668684742e-8,
            "Dh": 0.00009997042254414703,
            "Hnorm2": 0.00009997042254414703,
            "edge": 0,
            "C_h": -7.097314807187365e-10,
            "C_low_donor": 0,
            "C_high_donor": -7.097314807187365e-10,
            "JAA": -7.325672890998099e-11,
            "Pex": 2.7635739376302223e-75,
            "Mmotion": -1.380153866568263e-72
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -2.363021215817534e-10,
            "derivative_Reynolds": -4.734293591368255e-10,
            "identity_error": 1.5757790669135177e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": -5.527147875260445e-76,
            "strain": -2.363021215817534e-10,
            "derivative_Reynolds": -4.734293591368255e-10,
            "identity_error": 1.5757790669135177e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 1.8581296803881911e-103,
            "LH": -3.8888465854585077e-38,
            "HH": -7.097314807186593e-10
          },
          "joint_geometry": {
            "QG_norm2": 0.45119176109242853,
            "QV_norm2": 56.259516362442156,
            "signed_cross": -0.02960214061287146,
            "QW_norm2": 56.68110598292171,
            "pressure_G": -0.0003765981058613624,
            "pressure_transport": -0.0000017743287017959994,
            "actual_signed_Nh": -0.0004283576458352319,
            "negative_square": -28.34098134910668,
            "positive_square": 28.340552991460854,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 298.57701878458863,
            "eh_s": -215981.42505853233,
            "pressure_R_after_damp": -219767.65351721577,
            "scalar_reaction": 453431.3608792733,
            "normalization_reaction": 214778.96923803003,
            "activation_return": 10104.72213592094,
            "Sp": 491.90379820387597,
            "Sp_s": 2202879.8551985137,
            "Ib_s": 2650384.3552221693,
            "PS_net_s": 4853264.210420683,
            "PS_net_physical": 1985.877464763255,
            "original_shifted_F_physical": 1619.7916440016184,
            "signed_terms": {
              "spatial_Q_recovered": 3148915.0292674717,
              "spatial_YQK_recovered": 2367443.473413778,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 8.046195737992267e-65,
              "moving_output": -4.018343062128342e-62,
              "negative_completed_square": -330061128.79649377,
              "positive_completed_square": 330056140.1122146,
              "negative_edge": 0,
              "normalization_reaction": -214778.96923803003,
              "scalar_reaction": -453431.3608792733,
              "activation": 10104.72213592094
            },
            "Qsp_recovered": 3157682.171272458,
            "QKsp_recovered": 304298.67668901506
          },
          "identity_errors": {
            "E_p": 9.161852464637335e-21,
            "E_h": 9.161852464637335e-21,
            "donor": 0,
            "Reynolds_legs": 7.713459212056983e-23,
            "transport_merge": 8.41738991333961e-19,
            "projection_pair": 5.421010862427522e-19,
            "one_square": 8.183070106942969e-15,
            "PS_total_ledger": 8.251533189245834e-15
          }
        },
        {
          "t": 0.6,
          "N": 64,
          "L": 128,
          "field_sha": "ec42fddcaacec74c15a0766282c07eee67d98396d5dba44079044b5bef701517",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.999752720865176,
          "Z": 1.0905327280994097,
          "A": 1.2972872382332354,
          "p": 0.13803455147203822,
          "c": 1.0908024607881774,
          "chi": 631.6296412516305,
          "Y": 68.12273510407537,
          "xi": 0.9984167937432157,
          "Kc": 1.0905644412455946,
          "De": 1.530372141686948,
          "cutoffs": {
            "K": 1.0174843563728633,
            "D": 1.0001483968377318,
            "B": 1.0220293753905683,
            "M_sampled": 1.0905327280994097,
            "Mprime_diagnostic": 0.30054347708226725,
            "K_log_prime": 0.055118653358722604,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024986281611295895,
            "Eprime": -2.1146461654977654e-8,
            "full_C": -1.1574280999736948e-9,
            "full_D": 0.00009994567942998732,
            "full_JAA": -2.558274817272631e-10,
            "C_minus_4pE": -0.000013797038128777035,
            "normalized_physical_derivative": -0.00001160445827094644,
            "Eh": 0.000024986281611295895,
            "Ehprime": -2.1146461654977654e-8,
            "Dh": 0.00009994567942998732,
            "Hnorm2": 0.00009994567942998732,
            "edge": 0,
            "C_h": -1.1574280999736948e-9,
            "C_low_donor": 0,
            "C_high_donor": -1.1574280999736948e-9,
            "JAA": -2.558274817272631e-10,
            "Pex": 1.5395124730131047e-48,
            "Mmotion": -3.237926947650536e-46
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -3.873801097416294e-10,
            "derivative_Reynolds": -7.700479902321055e-10,
            "identity_error": 4.011825970882184e-23
          },
          "first_gradient_high": {
            "mixed_low_pressure": -9.301221191120841e-49,
            "strain": -3.873801097416294e-10,
            "derivative_Reynolds": -7.700479902321055e-10,
            "identity_error": 4.011825970882184e-23
          },
          "alternative_Reynolds_legs": {
            "LL": 3.8510854169691313e-60,
            "LH": -8.23414685690963e-17,
            "HH": -1.1574280176322001e-9
          },
          "joint_geometry": {
            "QG_norm2": 1.5633786320899896,
            "QV_norm2": 56.2395958849134,
            "signed_cross": -0.06550494322368086,
            "QW_norm2": 57.73746957377971,
            "pressure_G": -0.0006012522214740412,
            "pressure_transport": -0.0000028935702499344735,
            "actual_signed_Nh": -0.0006541186314389693,
            "negative_square": -28.869388905521305,
            "positive_square": 28.868734786889856,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 262.5589522615898,
            "eh_s": -332451.87282126676,
            "pressure_R_after_damp": -337708.4617644428,
            "scalar_reaction": 1919224.7599939709,
            "normalization_reaction": 331417.0590115463,
            "activation_return": 3212.357212549091,
            "Sp": 797.079014050527,
            "Sp_s": 2295959.77922157,
            "Ib_s": 1603400.6759855335,
            "PS_net_s": 3899360.455207104,
            "PS_net_physical": 1701.3727920160065,
            "original_shifted_F_physical": 1315.205239812742,
            "signed_terms": {
              "spatial_Q_recovered": 2472639.543008114,
              "spatial_YQK_recovered": 3680441.7767448537,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 3.701810552898465e-38,
              "moving_output": -7.785706419687475e-36,
              "negative_completed_square": -277669743.84306645,
              "positive_completed_square": 277663452.44031346,
              "negative_edge": 0,
              "normalization_reaction": -331417.0590115463,
              "scalar_reaction": -1919224.7599939709,
              "activation": 3212.357212549091
            },
            "Qsp_recovered": 2476560.4490062855,
            "QKsp_recovered": 270561.50265930867
          },
          "identity_errors": {
            "E_p": 8.139457227521792e-22,
            "E_h": 8.139457227521792e-22,
            "donor": 0,
            "Reynolds_legs": 2.6056189295420372e-23,
            "transport_merge": 2.3674570875757694e-19,
            "projection_pair": 3.2526065174565133e-19,
            "one_square": 9.627606871454031e-15,
            "PS_total_ledger": 2.5555861436401495e-14
          }
        }
      ]
    },
    {
      "lane": "audit (N48-primary, 96, 17999794745, bc6ffabfc955045f4508fe0fb6a70477fb7ac7831ea820618f015fd24c82...",
      "rows": [
        {
          "t": 0,
          "N": 48,
          "L": 96,
          "field_sha": "348ceab5e7c3ca3048e471fdf311497a5f4c2fff50feba05a0c0acd3ed4ab83d",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9999999999999997,
          "Z": 1.0001014332539198,
          "A": 1.0006042828775081,
          "p": 0.0005999603396955693,
          "c": 1.0001014332539202,
          "chi": 1.999096125029897,
          "Y": 3.0755698363473023,
          "xi": 0.4997739290875547,
          "Kc": 1.0004013246615013,
          "De": 1.3897131823009645,
          "cutoffs": {
            "K": 1.0000202858277376,
            "D": 1.0000000000000002,
            "B": 1.000025357348971,
            "M_sampled": 1.0001014332539202,
            "Mprime_diagnostic": 0.00079980067809909,
            "K_log_prime": 0.00015994391198838044,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024998677970304006,
            "Eprime": -2.000494289800602e-8,
            "full_C": -6.000253208747921e-12,
            "full_D": 0.000099994713223953,
            "full_JAA": -4.9567113209696096e-21,
            "C_minus_4pE": -5.99988615612237e-8,
            "normalized_physical_derivative": -6.997509553288974e-8,
            "Eh": 0.000024998677970304006,
            "Ehprime": -2.000494289800602e-8,
            "Dh": 0.000099994713223953,
            "Hnorm2": 0.000099994713223953,
            "edge": 0,
            "C_h": -6.000253208747921e-12,
            "C_low_donor": 0,
            "C_high_donor": -6.000253208747921e-12,
            "JAA": -4.9567113209696096e-21,
            "Pex": 0,
            "Mmotion": 0
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": 0,
            "strain": -1.999684479346109e-12,
            "derivative_Reynolds": -4.000568729206719e-12,
            "identity_error": 1.950918399403387e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 0,
            "LH": 0,
            "HH": -6.000253208828155e-12
          },
          "joint_geometry": {
            "QG_norm2": 0.013847341340380157,
            "QV_norm2": 56.27960440064727,
            "signed_cross": -0.00006323488775638976,
            "QW_norm2": 56.29338850709989,
            "pressure_G": -0.00008990241088483688,
            "pressure_transport": -1.500063302161611e-8,
            "actual_signed_Nh": -0.000139914768129835,
            "negative_square": -28.146834168318072,
            "positive_square": 28.146694253549946,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 312.420091841391,
            "eh_s": -2186.49995159802,
            "pressure_R_after_damp": -1654.2208147491865,
            "scalar_reaction": 17.149426705584958,
            "normalization_reaction": 780.4148231059035,
            "activation_return": 250114855.03908733,
            "Sp": 159.89865841767207,
            "Sp_s": 250362857.6676124,
            "Ib_s": 1561383.1691330138,
            "PS_net_s": 251924240.8367454,
            "PS_net_physical": 100779.91773289395,
            "original_shifted_F_physical": 2316.310704842803,
            "signed_terms": {
              "spatial_Q_recovered": 1716030.8052587684,
              "spatial_YQK_recovered": 95026.36264078126,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 0,
              "moving_output": 0,
              "negative_completed_square": -175784677.13460532,
              "positive_completed_square": 175783803.32861367,
              "negative_edge": 0,
              "normalization_reaction": -780.4148231059035,
              "scalar_reaction": -17.149426705584958,
              "activation": 250114855.03908733
            },
            "Qsp_recovered": 3433614.091058638,
            "QKsp_recovered": 309111.3274213474
          },
          "identity_errors": {
            "E_p": 6.673693182077827e-21,
            "E_h": 6.673693182077827e-21,
            "donor": 0,
            "Reynolds_legs": 8.023409603694285e-23,
            "transport_merge": 2.5368967642511316e-19,
            "projection_pair": 1.3552527156068805e-20,
            "one_square": 2.920840652675949e-15,
            "PS_total_ledger": 0
          }
        },
        {
          "t": 0.3,
          "N": 48,
          "L": 96,
          "field_sha": "edccf5a6041b25ee871e0a604dedf9e3507818159505493b0e72204393867e7c",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9998790735825428,
          "Z": 1.0228359891536876,
          "A": 1.0706721174214944,
          "p": 0.073897713630906,
          "c": 1.0229596920044448,
          "chi": 360.17235371304344,
          "Y": 39.00830073968944,
          "xi": 0.9972235514755896,
          "Kc": 1.023274074140726,
          "De": 1.4253147507348396,
          "cutoffs": {
            "K": 1.0045260418682997,
            "D": 1.0000725628703453,
            "B": 1.0057215605017489,
            "M_sampled": 1.0228359891536876,
            "Mprime_diagnostic": 0.15074221318875874,
            "K_log_prime": 0.029475344001824867,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024992568227348933,
            "Eprime": -2.070378668684426e-8,
            "full_C": -7.097314807185848e-10,
            "full_D": 0.00009997042254414698,
            "full_JAA": -7.325672890631543e-11,
            "C_minus_4pE": -0.000007388284330542764,
            "normalized_physical_derivative": -0.000007070089345809821,
            "Eh": 0.000024992568227348933,
            "Ehprime": -2.070378668684426e-8,
            "Dh": 0.00009997042254414698,
            "Hnorm2": 0.00009997042254414698,
            "edge": 0,
            "C_h": -7.097314807185848e-10,
            "C_low_donor": 0,
            "C_high_donor": -7.097314807185848e-10,
            "JAA": -7.325672890631543e-11,
            "Pex": 8.633814399517945e-73,
            "Mmotion": -4.0561655928371596e-70
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -2.3630212158176655e-10,
            "derivative_Reynolds": -4.73429359136983e-10,
            "identity_error": 1.6471233947462164e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": -3.6928128798345994e-73,
            "strain": -2.3630212158176655e-10,
            "derivative_Reynolds": -4.73429359136983e-10,
            "identity_error": 1.6471233947462164e-22
          },
          "alternative_Reynolds_legs": {
            "LL": 2.4683456152535848e-102,
            "LH": -3.8888465854581104e-38,
            "HH": -7.097314807184992e-10
          },
          "joint_geometry": {
            "QG_norm2": 0.45119176109244885,
            "QV_norm2": 56.25951636244211,
            "signed_cross": -0.029602140612869934,
            "QW_norm2": 56.68110598292168,
            "pressure_G": -0.00037659810586136797,
            "pressure_transport": -0.0000017743287017961546,
            "actual_signed_Nh": -0.00042835764583523764,
            "negative_square": -28.34098134910667,
            "positive_square": 28.34055299146084,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 298.57701878458846,
            "eh_s": -215981.42505853204,
            "pressure_R_after_damp": -219767.65351721563,
            "scalar_reaction": 453431.3608792712,
            "normalization_reaction": 214778.9692380298,
            "activation_return": 10104.722135920923,
            "Sp": 491.90379820387454,
            "Sp_s": 2202879.8551984983,
            "Ib_s": 2650384.355222171,
            "PS_net_s": 4853264.21042067,
            "PS_net_physical": 1985.8774647632497,
            "original_shifted_F_physical": 1619.7916440016154,
            "signed_terms": {
              "spatial_Q_recovered": 3148915.029267472,
              "spatial_YQK_recovered": 2367443.473413762,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 2.5137507514486066e-62,
              "moving_output": -1.1809599830595943e-59,
              "negative_completed_square": -330061128.7964936,
              "positive_completed_square": 330056140.1122145,
              "negative_edge": 0,
              "normalization_reaction": -214778.9692380298,
              "scalar_reaction": -453431.3608792712,
              "activation": 10104.722135920923
            },
            "Qsp_recovered": 3157682.1712724585,
            "QKsp_recovered": 304298.67668901413
          },
          "identity_errors": {
            "E_p": 1.2159555004529507e-20,
            "E_h": 1.2159555004529507e-20,
            "donor": 0,
            "Reynolds_legs": 8.561319339923836e-23,
            "transport_merge": 3.0726120161649745e-19,
            "projection_pair": 5.421010862427522e-20,
            "one_square": 4.636102699656641e-15,
            "PS_total_ledger": 2.0724781033454452e-14
          }
        },
        {
          "t": 0.6,
          "N": 48,
          "L": 96,
          "field_sha": "0f218e1f851706c4b0d34f74b228b4e1f2ff42f3a2320edc5f64eeba29c8f30f",
          "scope": "Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.",
          "U": 0.9997527208651759,
          "Z": 1.0905327280994097,
          "A": 1.297287238233235,
          "p": 0.13803455147203816,
          "c": 1.0908024607881774,
          "chi": 631.6296412516302,
          "Y": 68.12273510407546,
          "xi": 0.9984167937432157,
          "Kc": 1.0905644412455942,
          "De": 1.530372141686949,
          "cutoffs": {
            "K": 1.0174843563728633,
            "D": 1.0001483968377318,
            "B": 1.0220293753905683,
            "M_sampled": 1.0905327280994097,
            "Mprime_diagnostic": 0.3005434770822669,
            "K_log_prime": 0.055118653358722534,
            "actual_sampled_growing_record": true
          },
          "pressure_stock": {
            "Ep": 0.000024986281611295875,
            "Eprime": -2.1146461654978518e-8,
            "full_C": -1.1574280999736212e-9,
            "full_D": 0.00009994567942998723,
            "full_JAA": -2.558274817047548e-10,
            "C_minus_4pE": -0.000013797038128777019,
            "normalized_physical_derivative": -0.000011604458270946418,
            "Eh": 0.000024986281611295875,
            "Ehprime": -2.1146461654978518e-8,
            "Dh": 0.00009994567942998723,
            "Hnorm2": 0.00009994567942998723,
            "edge": 0,
            "C_h": -1.1574280999736212e-9,
            "C_low_donor": 0,
            "C_high_donor": -1.1574280999736212e-9,
            "JAA": -2.558274817047548e-10,
            "Pex": 1.521722551102731e-45,
            "Mmotion": -3.358025908516556e-43
          },
          "first_gradient_full": {
            "mixed_low_pressure": 0,
            "strain": -3.8738010974168735e-10,
            "derivative_Reynolds": -7.700479902320692e-10,
            "identity_error": 1.3524403015242002e-22
          },
          "first_gradient_high": {
            "mixed_low_pressure": -6.701377421622805e-46,
            "strain": -3.8738010974168735e-10,
            "derivative_Reynolds": -7.700479902320692e-10,
            "identity_error": 1.3524403015242002e-22
          },
          "alternative_Reynolds_legs": {
            "LL": -2.2451590895573827e-58,
            "LH": -8.234146856910619e-17,
            "HH": -1.157428017632188e-9
          },
          "joint_geometry": {
            "QG_norm2": 1.5633786320899814,
            "QV_norm2": 56.23959588491334,
            "signed_cross": -0.06550494322368619,
            "QW_norm2": 57.73746957377965,
            "pressure_G": -0.0006012522214740355,
            "pressure_transport": -0.0000028935702499339467,
            "actual_signed_Nh": -0.0006541186314389632,
            "negative_square": -28.869388905521266,
            "positive_square": 28.868734786889824,
            "negative_edge": 0
          },
          "normalization": {
            "eh": 262.55895226158964,
            "eh_s": -332451.87282126653,
            "pressure_R_after_damp": -337708.4617644424,
            "scalar_reaction": 1919224.7599939734,
            "normalization_reaction": 331417.05901154596,
            "activation_return": 3212.3572125490987,
            "Sp": 797.0790140505281,
            "Sp_s": 2295959.779221578,
            "Ib_s": 1603400.6759855342,
            "PS_net_s": 3899360.4552071122,
            "PS_net_physical": 1701.3727920160104,
            "original_shifted_F_physical": 1315.205239812744,
            "signed_terms": {
              "spatial_Q_recovered": 2472639.543008115,
              "spatial_YQK_recovered": 3680441.776744863,
              "low_pressure": 0,
              "low_donor": 0,
              "exchange": 3.659034075398305e-35,
              "moving_output": -8.074488490972576e-33,
              "negative_completed_square": -277669743.8430661,
              "positive_completed_square": 277663452.44031316,
              "negative_edge": 0,
              "normalization_reaction": -331417.05901154596,
              "scalar_reaction": -1919224.7599939734,
              "activation": 3212.3572125490987
            },
            "Qsp_recovered": 2476560.4490062864,
            "QKsp_recovered": 270561.502659309
          },
          "identity_errors": {
            "E_p": 1.3234889800848443e-22,
            "E_h": 1.3234889800848443e-22,
            "donor": 0,
            "Reynolds_legs": 3.5361971186641933e-23,
            "transport_merge": 1.0630263488041469e-19,
            "projection_pair": 4.336808689942018e-19,
            "one_square": 2.5283594662361963e-15,
            "PS_total_ledger": 1.027011253986226e-14
          }
        }
      ]
    }
  ]
}
```
