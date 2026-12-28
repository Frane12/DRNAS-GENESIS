# P4 — exact weighted logK/X Stieltjes and W/WJ derivative audit

**PASS on the existing finite periodic continuum history.** This new calculation is artifact-only, with exact rational outward arithmetic, and is not another physical energy budget or a new numerical evolution.

## Exact identity, general actual record

Define \(U=\|u\|_2^2\), \(Z=\|Du\|_2^2\), \(A=\|D^2u\|_2^2\), \(M=\max_{\tau\le t}Z(\tau)\), \(X=M/Z_0\), \(K=UA/M^2\), \(j=J_E/A\) and \(n=\tfrac12(\log UA)' +\nu j\). Let \(L=(\log(K/\kappa))_+\) and \(\chi_K=\mathbf 1_{K>\kappa}\). For smooth intervals \(M\) and \(X\) are absolutely continuous, \(X>0\). The Lipschitz positive-part chain rule gives, almost everywhere, \(dL=\chi_K\,d(\log K)\). On \(K=\kappa\) the derivative of the positive part is zero almost everywhere; no impulse is introduced by an activation or deactivation.

Since \(\log K=\log UA-2\log M\), exact AC Stieltjes bookkeeping yields
\[
  d(L/X)
    = \frac{2\chi_K(n-\nu j)}{X}\,dt
      -(2\chi_K+L)\frac{dX}{X^2}.
\]
It subtracts the already present \(j\) exactly once when converting the existing signed \(n\) source to the physical logarithmic storage derivative. It does NOT create a second \(J_E/A\) expenditure. No physical ¾D3 is used.

For actual certified P4 all 2,273 fixed-grid rows and the separately tagged \(h=1/40000\) row have strictly positive \(Z'\) and are true continuous records. Thus \(M=Z,\ X=Z/Z_0\). The \(K\) intervals prove \(\chi_K=1\) for the alternative thresholds \(\kappa=1/2,1\); thresholds are not summed. Let \(Q=A/Z^{5/3},\ \mu=(\log Z)'\). The identity is audited by an independent direct rate:
\[
 \log K=\log(UQ)-\tfrac13\log Z,\qquad
 (L/X)'=\frac{(\log UQ)'-(\tfrac13+L)\mu}{X}.
\]
The shared source is \(2(n-\nu j)/X=((\log UQ)'+\tfrac53\mu)/X\). Actual record cost is \((2+L)\mu/X\); its base term has exact endpoint expression \(2\int dX/X^2=2(1-1/X(T))\). Each slab is integrated with actual width. Final signed enclosure intersects the direct per-slab signed rate, positive-minus-negative variation, prior signed \(n,j\) ledger minus record term, and original-to-actual-final endpoint enclosure. Rational logarithms use the exact atanh series and exact geometric remainder.

## Provenance and actual result

* Source and workflow: a461cfe7b4257c7dd9ede8f9eb21ee6e866ab02c.
* Input immutable fixed signed artifact 18004013451 (SHA256 5d9aa2507613abc0c1d490af7b5705abe9357bef1e8d4fad88f06082343eef82); tagged signed artifact 18010013262 (SHA256 12a86acf9ec606d84d4282eb078b29c7042932a81bbbf4fdd016ea79b71f0092). Both ZIP pins verified.
* All 2,273 original dependency row hashes and parent links rechecked. Old Q row time/index/ownership and original positive-record status checked individually. Tagged dependency has actual time endpoints and width; old fixed terminal 91d5bbf7cc37b156a0bef22fef68a9b5c46ea70e955779236cc3b2570a4a230f remains unchanged.
* Actual successful [run 52197147442](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52197147442), job 161410179162. [Output artifact 18011115990](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52197147442/artifacts/18011115990), SHA256 d60ce2215f68687af53cc8c561a379e62b027ab08040e9fa1360f2533d51e15e, 1,547,255 bytes zipped. Exact canonical payload e09217595b3f8b71eb59a88d5ebc1a9632d7824e1e7a86bf26e8144d0dff5146. Full rational per-slab ledger, both thresholds and derivative scope stored in p4_tagged_weighted_logK_X_stieltjes.json.

All 2,274 **actual interval enclosures** (2,273 fixed-grid and one separately tagged) have a strictly positive rate \((L/X)'\) for **each** alternative threshold. There is no negative variation on this finite history. By exact positivity the actual positive variation equals the signed integral, so the tighter signed intersection also encloses the true positive variation.

Rounded display of exact intervals, not a new floating inference:

| threshold | shared source 2(n−νj)/X signed integral | record cost | signed integral and therefore actual positive variation |
|---|---|---|---|
| 1/2 | [0.27067357818712, 0.27239373190396] | [0.17986167481275, 0.18033987916929] | [0.09033369901783, 0.09253205709121] |
| 1 | [0.27067357818712, 0.27239373190396] | [0.13705736503544, 0.13733185506007] | [0.13334172312705, 0.13533636686852] |

Same record base integral [0.12372337349404, 0.12387861471628]. Negative variation exactly [0,0]. These are finite signed identities, not uniform bounds near a possible singularity or evidence of compulsory monotonicity on all fluids.

## W and WJ derivative scope

This existing P4 ledger uses the enstrophy clock \(ds=Z\,dt\) (different from other DRNAS normalizations). Write \(q=(\log Q)'\), \(m=A/Z,c=Z/U\), and \(B=\|D^3u\|_2^2\). Then
\[
 q=2\left(G_A/A-\tfrac53 P/Z-\nu(B/A-\tfrac53 m)\right),
 \quad W=q/Z,\quad W_s=\frac{q'}{Z^2}-\frac{q Z'}{Z^3}.
\]
Exact signed identities \(Z'=2(P-\nu A), A'=2(G_A-\nu B), U'=-2\nu Z\) hold. In \(q'\) the signed \(G_A',P',B'\) would appear. They are **not presently certified** by stored moment barriers; no H4 is invented.
\[
 f=q+2\nu(j-c)=2\left(G_A/A-\tfrac53 P/Z
   +\nu(\tfrac53 m-3c+c^2/m)\right),\quad W_J=f/Z,\quad
 (W_J)_s=\frac{f'}{Z^2}-\frac{f Z'}{Z^3}.
\]
Here \(B'\) cancels; remaining \(G_A',P'\) are not certified. Local derivatives and their sign/positive-variation histories therefore remain **OPEN** from these artifacts.

There is an exact signed endpoint telescope for net integrated derivatives on the finite classical periodic path:
\[
 \int W_s\,ds=W(T)-W(0),\qquad \int (W_J)_s\,ds=W_J(T)-W_J(0).
\]
Using existing interval enclosures containing the actual initial and terminal values gives respectively [0.10629634056718, 0.11283704161191] and [0.10656526040121, 0.11294894298565]. Net differences do not imply pointwise monotonicity or a bound on total positive variation.

### Raw successful numerical display (exact rational values in artifact)
```json
{
  "1": {
    "threshold": 1,
    "all_active": true,
    "counts": {
      "positive": 2274,
      "negative": 0,
      "zero": 0,
      "undecided": 0
    },
    "totals": {
      "source_direct": [
        0.27020091068194,
        0.27286665673654
      ],
      "record_base_direct": [
        0.12350713087668,
        0.12409492621295
      ],
      "record_log": [
        0.0133339915414,
        0.01345324034379
      ],
      "record_total_direct": [
        0.13684112242973,
        0.13754816654517
      ],
      "rate_direct": [
        0.13314436655112,
        0.13553392874333
      ],
      "rate_positive": [
        0.13314436655112,
        0.13553392874333
      ],
      "rate_negative_magnitude": [
        0,
        0
      ],
      "L_increase_over_X": [
        0.14659685347728,
        0.1488686642759
      ]
    },
    "old_signed_n_over_X": [
      0.13544242374913,
      0.13628935926604
    ],
    "tagged_n_over_X": [
      0.00002267945947,
      0.00002320496248
    ],
    "full_signed_n_over_X": [
      0.1354651032086,
      0.13631256422852
    ],
    "full_signed_nu_j_over_X": [
      0.00011569827654,
      0.00012831411504
    ],
    "source_signed_ledger": [
      0.27067357818712,
      0.27239373190396
    ],
    "source_tight": [
      0.27067357818712,
      0.27239373190396
    ],
    "record_base_endpoint": [
      0.12372337349404,
      0.12387861471628
    ],
    "record_base_tight": [
      0.12372337349404,
      0.12387861471628
    ],
    "record_total_tight": [
      0.13705736503544,
      0.13733185506007
    ],
    "endpoint0": [
      0.14422972829484,
      0.14422972829485
    ],
    "endpoint1": [
      0.27737611075337,
      0.27976336218746
    ],
    "endpoint_difference": [
      0.13314638245852,
      0.13553363389262
    ],
    "weighted_logK_over_X_signed_integral_tight": [
      0.13334172312705,
      0.13533636686852
    ],
    "weighted_logK_over_X_positive_variation": [
      0.13314436655112,
      0.13553392874333
    ],
    "weighted_logK_over_X_negative_magnitude": [
      0,
      0
    ],
    "L_increase_over_X_tight": [
      0.14679496347084,
      0.14867035840992
    ]
  },
  "1/2": {
    "threshold": 0.5,
    "all_active": true,
    "counts": {
      "positive": 2274,
      "negative": 0,
      "zero": 0,
      "undecided": 0
    },
    "totals": {
      "source_direct": [
        0.27020091068194,
        0.27286665673654
      ],
      "record_base_direct": [
        0.12350713087668,
        0.12409492621295
      ],
      "record_log": [
        0.05613830131871,
        0.05646126445301
      ],
      "record_total_direct": [
        0.1796454322069,
        0.18055619065446
      ],
      "rate_direct": [
        0.09013850416472,
        0.09272747268094
      ],
      "rate_positive": [
        0.09013850416472,
        0.09272747268094
      ],
      "rate_negative_magnitude": [
        0,
        0
      ],
      "L_increase_over_X": [
        0.14659685347728,
        0.1488686642759
      ]
    },
    "old_signed_n_over_X": [
      0.13544242374913,
      0.13628935926604
    ],
    "tagged_n_over_X": [
      0.00002267945947,
      0.00002320496248
    ],
    "full_signed_n_over_X": [
      0.1354651032086,
      0.13631256422852
    ],
    "full_signed_nu_j_over_X": [
      0.00011569827654,
      0.00012831411504
    ],
    "source_signed_ledger": [
      0.27067357818712,
      0.27239373190396
    ],
    "source_tight": [
      0.27067357818712,
      0.27239373190396
    ],
    "record_base_endpoint": [
      0.12372337349404,
      0.12387861471628
    ],
    "record_base_tight": [
      0.12372337349404,
      0.12387861471628
    ],
    "record_total_tight": [
      0.17986167481275,
      0.18033987916929
    ],
    "endpoint0": [
      0.83737690885478,
      0.83737690885479
    ],
    "endpoint1": [
      0.92759023505219,
      0.93003128899402
    ],
    "endpoint_difference": [
      0.0902133261974,
      0.09265438013924
    ],
    "weighted_logK_over_X_signed_integral_tight": [
      0.09033369901783,
      0.09253205709121
    ],
    "weighted_logK_over_X_positive_variation": [
      0.09013850416472,
      0.09272747268094
    ],
    "weighted_logK_over_X_negative_magnitude": [
      0,
      0
    ],
    "L_increase_over_X_tight": [
      0.14679496347084,
      0.14867035840992
    ]
  }
}
```

```json
{
  "clock": "ds=Z dt",
  "W_at_initial": [
    0.02862063284111,
    0.02875330956651
  ],
  "W_at_tagged_endpoint": [
    0.13504965013369,
    0.14145767445302
  ],
  "WJ_at_initial": [
    0.02835846711185,
    0.02849111286945
  ],
  "WJ_at_tagged_endpoint": [
    0.13505637327066,
    0.1413074100975
  ],
  "integral_W_s_ds": [
    0.10629634056718,
    0.11283704161191
  ],
  "integral_WJ_s_ds": [
    0.10656526040121,
    0.11294894298565
  ],
  "pointwise_W_s_status": "NOT_CERTIFIED: exact signed Pprime, GAprime and Bprime absent",
  "pointwise_WJ_s_status": "NOT_CERTIFIED: exact signed Pprime and GAprime absent; Bprime cancels",
  "W_formula": "W_s=qprime/Z^2-q*Zprime/Z^3; q=(log Q)prime",
  "WJ_formula": "WJ_s=fprime/Z^2-f*Zprime/Z^3; f=q+2nu(j-c)=2(GA/A-(5/3)(P/Z)+nu[(5/3)m-3c+c^2/m])",
  "note": "Finite classical periodic trajectory, signed integrated derivative via endpoints. No assertion on pointwise signs or full positive variation of W_s/WJ_s."
}
```

**Global regularity remains OPEN.** Original fixed-grid count is 2,273; true signed separate tagged endpoint is 0.227325. No fake fixed-grid row, no reset, no new physical dissipation expenditure. Second tagged native continuation is a separate pending calculation.
