# CORE: exact net n and energy logarithm, simultaneous growing reaction witnesses

Scope: smooth unforced 3D Navier–Stokes on R³, ν>0. U=2E, Z,A,B raw positive moments, m=A/Z,c=Z/U, Δ=m−c, γ=c/m, V=B/A−m, G=UA−Z², M running record. Prior physical joint cost J_E=AV+ZΔ² retained entirely. All identities on smooth prefixes; no global claim.

## Exact n derivative
ξ=GA/A, h=P/Z−νΔ, D=ξ−P/Z−νV, n=ξ−νc(3−γ). Then
 c'=2ch, m'=2mD, γ'=2γ(h−D), A'/A=2(ξ−νB/A),
 n'=GA'/A−2ξ(ξ−νB/A)−2νc[(3−2γ)h+γD].
 GA' already decomposed by full signed material evolution and pair viscous gradients with at most D³u (51380c63). No raw C4 upper needed in n' identity. No monotone sign follows. Note γ∈(0,1), and 3−γ between 2 and 3.

Exact original net K=UA/M²:
 B/A+c=J_E/A+c(3−γ).
 (log K)'=2n−2νJ_E/A−2M'/M.
 Also n=.5(log UA)'+νJ_E/A. Hence ∫ n=.5 log(UA/(U0A0))+ν∫J_E/A. Endpoint UA and joint cost are not bounded by this identity alone. Only use net decomposition once, no extra expenditure of viscosity.

## Exact finite energy weighted log selector
Put e=E/E0. On same history, e'=-2νce. For every p>0 and prefix,
 ∫ν c e^p dt=(1−e(t)^p)/(2p)≤1/(2p).
 More generally ψ≥0 measurable with ∫_0^1 ψ(y)dy/y finite yields ∫ν c ψ(e)dt ≤.5∫_0^1 ψ(y)dy/y by monotone substitution. This is finite even if endpoint E tends zero; unweighted ∫νc=.5log(E0/E) is not known uniformly finite. Therefore on a fresh actual source-only n-positive selector satisfying n_+≤C ν c ψ(e), its cumulative source ≤(C/2)∫_0^1 ψ(y)dy/y on arbitrary measurable visits. Retain all J_E/A, do not claim selector automatic, do not reuse physical dissipation. This can overlap prior selectors; disjoint ownership required. The exact negative correction in n is already counted, not a second payment. No replacement of whole complement by a new asserted open lemma.

## Genuine finite adverse NS histories

Exact normalized periodic 2D3C family from f5d1706c: a(t)=exp(−νt), w=Re(i exp(iy)Σ C_j exp(ijx)), C0=−1,C±1=±ε/2,C±2=−h_parameter/2. Full recurrence C_j′=−a(C_{j−1}−C_{j+1})/2−ν(1+j²)C_j, no omitted outputs. Rational moments and material derivatives as in earlier archives. Cases (ε,h_parameter,ν)=(2,1/2,1/100),(3,1/2,1/100), and (−1,−2/3,1/1000). Results below:

```json
[
  {
    "n": [
      "3392671/5717250",
      0.5934095937732301
    ],
    "np": [
      "9118469699/55028531250",
      0.16570439900665165
    ],
    "xiD": [
      "34283/183750",
      0.18657414965986394
    ],
    "h": [
      "11386/43725",
      0.2604002287021155
    ],
    "D": [
      "49892/139125",
      0.3586127583108715
    ],
    "JE": [
      "74528/114345",
      0.6517818881455245
    ],
    "full": [
      "33893/57750",
      0.5868917748917749
    ]
  },
  {
    "n": [
      "12938931/25983250",
      0.49797200119307633
    ],
    "np": [
      "1155210382338/3184572078125",
      0.3627521544490085
    ],
    "xiD": [
      "326778/855625",
      0.3819173119065011
    ],
    "h": [
      "27536/123225",
      0.2234611483059444
    ],
    "D": [
      "131632/430125",
      0.3060319674513223
    ],
    "JE": [
      "185688/519665",
      0.35732250584511177
    ],
    "full": [
      "242379/490250",
      0.4943987761346252
    ]
  },
  {
    "n": [
      "2655319/12905375",
      0.20575295177397016
    ],
    "np": [
      "575061424569/2175330010000",
      0.26435594687952657
    ],
    "xiD": [
      "979083/3698000",
      0.2647601406165495
    ],
    "h": [
      "-369/453250",
      -0.0008141202426916712
    ],
    "D": [
      "165537/795500",
      0.20809176618478945
    ],
    "JE": [
      "154422/103243",
      1.4957139951376848
    ],
    "full": [
      "43037/210700",
      0.20425723777883245
    ]
  }
]
```

For first two, true initial growing record Z=M, P>0, Z′>0 and K>1. Both physical gradient channels (AV)' and (ZΔ²)' are strictly positive (f5d1706c), n>0,n′>0, full net n−νJ_E/A>0, and even (J_E/A)'>0 and (n−νJ_E/A)'>0 with K also rising. Additional rational checks:

```json
[
  {
    "JEd": [
      "1114879432/1100570625",
      1.0130012619589952
    ],
    "fulld": [
      "259425151/1667531250",
      0.15557438638706172
    ],
    "K": [
      "3465/2809",
      1.2335350658597366
    ],
    "Klogd": [
      "300604/1530375",
      0.19642505921751205
    ]
  },
  {
    "JEd": [
      "135601531648/127382883125",
      1.0645192534615118
    ],
    "fulld": [
      "21156792442/60086265625",
      0.3521069619143934
    ],
    "K": [
      "9805/8649",
      1.1336570701815238
    ],
    "Klogd": [
      "3764672/22796625",
      0.16514163829075576
    ]
  }
]
```

The last derivative of J_E/A legitimately uses the finite witness B′ (actual exact finite Fourier sums), not a uniform raw C4 bound. Third row is the P=0 witness: n,n′ positive on K>1 while Z′<0, so positive n not restricted to growing records. Pressure-free periodic 2D3C family remains actual full 3D NS solution (not scalar moment model).

Use proved compact slow-envelope solenoidal R³ localization dd457dde, with thin transitions then large support: all volume-normalized moments/cubics and first derivatives converge, strict n, n′, full net, physical channel derivatives, logK′ signs persist on finite-energy R³ C_c∞ initial data. Exact n uses ratios homogeneous under volume normalization. Strict Z′>0 ensures actual running record M=Z over short interval of each same smooth local R³ trajectory, no reset; all strict signs persist for a positive interval. P=0 row can be made exact P=0 by IVT as a06599c or take nearby P<0. These witnesses refute a mandatory instantaneous monotonic n or dominance of growing physical reaction, not an all-time cumulative bound for fixed data; no claim finite-time divergence or global regularity.

Primary net remainder still open. Full physical J_E/A and ¾D3 never spent again.
