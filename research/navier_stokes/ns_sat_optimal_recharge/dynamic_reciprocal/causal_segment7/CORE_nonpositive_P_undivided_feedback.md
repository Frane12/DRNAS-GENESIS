# CORE: undivided nonpositive-P feedback, exact numerator damping and cumulative negative enstrophy clock

Smooth unforced 3D Navier–Stokes on R³, ν>0. All identities on smooth prefixes. U=2E, Z,A,B raw moments, m=A/Z,c=Z/U, Δ=m−c, G=UA−Z²,F=UB−ZA, ell=F/G, R=(L²−ell L+pi)u, P=⟨N,Lu⟩, GA=⟨N,L²u⟩, S_o=GA−ell P. Strict R³ Gram G>0 for nonzero L² datum. No division by P on nonpositive P, no raw C4 upper, retain entirety of J_E/A and ¾D3.

## 1. Exact signed feedback in common numerator

W=G GA−F P=G S_o, Q=F P. Then GA/A=(W+Q)/(G A), and all terms undivided at P=0. Existing Gram formulas:
 G'=G'_nl−2νF, G'_nl=2U GA−4ZP;
 F'=F'_nl−2ν(U C4−A²), F'_nl=2U GB−2AP−2ZGA.
 Exact Schur complement U C4−A²=F²/G+U||R||². Thus
 W'+2νell W = H_W+2ν U P||R||²,
 H_W=G GA'−F P'+G'_nl GA−F'_nl P.

On P≤0 the last term is nonpositive. Dropping it alone gives no-raw-C4 upper on W'. GA',P',GB require at most D³u after established material integration by parts; all pressure, strain, transport commutators and pair viscous gradients retained (51380c63). For any actual interval [s,t] of P≤0, integrating-factor inequality
 W(t)≤ exp(−2ν∫_s^t ell)W(s)+∫_s^t exp(−2ν∫_q^t ell) H_W(q)dq.
 All endpoints refer to actual same fluid, no reset. There is no proof that H_W integral or reentry values are uniformly controlled by existing clocks. P>0 reverses sign of orthogonal viscous term, so this is not a universal bound.

Equivalent no-P-division exact law S_o'=GA'−ell P'−P(F'_nl−ell G'_nl)/G+2νUP||R||²/G. Beware apparent damping of W: for s=S_o/A=W/(G A),
 s'+(2νell+G'/G+A'/A)s = H_W/(G A)+2νUP||R||²/(G A).
 The 2νell cancels exactly against viscous part of G'/G, leaving coefficient G'_nl/G+A'/A, not a definite damping. Thus W bound does not imply uniform positive source control. No duplicate dissipation charged.

Where P>0 one may write r=−W/Q. Its exact cross-product derivative r'=(WQ'−W'Q)/Q² and second derivative
 r''=(WQ''−W''Q)/Q²−2(Q'/Q)r'.
 These express common cancellation before separating terms, including numerator structure underlying large opposing terms in r'. They do not make r'' C4-free, since differentiating ||R||², P',GA' introduces additional signed derivatives. Finite-difference r at validated H³ endpoints needs only existing moments but is not a uniform r'' bound. Preserve W,Q and direct GA at near-zero P rather than inferring r or its derivatives from cancellation of large quotients.

## 2. Positive common source on P≤0: exact counter-regimes

Use same exact periodic 2D3C family from f5d1706c. ε=−1, parameter h=−2/3 (first row) or h=−1/2 (second), ν=1/1000; third row h=−3/4 verifies opposite sign for P near crossing. Full Fourier recurrence as archived, all generated modes. 
```json
[
  {
    "U": "49/36",
    "Z": "37/18",
    "A": "43/9",
    "B": "152/9",
    "Ud": "-37/9000",
    "Zd": "-43/4500",
    "Ad": "2212/1125",
    "Bd": "7133/450",
    "P": "0/1",
    "GA": "1/1",
    "Pd": "3607/18000",
    "GAd": "3353/2000",
    "ell": "237/41",
    "K": "2107/1369",
    "S": "1/1"
  },
  {
    "U": "21/16",
    "Z": "29/16",
    "A": "57/16",
    "B": "173/16",
    "Ud": "-29/8000",
    "Zd": "-1057/8000",
    "Ad": "8827/8000",
    "Bd": "17659/1600",
    "P": "-1/16",
    "GA": "9/16",
    "Pd": "873/4000",
    "GAd": "1119/800",
    "ell": "495/89",
    "K": "1197/841",
    "S": "81/89"
  },
  {
    "U": "89/64",
    "Z": "141/64",
    "A": "353/64",
    "B": "1317/64",
    "Ud": "-141/32000",
    "Zd": "1647/32000",
    "Ad": "76683/32000",
    "Bd": "116811/6400",
    "P": "1/32",
    "GA": "39/32",
    "Pd": "621/3200",
    "GAd": "30171/16000",
    "ell": "4215/721",
    "K": "31417/19881",
    "S": "747/721"
  }
]
```
Additional exact values for first two:
```json
[
  {
    "G": "41/18",
    "F": "79/6",
    "W": "41/18",
    "Wd": "209311/54000",
    "Wplus": "210733/54000",
    "Sd": "63733/123000"
  },
  {
    "G": "89/64",
    "F": "495/64",
    "W": "81/64",
    "Wd": "137037/64000",
    "Wplus": "12276483/5696000",
    "Sd": "2272983/7921000"
  }
]
```
Row1 P=0 yet GA=S_o=1, A'>0, P'>0, K>1, W'>0 and S_o'>0. Row2 P<0 yet positive and growing GA and S_o, W'+2νell W>0, K>1, Z'<0 and A'>0. The numerator forcing plus residual reaction is not universally nonpositive even on the P≤0 sector. Real finite-energy compact smooth solenoidal R³ localization by dd457dde preserves strict signs (normalize moments by volume, W by volume cubed). At h=−2/3 P crosses simply as function of h, so localize a compact neighborhood uniformly and apply IVT to obtain actual R³ P=0 with all other strict signs. Row2 strict P<0 and GA>0 and K>1 persist on positive time interval of same actual smooth history. At t0 true running M=Z; after initial decrease M constant, K>1 persists by continuity. This does not claim active growing record P≤0 (impossible), a divergent fixed-data history, or global noncoverage. It disproves extending a relative gate relying on |P| at zero P, and mandatory orthogonal damping in that regime.

## 3. Undivided cumulative source-only fresh selectors

Use a=A/M², X=M/M0, known finite ∫Z and ∫a. Tracefree Sobolev bound |P|≤C_P Z^(3/4) A^(3/4) yields
 |P|/M² ≤ C_P Z^(3/4)a^(3/4) M^(-1/2) ≤ C_P Z^(1/4)a^(3/4)
 as Z≤M. Therefore ∫ (-Z')_+/M² ≤2C_P (∫Z)^(1/4)(∫a)^(3/4)+2ν∫a.
 On actual fresh remaining P≤0 selector, including P=0, if
 (ell P+S_o)_+/A ≤ C (-Z')/M²,
 then the full signed common source is cumulatively upper controlled on arbitrary measurable visits by above finite clock. No division by nonpositive P, no derivative of mask, no physical viscosity debit.

The stronger Ω_K-specific measure (-Z')/(Z X) on P≤0 is also integrable, since exactly 2|P|/(ZX)+2νm/X, and the previous weighted Ω_J |P/Z|/X clock and Ω_K ν(B/A+c)/X bound already hold, B/A≥m. A second fresh selector uses actual common source ≤ C(-Z')/(ZX). These are genuine sufficient source-only sectors, may overlap older direct and price tests, and not claimed to enlarge the entire frozen union or cover its complement. At P=0, RHS remains positive via A>0, unlike coefficient multiplying |P|. Use disjoint ownership and preserve full J_E/A and all reserves.

No proof that either inequality necessarily holds in remaining complement, no use of raw C4 upper, no lower bound for P or G near T*. The missing uniform cumulative common source still open.
