# Independent mathematical audit: BRIDGE08–10

13 December 2026. Read all three original files and verified byte-identical contents at main head `f497d53f1cfc2d3a0b051a40e57570b049316b5c`. No DNS, no repository writes performed by this audit.

Sources at that revision:

- https://github.com/Frane12/DRNAS-GENESIS/blob/f497d53f1cfc2d3a0b051a40e57570b049316b5c/research/navier_stokes/teorija_polja/findings/CORE-COMPOSITE-BRIDGE08.md
- https://github.com/Frane12/DRNAS-GENESIS/blob/f497d53f1cfc2d3a0b051a40e57570b049316b5c/research/navier_stokes/teorija_polja/findings/CORE-COMPOSITE-BRIDGE09.md
- https://github.com/Frane12/DRNAS-GENESIS/blob/f497d53f1cfc2d3a0b051a40e57570b049316b5c/research/navier_stokes/teorija_polja/findings/CORE-COMPOSITE-BRIDGE10.md

## Verdict

No fatal algebraic error found in these three notes under their stated smooth, divergence-free, unforced, physical R3 norm conventions. The main inequalities are conditional estimates. None proves the needed upper bound on the signed flux integral for arbitrary data.

## Independent checks

1. With the unitary Fourier transform, Cauchy–Schwarz over the ball gives `||P_{<=K}u||inf <= K^(3/2)sqrt(E)/(sqrt(3)pi)` and `||grad P_{<=K}u||inf,op <= K^(5/2)sqrt(E)/(sqrt(5)pi)`. Both constants in BRIDGE08 are correct upper bounds.

2. The pair strain factor is exactly -4, not -2. Write `A=c/4 intint |delta u|^2 |r|^-4`. For `D=v(x).grad_x+v(y).grad_y`, the advective contribution is `-c/4 intint D(|delta u|^2)|r|^-4`. Divergence-free integration by parts and `D |r|^-4=-4(delta v.r)|r|^-6` give `P_v=-c intint |delta u|^2(delta v.r)|r|^-6`, hence `P_v/A=-4 int q_v dmu`.

3. High-advector absorption follows from Holder (3,3,3): `|P_z| <= 2sqrt(2)Cs^3 sqrt(A_z) B`. It does not discard cross-scale terms because only the advector is split. The energy-paid integral and the fixed-K coefficient `2/(3sqrt(3)pi nu)` are correct.

4. The defect identity and lower bound in BRIDGE08 are correct: `B/A-Z/E >= Z^2/A^2-Z/E = ZE/A^2 [Z/E-(A/E)^2]`. The continuation argument from bounded A and integrable B is also correctly stated: interpolation yields `u in L^4_t dot H^1_x`, hence Serrin `L^4_t L^6_x`.

5. In BRIDGE09, `dH/dlogK=-L`, the implicit equation for K, `2(A-h)/E <= K <= Z/(2h)`, and `int Kdt <= Delta E/(4nu h)` all have the correct factors. The weighted energy exponent `(1-3p)/2` and integral coefficient `2/[3(1-p)]` are correct for p<1. The p=1 logarithmic exception is necessary and correctly acknowledged.

6. In BRIDGE10, `B=B_H+K^2h` is exact. Holder (3,6,2), Sobolev and `w^2<=w` give `|P_H|<=C Zsqrt(B_H)` with `C=2sqrt(2) Cs(1/2)Cs(1)`. Completing the square gives `C^2 Z^2/(8nu)`; factors correct.

7. Jensen gives `ell>=1/(1+x^2)`, not the reverse. BRIDGE10 uses this direction correctly. Positive growth of K requires `x<rho`, hence `ell>1/(1+rho^2)`. The rate bound obtained by separately maximizing `x(rho-x)` and `x^3(rho-x)` has constants `1/4` and `27/256`, and its dimensional form is correct.

8. The optional high-advector bound `C_Hsqrt(A_z)sqrt(B B_H)` and the low-advector bound proportional to `B_H^(1/4)` are correct. With the stated sufficient conditions `b>=K^2h` and `b^(3/4)>=D_low/nu`, one can sharpen the text to the explicit margin `P_H-2nu b <= -nu b/4 <0`. Strict inequalities in the premises are not needed because b>0 on A>h, h>0, K>0.

## Concrete improvements

### A. Define a mathematically safe exit from the K-coordinate

Do not evaluate `(log K)'` at A=h or extrapolate through K=0. Add the following standard absorption lemma.

The same Holder bound with the full u as advector yields `|P|<=C_Hsqrt(A) B`. Therefore

`A' <= -(2nu-C_Hsqrt(A))B`.

Choose `0<h<(2nu/C_H)^2`. Once `A(t*)<=h`, the set `A<=h` is forward invariant by a first-exit/continuity argument, and

`A(t) + (2nu-C_Hsqrt(h)) int_{t*}^t B ds <= A(t*)`.

This gives bounded A and integrable B from t*, hence the standard strong continuation route. Both h prescriptions already in BRIDGE09 and BRIDGE10 satisfy this strict inequality (d=149/84<2). Thus a solution either remains in the A>h regime, or exits once into a permanently controlled small-critical regime. This avoids unnecessary discussion of repeated crossings for the chosen h. This is a standard small-data argument, not a proof that every solution reaches h.

### B. Make the residual open problem uniform and noncircular

For `Q_p=K E^p`, the flux integral is exactly `log(Q_p(t)/Q_p(t0))`. Thus assuming it has a uniform upper bound is a continuation criterion and essentially a bound on a solution-dependent critical scale. Calling the identity itself a closure would be circular. A usable theorem needs a bound proved from initial-data quantities and nu, uniformly up to the endpoint, or an independently proved absorption/exit mechanism. Current notes correctly do not assert this; keep that qualification prominent in any synthesis.

### C. Specify the dyadic convention

The phrase 'first dyadic K' has no minimum over all `2^j`, j in Z, if the full A is already below the threshold. Restrict to A above threshold (where a minimum exists), choose `K=2^j` with `j>=0`, or use the small-data exit rule above. This is a minor definition issue, not a failure of the estimate.

### D. Domain and constants

Do not numerically evaluate these R3 constants on periodic spatial-average norms. A periodic implementation needs its own embedding/lattice constants and normalization. Already explicitly warned in BRIDGE08; preserve the warning when reusing BRIDGE09–10 in a PDF or numerical result table. In particular a 'measured satisfaction' using an arbitrary constant is not certification.

### E. Cite the established endpoint theorem

The critical L-infinity_t L3_x continuation statement cited informally in BRIDGE09 is established by Escauriaza, Seregin and Sverak, Russian Mathematical Surveys 58 (2003), 211–250, DOI 10.1070/RM2003v058n02ABEH000609. Publisher/MathNet record and abstract were checked:
https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=609&wshow=paper

Use the theorem within its suitable weak/strong solution setting. The simpler bounded-A plus integrable-B Serrin route avoids needing the endpoint theorem where the energy-paid integral is already finite.
