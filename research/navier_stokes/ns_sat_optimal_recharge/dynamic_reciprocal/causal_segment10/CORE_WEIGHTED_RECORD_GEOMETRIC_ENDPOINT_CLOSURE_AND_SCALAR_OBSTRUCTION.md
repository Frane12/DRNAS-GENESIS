# Exact weighted record-geometric storage closure, and sharp limitation

28 Dec 2026. **DOKAZANO** on nonzero smooth R³ NS prefixes: the proposed positive logarithm weighted by inverse current record has uniformly bounded endpoints and its actual Stieltjes correction has finite cost. The already used H² energy differential also controls the weighted, not unweighted, j primitive. **OTVORENO** actual critical regularity: explicit scalar-compatible singular clocks satisfy every one of these new bounded weighted quantities. They are NOT NS solutions. No second J_E/A debit, protected ¾D3 unchanged.

Notation U=||u||²,Z=||∇u||²,A=||−Δu||²,B=||∇Δu||², U′=−2νZ, Z′=2(P−νA), A′=2(GA−νB), c=Z/U,m=A/Z,γ=c/m,δ=1−γ, g=GA/A, j= B/A−2c+cγ = (B/A−m)+mδ²≥0. n=g−νc(3−γ)=(log AU)′/2+νj. M(t)=max_{[0,t]}Z, X=M/Z0≥1, K=UA/M². For threshold κ>0 set L=log_+(K/κ), χ=1_{K>κ}. Smooth local prefix with nonzero U,Z,A; zero solution separate. Running M locally AC monotone.

## 1. Pointwise historical H² barrier is actual and noncircular

Standard differential already used in DRNAS:
`A′+νB≤C_A ν⁻¹ sqrt(Z) A^(3/2)`.
Indeed apply Δ to NS, pair with Δu; transport and pressure cancel, remaining contractions bounded by C∫|Du||D²u|². Holder in exponents3,2,6 and Sobolev interpolation give C Z^1/4 A^3/4 B^1/2; Young gives the displayed inequality. This is the ordinary H² energy identity, not a second subtraction of critical D3. Spectral Cauchy gives B≥A²/Z. Hence A′≤A^(3/2)[C_A ν⁻¹ sqrt Z−ν sqrt A/Z]≤0 wherever A≥C_A²ν⁻⁴ Z³.

Let H(t)=max(A(0),C_A²ν⁻⁴ M(t)³). H locally AC nondecreasing. On {A>H}, A′≤0 and H′≥0; chain rule gives ((A−H)_+)′≤0 a.e. Initial positive part zero. Thus
`A(t)≤max(A0,C_A²ν⁻⁴ M(t)³)`
for EVERY actual time, including off-record excursions, no bounded number of reentries, no positive limiting U. No integrated B debit in barrier proof. This estimate itself allows A to grow if M grows.

An independent equivalent proof if dropping the B term before using spectral Cauchy: freeze current M=M(t) along [0,t]. Enstrophy production |P|≤C_P Z^.75 A^.75 implies Z′≤−νA whenever A>(2C_P/ν)^4 M³. On last interval after crossing that threshold (or start0), integrate (sqrt A)′≤C_A sqrt M A/(2ν) and ∫A≤M/ν from Z decrease. It gives sqrt A(t)≤max(sqrt A0,(2C_P/ν)² M^1.5)+C_A M^1.5/(2ν²). No summation across episodes. Both proofs are actual source bounds, not assumed future norms.

Since U≤U0, define D=U0 max(A0/Z0²,C_A²ν⁻⁴ Z0)>0. Then K≤D X and L≤C0+log X with C0=log_+(D/κ). Therefore
sup L/X≤C0+1/e,
∫_0^t L dX/X² ≤ ∫_1^∞(C0+log x) dx/x²=C0+1,
∫_0^t χ dX/X²≤1.
If M→∞, L/X→0. All these are UNCONDITIONAL on existing prefixes, no singularity excluded.

## 2. Exact weighted identity and bounded weighted cost

Chain rule incl all threshold visits and record plateaus:
`d(L/X)=2χ(n−νj)dt/X−(2χ+L)dX/X²`.
No missing term at threshold due AC positive-part calculus. Integrated signed net primitive `∫χ(n−νj)dt/X` is bounded in absolute value by the preceding explicit constants. This is a closure of weighted storage, not weighted absolute variation of n.

The weighted j term can also be bounded uniformly on a hypothetical finite singular branch. Small-product criterion independently: |P|≤||u||3||Du||6||Δu||2≤C(UZ)^1/4 A. If UZ≤(ν/(2C))⁴ at any time, Z′≤−νA while U′≤0, the product stays in this basin and H¹ remains bounded; standard continuation. Thus on a hypothetical singular branch UZ>q*=(ν/(2C))⁴ at every time. Since U≤U0, Z≥z*=q*/U0 and spectral Cauchy A≥Z²/U≥a*=z*²/U0>0. No positive lower bound on U or assumption of future H² regularity.

Young on |P|≤C_P Z^.75 A^.75 gives Z′+νA≤C_ν Z³. Divide by Z² and integrate: ν∫A/Z² ≤ C_ν∫Z + 1/Z(t)−1/Z0 ≤ C_ν U0/(2ν)+1/z*. The existing finite energy clock and Cauchy give ∫sqrt(A/Z)=∫sqrt Z sqrt(A/Z²)<∞ uniformly on the same putative horizon.

Now divide the standard H² differential by actual A M:
ν∫ B/(AM)≤C_A ν⁻¹∫sqrt(ZA)/M −∫ A′/(AM).
The first term ≤C_A ν⁻¹∫sqrt(A/Z). For f=log(A/a*)≥0, exact integration by parts gives
`−∫f′/M=f(0)/M(0)−f(t)/M(t)−∫f dM/M²≤ f(0)/M(0)`.
Hence ν∫B/(AM) bounded, and j≤B/A, so ν∫j/X=ν Z0∫j/M bounded. This is an upper estimate from the ordinary H² differential and existing energy/gradient clocks, not spending the original nonnegative j or ¾D3 twice. The single proposed identity consequently yields signed ∫χn/X bounded. **It gives no bound on ∫χn, ∫j or their unweighted deficit.** Also no claim sup W_J or total positive variation.

Why continuation does not follow: the record price in this identity is proportional to ∫dX/X²≤1 even if X diverges, unlike original ∫dX/X=logX. The endpoint storage L/X tends zero under the allowed H² cap, so bounded weighted source is not a coercive record clock. Weighted dlog X with any positive power X^{-a} likewise integrable; no contradiction to M→∞. For a useful distinct conditional clock one needs nonintegrable record weight (e.g. 1/(1+logX)); with κ=1 every growing record lies in {K>1}, but proving required signed n budget for that clock is not done here. Merely restating that unresolved condition is not closing a lemma.

## 3. Fixed-history scalar-compatible adversarial examples (not NS)

For fixed ν>0 and fixed U_*≥0, put τ=T−t, on sufficiently late **one fixed finite interval** 0<τ≤τ0 choose
`Z=M=τ^(−2/3), A=Z^(8/3)=τ^(−16/9), B=2A²/Z=2τ^(−26/9), U=U_*+6ντ^(1/3)`.
Set finite initial values at τ0. Energy U′=−2νZ exactly; U stays positive until terminal, and U_* may be positive or zero. ∫Z finite. Define P=Z′/2+νA, GA=A′/2+νB, so all displayed scalar differential identities exact. Then
`p=P/Z=1/(3τ)+ντ^(−10/9)`,
`g=GA/A=8/(9τ)+2ντ^(−10/9)`,
`m=τ^(−10/9), K=U τ^(−4/9), γ=1/K→0`,
`j=m(2−2γ+γ²), n=8/(9τ)+νm(2−3γ+γ²)`.
Both U_* cases give K→∞ (exponents4/9 or1/9) and UZ→∞ (exponents2/3 or1/3); strict spectral inequalities UA>Z², ZB>A². Pick τ0 small enough for any fixed positive constants in cited upper bounds. Bessel RHS C_B sqrt Z m^.75 sqrtδ grows as τ^(−7/6), faster than p=O(τ^(−10/9)); tensor cap C_T(AB)^.25 also grows τ^(−7/6) faster than g. H² RHS C_Aν⁻¹ sqrt Z A^1.5 grows τ^(−3) faster than A′+νB=O(τ^(−26/9)); standard Z′+νA≤C_ν Z³ holds. A=Z^(8/3)≤C M³ for late τ. These are simultaneous scalar clock tests including actual positive signs and normalization identity; no assumption of P/GA depending freely on time once scalar moments chosen (production is defined by derivatives).

The positive spectral moments themselves are compatible at each τ: normalize a=A/U,b=B/U,c=Z/U,d=a−c²>0. The symmetric matrix J=[[c,sqrt d],[sqrt d,(b−2ca+c³)/d]] is positive definite since det=(cb−a²)/d>0. Spectral measure of J against first basis vector, multiplied by U, has moments U,Z,A,B via <J^k e1,e1>, k≤3. Two positive spectral atoms are thus realizable in a scalar moment problem (not an exact R³ L² radial shell field). This does NOT establish joint actual nonlinear P,GA,pressure or temporal Fourier-mode compatibility.

Here X=Z/Z0, weighted j/X=O(τ^(−4/9)), n/X=O(τ^(−4/9)+τ^(−1/3)), integrable even individually and positive. ∫A/Z²=∫τ^(−4/9)<∞, ∫|Z′|/Z²=∫O(τ^(−1/3))<∞, ∫ B/A^(3/2)=∫O(τ^(−2/9))<∞, ∫|A′|/A^(3/2)=∫O(τ^(−1/9))<∞. L/X→0, all Stieltjes correction costs finite. Yet M→∞ in finite physical time. Unweighted net n−νj=8/(9τ)−νc has positive τ^−1 leading term on both branches (coefficient8/9 when U_*>0,13/18 when U_*=0). Thus its primitive diverges. No reactivations are needed for this scalar obstruction; arbitrary reactivation allowances cannot rescue a proof based solely on these bounded clocks.

For W=(A′/A−5µ/3)/Z with µ=Z′/Z, here W=(2/3)τ^(−1/3)>0 diverges; W_J=W+2ν(j−c)/Z also grows and diverges as4ντ^(−4/9). Differentiating assigned scalar P,GA makes the algebraic protected W_J derivative relation hold; it does not ensure the full NS differentiated spatial contraction and pressure identities. This illustrates why retaining signed GA′,P′ and full PDE constraints is essential—an estimate on weighted source alone does not force any brake.

**Precisely closed:** endpoint and Stieltjes terms, weighted j, signed weighted n primitive. **Precisely unresolved:** actual higher nonlinear unweighted/record-divergent collective compensation on ONE fixed NS history. Scalar countermodels above show what still must be ruled out via full PDE, not an actual counterexample to global regularity. Existing original master residual and ¾D3 untouched. GLOBAL REGULARITY — OPEN.
