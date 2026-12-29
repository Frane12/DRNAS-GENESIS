# DRNAS joint interband–material regeneration attack

**Status: exact necessary conditions and conditional continuation gates; global regularity OPEN.** No new physical cubic dissipation allocation. Inspired by the interband memo; the original supplied PDF and private archives are not redistributed. All derivations below concern actual unforced NS on R³ unless explicitly periodic. Let (E=||u||_2^2/2), (Z=||∇u||_2^2/2), (L=-Δ), (P(u)=-⟨Lu,(u·∇)u⟩), (D=ν||Lu||_2^2); (E'=-2νZ, Z'=P-D). Set (M=max_{[0,t]}Z, X=M/Z_0, ℓ=log X), (w=(1+ℓ)^{-1}). Other G-entropy notes use twice these E,Z; the ratios X and z remain the same. Take smooth nonzero data and smooth compact prefixes with enough Sobolev regularity for all contractions; no uniform future Sobolev norm.

## 1. Exact signed high-self ledger, not merely a positive-part estimate

Let (K(t)=K_0 X^s, 0<s≤2/5). For either orthogonal high-frequency projection or smooth radial multiplier (v=(1-χ(|∇|/K))u), (l=u-v), take (χ=1) for |ξ|≤K and 0 for |ξ|≥2K, with 0≤χ≤1. For the smooth split the strain (S_θ=S(v)+θS(l)) has pointwise Fourier multiplier in [0,1] and (||S_θ||_2²≤Z). In R³ Betchov follows by integrating the null Lagrangian det∇u on smooth decaying approximants, extending by H^s convergence; tr A³=3det A and tr A³=tr S³+3ω^TSω/4. Thus
$
 P(u)-P(v)=-4\int_0^1\int S(l):S_θ²,qquad
 |P(u)-P(v)|≤(4/√6)||S(l)||_∞ Z.
$
For orthogonal bands the stronger coefficient is (Z_v+Z_l/3). Smooth filter (D-D_v≤8νK²Z); sharp filter (D-D_v≤2νK² Z). Bernstein (||S(l)||∞≤C K^{5/2}√E_0). Therefore the whole error (e(t)=[P(v)-D_v-Z']/M) satisfies (\int_0^t|e|≤C_data\int_0^t Z≤C_data). No derivative of the moving cutoff occurs in this instantaneous identity. On every prefix,
$
 \int_0^t (P(v)-D_v)/M=\log X+Z(t)/M(t)-1+\int_0^t e.
$
On each complete record stage ([t_j,t_{j+1}]) from (2^jZ_0) to (2^{j+1}Z_0), the left side is (log2+e_j), (\sum|e_j|<∞). Same on its active-record subset, and total signed off-record contribution is absolutely bounded: off record (Z') integral with constant stage M telescopes across troughs; over arbitrary subsets no absolute bound on (Z') claimed. A uniform positive deficit on any infinite subsequence of complete stage actions contradicts this, without a density hypothesis. In particular every sufficiently late complete stage must have positive high self somewhere. With the critical weight on active records,
$
 \int_{Z=M} w(P(v)-D_v)/M=\log(1+\log X)+O_data(1).
$
The lower coefficient 1 is exact under this half-norm convention. In full enstrophy convention multiply by 2. A smaller leading upper would suffice. These are necessary ledgers, not upper estimates.

An admissible adaptive instantaneous choice may instead use **actual** low norm and dissipation: (||S(l)||∞/M≤C_data), ((D-D_v)/M≤C_data Z). These gates must be evaluated together and include transition masks; arbitrary expansion of K is not paid. Use the fixed monotone K above for the heat-tail proof below.

## 2. Centered exact signed square (alternative gate, not a second payment)

For sharp fixed high-pass band, (n=-P_{≥K}\mathcal P[(v·∇)v]), (A_v=||Lv||²), (α=Z_v/E_v), (C=Lv-αv), (V=||C||²=A_v-2Z_v²/E_v).
$
 P(v)-D_v=-ν||C-n/(2ν)||²+||n||²/(4ν)-2νZ_v²/E_v.
$
At v=0 set physical rates zero. Orthogonality (⟨n,v⟩=0) is essential. Sobolev and Hölder imply (|P(v)|/D_v≤C(E_vZ_v)^{1/4}√{1-2Z_v²/(E_vA_v)}/ν); thus positive net requires ((1-2Z_v²/(E_vA_v))² E_vZ_v≥cν⁴). The ordinary Gagliardo–Nirenberg estimate gives $P(v)\le C Z_v^{3/4} A_v^{3/4}$. **On the positive-self sector $P(v)>D_v=\nu A_v$ it follows that $A_v<C^4\nu^{-4}Z_v^3$**, since $A_v>0$ permits division by $A_v^{3/4}$. This is an upper bound, not a lower bound. Equivalently, the complementary large-palinstrophy sector $A_v\ge C^4\nu^{-4}Z_v^3$ has $P(v)-D_v\le0$. Only this complementary sufficient gate was meant by the previous wording. On a fixed-cut stage, (v_t=-νLv+n+f) with actual mixed donor (f=-P_{≥K}\mathcal P[G(u)-G(v)]). Exact (E_v'=⟨v,f⟩-2νZ_v), (E_vα'=⟨C,n+f⟩-νV), (C'=(L-α)v_t-α'v), (n'=-P_{≥K}\mathcal P[(v_t·∇)v+(v·∇)v_t]), (P'=⟨(L-α)v_t,n⟩+⟨C,n'⟩). Keep f: the paid mixed enstrophy integral is not a bound for its derivatives or its weighted contractions. Record-cut changes require explicit shell endpoint transfer if differentiating. No fixed high-tail monotonicity assumed.

## 3. Actual dyadic activation and fresh localized price

Take a smooth Littlewood–Paley decomposition (Δ_i) with annuli comparable to (k_i=2^i) in fixed inverse-length units, (B(v)=\sup_i k_i^{-1}||Δ_iv||∞).
Order the three factors of the Betchov cubic by frequency (i≤j≤h). Fourier support forces (h=j+O(1)). Bound the low strain by (C k_i² B(v)) in L∞, the comparable high strains in L², and sum (\sum_{i≤j+C}k_i²≤C k_j²). Finite neighboring indices and Plancherel give (|P(v)|≤C B(v)||Lv||²).
Hence (P(v)>D_v) forces an actual LP block (k_i≥cK, k_i^{-1}||Δ_i u||∞≥cν): use smooth high-pass convolution uniformly L¹ bounded on Δ_i u. Bernstein also implies true Fourier annular (k_i||Q_i u||²≥cν²), where Q_i is sharp solenoidal annular projection containing the LP support. The norm is actual u, not an adjoint field.

Frozen-block Duhamel over ([t-τ_i,t]) has old term bounded by (C√{U_0 k_i}e^{-cνk_i²τ_i}) in the normalized block norm. Choose (τ_i=(cνk_i²)^{-1}\max(1,\log(C√{U_0k_i}/ν))) with constants giving half the required amplitude. New projected heat kernel /k_i has radial majorant (C_N k_i²(1+k_i|x|)^{-N}e^{-cνk_i²(t-s)}≤C/|x|²), for N>3, from smooth annular multiplier derivatives. Hardy–Littlewood rearrangement removes varying centers at each instant. Thus fresh activation requires (\int_{t-τ_i}^t I(G)≥cν), (I(G)=\int|G|^\#(x)/|x|²dx).

For any causal localized receiving cutoff F from LOCAL_PRICE, (I(G)≤C D_{r,F}/ν+C(F+b)^{2/3}(UZ_full)^{1/6}), (U=2E, Z_full=2Z). Its low cost is integrable. Each sufficiently late heat-fresh event costs at least (cν²) in *the actual material-G localized radial dissipation*, apart from that integrable cap, without debiting physical D3. On an unbounded-record path pick an infinite disjoint subsequence since (K→∞, τ_i→0). This alone does not ensure harmonic density of stage indices. Do not equate infinitely many disjoint windows with every stage or with the weighted budget.

The alternative true sharp annular Duhamel lower also confirms the physical cubic cost: for actual (e=Q_i u(t), E_i=||e||²) and old pairing ≤θE_i, testing by (φ(s)=e^{ν(s-t)L}e) gives ((1-θ)E_i≤C\mathcal D_i^{2/3}ν^{-1}E_i^{1/2}k_i^{-1/2}). Weighted spatial Cauchy with |u||∇u|², Sobolev of |u|^{1/2}u, Bernstein (||φ||_{9/4}≤Ck_i^{1/6}||φ||₂), and heat time integration prove this inequality. Therefore (mathcal D_i≥cν³). It is only a lower necessity, not a new independent reserve. We use the material-G price instead; no D3 spending.

## 4. Dyadic causal heat-tail storage avoids selecting windows

Define for each smooth block
$
 b_i(t)=k_i^{-1}\sup_{r≥0}e^{cνk_i²r}||Δ_i e^{νrΔ}u(t)||∞,quad
 I_i(G)=\int k_i²(1+k_i|x|)^{-N}|G|^\#dx,
$
with fixed small c>0 below band heat rate and N>3. Semigroup exactly gives (b_i(e^{νhΔ}u)≤e^{-cνk_i²h} b_i(u)); Duhamel and the band kernel give (b_i'+cν k_i² b_i≤C I_i(G)) distributionally. This is a true norm, not a derivative of a maximizing time; local AC follows from norm Lipschitz bound in L² on fixed smooth prefixes. Smooth high-pass is uniformly L¹ bounded on blocks. Ordered Betchov now bounds the low factor individually by (C k_i² b_i), and sums the comparable high L² factors by CZ, giving
$
 |P(v)|/M≤C\sum_{k_i≥c_0K(t)} k_i² b_i.
$
Monotone cutoff removes nonnegative b_i at transitions. Sum the scalar inequalities over active indices (first finite truncations, then nonnegative convergence), retaining favorable removed masses. (B_K(t)=\sum_{k_i≥c_0K}b_i(t)≥0), finite initially from smooth data. Consequently
$
 \log X ≤C_data+C/ν\int_0^t\sum_{k_i≥c_0K(s)} I_i(G(s))ds.
$
There is no overlap debit and no positive floor on E. The kernel sum is bounded by (C/|x|²) and has total L¹ mass ≤C/K (each term's L¹ mass C/k_i). Apply the high radial cap of LOCAL_PRICE, Hardy and rearrangement. Choose
$
 F_{new}=F_* (K/K_0)(1+Z/Z_0),\quad
 F_{old}=\widetilde F_* (1+Z/Z_0)^{5/4}(U_0/U)^{1/4}.
$
Either threshold alone is valid. An alternative even in the vanishing-energy branch is F_new=F_* (K/K0)(Z/Z0)(U0/U)^δ, 0≤δ<1: its cap price F_new/K is proportional to Z U^(−δ), integrable by the exact kinetic law, and the b/K term is separately paid. Do not multiply the additive 1 in z by U^(−δ). The logarithmic velocity of this alternative is sM′/M+Z′/Z+2δν Z_full/U on a nonzero prefix. No arbitrary future U floor. Even (F=F_{new}+F_{old}) is valid: split min(g,C(F+b)) into the two corresponding clips and fixed b. Bound first by kernel mass times cap (C(F_{new}+b)/K≤C(1+Z/Z_0)), second via (C(F_{old}+b)^{2/3}(UZ_full)^{1/6}≤C_data(1+Z/Z_0)). For (w_F=(\sqrt{g+b}-\sqrt{F+b})_+) and (D_{r,F}=4ν||∇w_F||²),
$
 \int_0^t D_{r,F}≥cν²\log X-C_data.
$
The constant is finite positive, not the optimized kernel constant of LOG_PRICE. On records with s=2/5 the new receiving cutoff grows at least as (M^{7/5}), with the original U-degenerate term also retained. This is a stronger localized necessity, **not an upper**.

## 5. Critical weight with no stage-density assumption

Let (A_F(t)=\int_0^tD_{r,F}). The preceding estimate holds for every prefix, not merely selected events. Since (dw≤0, w(0)=1), Stieltjes integration gives
$
 \int_0^t w\,dA_F=w(t)A_F(t)-\int_0^t A_F dw≥cν²\log(1+\log X)-C_data.
$
Multiply the *same* localized entropy inequality (r_F-v_F≥E_F'+(1-η)D_{r,F}+(1/4-η)D_{a,F}-C_η) by w, 0<η≤1/4. Then terminal (wE_F≥0) and (-\int E_F dw≥0). Thus
$
 \int_0^t w(r_F-v_F)≥c_η ν²\log(1+\log X)-C_{data,η}.
$
(v_F=F'/(F+b)\int(g-F)_+) is signed; for F_new, (F_{new}'/F_{new}=sM'/M+Z'/(Z_0+Z)); F_old uses (5Z'/(4(Z_0+Z))+νZ_{full}/(2U)). Keep combined actual derivative, including off-record falls. No assumption of monotonic F. Subloglog signed upper (or leading coefficient strictly below the necessary coefficient) on any unbounded-record subsequence would suffice. For original LOCAL_PRICE alone the explicit heat-kernel coefficient (1/(2K_{heat})) follows by fixed ρ,η first and taking their limits after liminf. Distinct estimates are alternative, not additive. This uses only the one G-entropy low payment and ordinary energy.

## 6. CORE adversarial checks

Exact rational periodic replay of the supplied W counterexample gives (Z=601/6400, Y=1317/3200000, Y'=1029354373/211200000000, W(0)=12665098764800/4305383359233>1) (8,8,16,64,240 convolution mode counts). Thus fixed W≤1 on active growth fails in periodic continuum.

Actual R³ initial-field obstruction: periodic solenoidal (V=(0,a\cos x,b\cos y+c\sin(x+y))) has (P(V)=abc/4>0) in volume means. Localize by (v_ε=\mathcal P[W(εx)V(x)]) with nonnegative Schwartz bandlimited envelope; spectral packets stay away from zero, leading cubic average (ε³P(v_ε)→abc\int W³/4>0). Fix small ε, smooth solenoidal real finite-energy v. Scale (h_λ=λ^βv(λx)), 1<β<3/2, gives (E_h∼λ^{2β-3}→0, Z_h∼λ^{2β-1}, P_h/D_h∼λ^{β-1}→∞). Add orthogonal low band to fix total E. For any predetermined sublinear K∼Z^s choose β close enough to 1 that s(2β-1)<1. This defeats universal instantaneous high-self suppression from E alone at such K. It does NOT defeat a fixed-data cumulative estimate, nor imply a singular PDE trajectory. Keep this witness in all future static gate tests.

## 7. Single closure program

GENESIS: attack signed weighted high receiving (r_F-v_F) at the combined causal F, retaining the actual pressure, transport, deformation and mixed tensor. Alternatively attack unweighted per-stage centered high-self action with real f and angular response. Do not replace the target by bounds on individual maxima. Need upper strictly below necessary log-log coefficient or a fixed stage deficit on infinitely many complete stages.

CORE: try sustained overlapping regenerations, vanishing high kinetic mass, distinct-band migration and fast reactivation. Attack joint inequality, not detached scalar cutoffs. The heat-tail estimate already pays overlap once; no further allocation. Check signed derivative at zeros and moving boundaries; preserve adverse fields and all failed attempts.

NEMESIS: read back same archived fields with exact hashes; frozen sharp cuts for spectral polynomial diagnostics, smooth cutoff for analytic tail, separately measured. Compute P(v), Dv, high receiver full P, actual mixed Betchov, weighted signed ledger, variance, dyadic b_i/heat tail, actual localized (D_{r,F},D_{a,F},v_F,r_F). Distinguish finite collocation diagnostics from PDE theorem, retain all spatial/time/threshold defects. Continue only after strict full-field gate, not after coarse sample signs. The latest stored page235 moving test uses a different, lower threshold and is not evidence for the combined cutoff. No new expensive run forced by this note.

NON-HALLUCINATING: require actual signed all-time telescopes, complete stage logs and independent proof re-derivation. Compare all normalizations across G and enstrophy; do not sum two alternative coercive budgets. Publish no victory. The precise remaining problem is a *uniform upper* on one of the stated physical signed integrals. Showing every renewal costs something is insufficient unless a fixed-data total budget also controls that cost.

## 8. Independent NEMESIS numerical readback (2026-12-28)

All three original public release ZIP digests verified; 15 N320-primary states and .03/.04/terminal on N320 dt/2 and N352 verified against their Fourier SHA, time and mode table. No new evolution. Periodic volume means, FULL Z; therefore factor 2 in normalized rate. Sharp cut K=K0(M/Z0)^.4, no rounding. All cubic products are evaluated on a grid with physical length per axis >3 times the native cut on the actual (3,4,2) invariant lattice. This is separate from the smooth analytic high-pass.

| K0 | Positive net nodes / 15 | Signed integral 2(Pv-Dv)/M | Positive part integral | maximum component bN |
|---:|---:|---:|---:|---:|
|4|0|-0.001511181223|0|5.09865e6|
|8|7|-1.210480895e-6|1.969596659e-7|45608.5|
|16|0|-7.890421643e-10|0|435.123|
|32|0|-5.311737391e-13|0|0.887904|

Trapezoid sampled full log record action .6925248700111448 versus endpoint .6931471806985036, defect -.0006223106873587403. The algebraic split closes to 1.12e-16; independent Betchov mixed cubic to 1.46e-11 absolute. That does NOT certify the time quadrature. Near-zero differences are reported in absolute units, not exaggerated relative signs.

K0=8: positive Pv-Dv at seven samples .01–.04, negative at .045 onward. The moving sharp cutoff can jump between shells, so do not linearly interpolate a physical crossing. At the final accepted record ALL FOUR self P(v) are negative, while their full high-receiver production is positive (N352 full P_rec=(30985.9668,15574.8009,1432.40547,1.72606955)). The actual frozen-cut high enstrophy rates are positive at each cut. Hence incoming lower/mixed interactions feed all these high receivers even when their autonomous self interaction brakes. This is not a derivative of the moving band. The first record mixed contribution nearly pays the entire observed log action; its finite total budget only excludes paying infinitely many record stages. Do not extrapolate the first record to any later stage.

The recovered but unaccepted N384 partial checkpoint at .05404 was also inspected independently: fixed K=8, Pv=+3.899923947, Dv=.0006204565. This is a genuine adverse finite periodic diagnostic, not permission to promote the rejected trajectory. Keep the original spatial gate unchanged.

Auxiliary stored summary JSON retains the complete four-cut integrated results, matched states, and full K0=8 sampled P,D sequence. The accompanying readback script reproduces the algorithm without evolving any field. It was reconstructed from the independent executed analysis; do not claim a new certified run merely from this script.

Latest existing page235 result (commit 57be5648): moving localized R_F-v_F around -10.27417 on N320 but entropy change about -9.04 and N352 defect about -.01086. Not a certified full cumulative upper; the combined higher threshold in section 4 still needs an independent matched full-field measurement.

**FINAL STATUS: GLOBAL REGULARITY OPEN.** Next decisive attack is the signed upper, not another lower bound or an imposed brake.
