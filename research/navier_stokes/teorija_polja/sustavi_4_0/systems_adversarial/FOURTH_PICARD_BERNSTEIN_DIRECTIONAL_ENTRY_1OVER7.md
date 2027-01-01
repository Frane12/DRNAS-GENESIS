# Fourth Picard, paired frequency shells and Bernstein amplitude control: periodic class beyond 1/10

Continuation of 1e3d930 (third Picard certificate). Same real, mean-zero, solenoidal T³ initial family U_A=A(sin y,sin z,sin x−cos x sin y), nu=1/10. Full unforced NS using exact Leray projection (all velocity axes and pressure). No velocity reset, no numerical spectral-tail assumption. Strict entry threshold nu/C=20/77 for rational C=77/200>2/(3sqrt(3)) from the paired symbol estimate [Zhang–Liu](https://arxiv.org/html/2612.05338v1), transferred to non-strict lattice bound as in 0345a28. Ordinary residual/bootstrap proof and positive damping retained, 3/4 D3 untouched. Scope T³, not general R³.

## 1. Analytic fourth Picard and controlled residual above degree six

With A parameter fixed throughout a real trajectory, let v(A)=sum_{j=1}^4 A^j v_j, v1=e^{nu t Delta}U_1, and each higher v_j solves (∂t−nu Delta)v_j = sum_{a+b=j} B(v_a,v_b) and v_j(0)=0. B(a,b)=−Pi(a·grad b). Each term represented as exact rational Fourier vector times t^p exp(−m t/10). The analytic primitive from third-order certificate applies with exact resonant case m=|k|² separated. All initial higher coefficients and the polynomial coefficientwise identity through total amplitude degree 4 checked exactly, not numerical differentiation. Four degrees produce 10, 32, 230, 1126 nonzero (Fourier k,time exponent,time power) terms.

Full NS residual is negative of sum B(A^i v_i,A^j v_j) for i+j>4, all i,j<=4. Full degree-5 convolution (3704 terms) and degree-5+6 convolution (12488 terms total) independently formed exactly on every generated output Fourier mode. No artificial Galerkin cutoff. To avoid huge unnecessary symbolic product, higher degrees bounded analytically with the pressure-preserving half-factor: if V_i=||A^i v_i||_0, then
||R_7+|| <= V_3 V_4 + (1/2)V_4².
In variant degree5 only, also add V_2 V_4+(1/2)V_3² (degree6). These are bounds on COMPLETE high-degree terms including every generated mode, not a spectral truncation. All norm estimates outward and separate from degree5/6 exact cancellation. Midpoint plus derivative interval on each full time slab as in third Picard certificate, BigInt 10^-24; symbolic pulse coefficients rational. Fixed sums of exact integer products then outward division. No hidden tail.

## 2. New sharper mixed error estimate: actual frequency shells

For a mean-zero real solenoidal w error, E=||w||_{-1}, D=||w||_1. v is smooth real solenoidal approximant. At nonzero p,q, write s=|p|, r=|q|. Pair the mixed Fourier symbol S_{p+q}(a,b) with S_{p−q}(a,conj b), where a=vhat(p), b=what(q); reality permits q→−q in the sum. The two symmetric cross products B(v,w)+B(w,v) have factor 2; applying the two pointwise bounds (half-factor, and Zhang–Liu paired bound with W=(s/r+r/s)/2) gives
||B(v,w)+B(w,v)||_{-1} <= sum_{p,q} |vhat(p)||what(q)| min(1,C(s/r+r/s)).
This is NOT the invalid replacement of mixed coefficient by C in ||v||_0||w||_0. Pairing is before the absolute bound, same Leray pressure projection. No angle/mode cutoff of w.

V_s=sum_{|p|=s}|vhat(p)|. For any beta>0 define
c_shell(beta)=max(0,sup_{r=|q|>0} [sum_s V_s min(r,C(s+r²/s))−beta r²]).
Then exactly
||B(v,w)+B(w,v)||_{-1} <= beta D + c_shell E.
Only integer n=r²<=ceil((sum_s V_s / beta)²) need be checked, since outside this finite range r sum V_s−beta r²<=0. Taking all positive integers n in that range (including those not representable by lattice shell) gives a safe upper. For each n evaluate sqrt(n) outward upper, s upper/s lower in paired term. Also classical Young bound c_classical=V_0²/(4 beta) is valid with the same beta; take min of the two UPPER bounds. This leaves every actual w frequency covered and never assumes that unrepresented shells vanish.

Under bootstrap E<=eta, ordinary δ=0.001 positive diffusion preserved:
E'+nu D <= R+mixed+C E D, beta=nu−ceil(C eta)−δ, hence E'+δ D <= R+c E.
This does not use or duplicate the D3 reserve. Adaptive eta=previous E_upper+.002 (or +.003 in larger candidate) as in 0345a28, then outward recurrence and perturbation tube. No independent maxima of separately charged geometric modes are stitched into a uniform solution.

## 3. New Bernstein convex hull in signed amplitude parameter

Previous uniform certificates bounded each A^j degree separately and summed all norms, safe but can lose cancellations. Fix Amax rational, write theta=A/Amax. On theta in [0,1] and [−1,0] separately, use t=|theta|∈[0,1] and flip odd-degree coefficients on negative side. For ANY vector-valued polynomial p(t)=sum_d a_d t^d of degree m, its Bernstein control vectors are
b_i=sum_{d<=i} binom(i,d)/binom(m,d) a_d, i=0,...,m.
Identity t^d=sum_{i=d}^m binom(i,d)/binom(m,d) binom(m,i)t^i(1−t)^(m-i) gives
p(t)=sum_i B_{i,m}(t)b_i, B>=0 and sum B=1.
Use *same global i* for every Fourier mode, never sum independent amplitude extrema per mode. Thus v(A) is a convex combination of full control fields b_i(t_phys), each mean-zero and solenoidal, not new physical solutions. Their grouped Fourier vectors have exact coefficient enclosure over a full time slab. By triangle inequality ||v(A)||_{-1}<=max_i ||b_i||_{-1}. For mixed error, linear dependence on v and the same beta for every control imply ||mixed(v(A),w)||<=beta D+max_i c_i E. Compute all shell sums from each actual control enclosure, with c_i as above. For residual degrees5+6 use degree6 Bernstein polynomial similarly, taking global max of control X^-1 sums; complete remaining degree7+8 terms bounded from respective degree-specific norms. This is a safe uniform amplitude certificate, not separate positive/negative amplitude numerical sampling. Negative amplitudes explicitly included; arbitrary solenoidal perturbations controlled by w regardless of their frequency.

Note: using Bernstein hull on finite *analytic approximant* does not imply NS solutions depend polynomially on A. The residual/error argument covers true full NS for every amplitude. Biggest improvement compared to degree-by-degree triangle is retaining actual cross-degree vector cancellation within each Bernstein control and consistent parameter across modes. In addition precise shells reduce mixed amplification. Both are norm estimates, not modifications of the velocity or pressure.

## 4. Numerical arithmetic and reproduction

All symbol/projector coefficients exact rational complex; this particular family uses purely imaginary coefficients (asserted by verifier before reducing to real integer vectors). BigInt outward fixed intervals 10^-24, grouped analytic derivative mean-value enclosures across whole dt=.01 slabs. Explicit binomial rational weights; component interval scaling exact outward, integer sqrt outward for norms, positive Taylor/geometric-tail exp as earlier. User's entire continuous family and arbitrary small smooth mean-zero solenoidal 3D perturbations are covered via exact tube radius. Adaptive comparison maintains strict positive δ so error integral D gives continuation, then strict threshold gives global regularity. Approximate v not substituted for physical evolution, residual evaluated or bounded at every generated mode.

Files:
- third_shell.js: preceding third degree with shell mixed estimate, control experiment;
- fourth_shell.js: exact degree5 and complete upper on degree6..8, degree-triangle amplitude control;
- fourth6.js: exact degree5/6 and upper degree7/8, degree-triangle amplitude control;
- fourth_bern.js: same fourth6 plus common Bernstein control, each control's own frequency shells;
- fourth_wide_bern.js: wider tested amplitudes.
Run with node; corresponding raw JSON transcripts preserved. PASS/UNKNOWN exact decisions made by BigInt. No formal Lean proof claim.

## 5. Verified results

All upper bounds are uniform over real |A|≤Amax; strict threshold 20/77 floored outward to 259740259740259740259740/10^24. For perturbation tube, radius is in X^-1 for any smooth real mean-zero solenoidal perturbation. No assumption of the original finite support.

| variant | Amax | T | entry upper | tube radius lower | status |
|---|---:|---:|---:|---:|---|
| third_shell | 11/100 | 10/1 | 0.265313309246 | 0 | UNKNOWN |
| third_shell | 1/9 | 10/1 | 0.277872388394 | 0 | UNKNOWN |
| third_shell | 1/8 | 10/1 | — | — | UNKNOWN |
| fourth_shell | 1/8 | 10/1 | — | — | UNKNOWN |
| fourth_shell | 1/9 | 9/1 | 0.260331703475 | 0 | UNKNOWN |
| fourth_shell | 2/17 | 10/1 | 0.310105742060 | 0 | UNKNOWN |
| fourth6 | 1/8 | 10/1 | 0.368307877596 | 0 | UNKNOWN |
| fourth6 | 2/17 | 9/1 | 0.282617793278 | 0 | UNKNOWN |
| fourth6 | 1/9 | 8/1 | 0.265178751725 | 0 | UNKNOWN |
| fourth_bern | 1/8 | 10/1 | 0.201679153486 | 4.98730990424e-05 | PASS |
| fourth_bern | 2/17 | 10/1 | 0.178313321355 | 8.21245955504e-05 | PASS |
| fourth_bern | 1/9 | 9/1 | 0.177335889618 | 0.000126347854387 | PASS |
| fourth_wide_bern | 2/15 | 11/1 | 0.229549443881 | 2.27626864684e-05 | PASS |
| fourth_wide_bern | 1/7 | 12/1 | — | — | UNKNOWN |
| fourth_wide_bern | 1/6 | 14/1 | — | — | UNKNOWN |

Exact integers in JSON govern inequalities, decimals in this table approximate. At 1/8 the exact Bernstein/shell entry numerator=201679153485541228804538, radius numerator=49873099042406717910. At 2/15, entry numerator=229549443881395767742018, radius numerator=22762686468370660816, tube terminal upper numerator=230513468726270628158552 (all denominator 10^24). Thus the entire uniform class has expanded from 0.105 to 2/15 (about 26.98% larger amplitude). The earlier attempts with degree-by-degree triangle are UNKNOWN despite using fourth order; common amplitude-parameter convex hull is the crucial further improvement. 1/7 and 1/6 fail this particular degree5/6 variant (no inference of nonregularity).

## 6. Additional exact degree-7 control and wider perturbation neighborhoods

For the additional 1/7 run, form not only degrees 5 and 6 but degree 7 as exact rational Fourier products, giving 32714 grouped residual terms and 33328 derivative terms. Only degree8 self V4²/2 remains norm-bounded. Use Bernstein degree7 for the exact residual polynomial. This is included as fourth7.js and fourth7_fixed.json. At Amax=1/7, T=12, full error comparison remains valid on the finite interval (min beta .03121888), but terminal bound .331334683789... > threshold; UNKNOWN. Stronger than the degree5/6 variant that exhausted its bootstrap near t=10.03, but no global regularity claim. This distinguishes failure of the sufficient entry bound from blow-up of any individual solution.

For the already validated 1/8 and 2/15, larger adaptive bootstrap margin enables wider certified initial perturbations without changing any field, coefficient or residual. fourth_tube.js / fourth_tube.json reproduce:
- Amax=1/8, T=10, margin .020, entry upper 205713712122888078389351/10^24, tube radius 353432961286612226865/10^24, tube terminal upper 215690974798371748094270/10^24. All strict inequalities PASS.
- Amax=2/15, T=11, margin .010, entry upper 235952872269317665375530/10^24, tube radius 94815239092506356702/10^24, tube terminal upper 240912544861942019096644/10^24. All strict inequalities PASS.
- These radii allow arbitrary sufficiently small real smooth mean-zero solenoidal three-dimensional perturbations, not just changing A. No assumption on their Fourier support.

The global periodic sufficient class is therefore |A|<=2/15 with perturbation radius at least 0.00009481; |A|<=1/8 has a wider tube 0.00035343. The argument does not reach A=1 delayed-growth jet, and no global regularity result for arbitrary periodic or finite-energy R³ is asserted. 3/4 D3 untouched.

## 7. Directional paired columns — sharpen shell comparison without dropping error modes

The full projected symbol has a stronger upper depending on actual integer donor p and error-input q, not just shell radii. Use [Zhang–Liu, Lemma 2](https://arxiv.org/html/2612.05338v1) pointwise (not the continuum strictness argument): for nonzero p,q, r=max(|p|,|q|), s=min(|p|,|q|), h_±=|p±q| and angle theta, define f_±=0 for h_±=0; f_±=min(1,r sin(theta)/h_±) when h_±²>=r²−s² and h_±>0; f_±=1 otherwise. For perpendicular complex coefficients a,b, the normalized 2S_{p±q} mixed symbol is bounded by f_± |a||b|. Swapping the two inputs when needed is permitted by symmetrization. For real data the substitution q→−q allows average of plus and minus absolute contributions before summing. Therefore at fixed q, L_q=|q| sum_p m_p (f_++f_−)/2, with m_p upper of actual modal norm on slab/control; mixed norm <= sum_q L_q |w_hat(q)|/|q|. Same full pressure and actual donor orientations, not separate independent axes. Both signs included; q=0 absent, h=0 handled exactly.

Exact finite columns for 0<|q|<=5, one representative of q sign after paired average. For integer p2,q2,d=p·q,h2=p2+q2±2d, r2=max(p2,q2), s2=min. Row factors with outward scale L=10^6 use 0 if h2=0, ceil_sqrt(q2 L²) if h2<r2−s2, else min(ceil_sqrt(q2 L²), ceil_sqrt(ceil(r2*(p2 q2−d²)*L²/(p2 h2)))). Average both upward. Per-control modal m_p from the SAME Bernstein control (no independent direction extremum over amplitude). For speed, round m_p upward to integer units 10^-9; every row factor integer <=5*10^6. Double-precision Number is used *only* for exact integer products and nonnegative sums with rigorous safe-integer upper check (total times row cap <=2^53−1); convert integer sum back to BigInt and round upward to fixed-point 10^-24. No floating-angle calculation.

For |q|>=5 absent from finite columns, L_q<=|q|V0. If V0<=2 beta*5 then the parabola |q|V0−beta |q|² decreases on the entire tail, which is covered by 5 V0−25 beta. Otherwise fall back to valid shell/classic full bound. At each control compute max(0, finite column surplus, tail cap), take min with old shell bound (both upper). All error modes included including arbitrary high frequencies; no finite numerical Galerkin cutoff for the unknown exact error.

Replay fourth_direction.js targets the formerly failing 1/7, with the same fourth-order analytic approximation, same degree5/6 residual and higher product bounds from earlier. No changes to the physical family or reserve. Directional coefficient is a stricter error propagation bound, not a new physics switch.

**Directional replay PASS, uniform Amax=1/7, T=12.** Exact entry numerator 250618273365053018881202, threshold numerator 259740259740259740259740 (denominator 10^24). Error upper .09378775007480962 (decimal), amplification upper 24.7138006287092. Certified perturbation radius numerator 59034239662006217503; tube terminal upper numerator 252077233794327277834131. In contrast, the more expensive degree7 exact residual replay with the shell-only bound had amplification 165.84 and UNKNOWN at the same A,T. The directional replay uses degree5/6 exact and bounds remaining degree7/8 in full, so its residual integral is actually larger (.04105694 vs .02781236); the improvement is demonstrably in mixed error propagation, not hiding a residual or changing the physical field. The global periodic certified amplitude interval is now |A|<=1/7 with arbitrary additional smooth real mean-zero solenoidal perturbations up to X^-1 radius floor 0.00005903. This is +36.05% over the previous 0.105, +14.29% over 1/8, not a sharp upper limit. No 1/6 certificate established. All tests are reproducible exact rational/interval arithmetic and do not establish regularity of arbitrary 3DNS on R³, nor the A=1 delayed-growth jet. GLOBAL OPEN, 3/4 D3 untouched.
