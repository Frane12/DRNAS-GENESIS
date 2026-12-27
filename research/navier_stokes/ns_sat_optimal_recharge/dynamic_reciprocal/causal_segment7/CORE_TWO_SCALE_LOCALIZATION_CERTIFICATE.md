# CORE strict two-scale localization certificate: frozen alpha and sigmoid, causal boundary signs, periodic weighted margins

Scope: exact initial compact R³ data and exact periodic computational-box initial data, separately. No finite sampled grid claim, no later periodic-to-R³ time transfer. Frozen test failures at L=4π (6bc307...) and L=8π (3633438...) retained. Same alpha=133/125, same smooth sigmoid, no threshold relaxation. Sufficient radii below are intentionally conservative and NOT physically simulated. J_E/A,¾D3 protected.

## 1. Tiny true periodic margin and causal failure diagnosis

Frozen four cosine modes from 7d1896..., rational alpha=133/125, exact averages:
U=126.340608, Z=284.681216, A=705.362432, ||q||²=1438.358016,
P′=248−9856 alpha²/45 > 0 (display .0458183111),
p′=P′/Z ≈ .0001609460285257,
full pressure mean ≈−5.052360734924, rr onset mean ≈9.475085365608.
The decimals U,Z,A,qq are exact finite rationals; the other decimal previews are not used in sign proof. P′/||q||²≈3.18546e−5. This is a true tiny difference of two quartic terms both order5 in p′/Z units. It is not comparable to the much larger rr pressure margin. Q² and full pressure MUST be evaluated with correlated absolute error smaller than this cancellation margin; H² edge tails or projection residuals alone are not certified signs.

Exact compact even curl cutoff u_L=curl(c_L a_per) is even, ω odd, q even, hence P(0)=0 exactly. Moreover the pure viscosity part of P′ at time0 vanishes EXACTLY: in ν differentiation of ∫ω·Aω, each term Δω·Aω, ω·ΔAω, ω·AΔω is odd. Actual initial p′_NS equals Euler p′ (independent of ν) for this same compact initial field. Negative sampled Euler p′ cannot be fixed by tuning ν; but the sampled signs are not exact continuum due resolution/image uncertainties. A finite cutoff itself may be genuinely adverse.

## 2. Exact sideband mechanism (not finite compact asymptotic coefficient)

As independent analytic comparison, modulate periodic vector potential by c=1+η cos(κ x_j), take actual curl(c A_per), κ=1/n small rational on enlarged torus, all generated modes. Base Fourier rows unchanged; new velocity coefficients at k±κ e_j are η/2 times [a_k ∓ κ e_j×(k×a_k)/|k|²]. Reuse exact ordered q and pressure convolution from 7d1896..., now as polynomials in η and Taylor κ. At η² degree compute exact K_j=2 [η² κ²]P′; leading η²κ^0 is 3P′base from mean c⁴. Equivalent normalization is derivative cost ∫c²(c′)²≈η²κ²/2. For each pressure denominator |k_0+sκe_j|² expand quotient to κ² at nonzero k0 (formal polynomial long division); at k0=0,s≠0 numerator's κ⁴ coefficient divided by s² supplies κ² term. Zero exact output omitted. Thus genuine low output contributions are included, not lost at κ→0.

Exact rational K_q, K_pressure, K_total, low-pressure subcoefficient:
x:
K_q=250965056/28125,
K_pressure=−3661967825113616/177978515625,
K_total=−2073829580113616/177978515625,
K_low=−1813501838304/244140625.
y:
K_q=1031661536/140625,
K_pressure=−540045276613616/177978515625,
K_total=765651354886384/177978515625,
K_low=−2673763838304/244140625.
z:
K_q=489473048/46875,
K_pressure=−3077928369909464/177978515625,
K_total=−1219460390784464/177978515625,
K_low=−3966821353216/244140625.
All K_q positive; pressure corrections negative, especially x and z; sum K_total negative. True slow modulation can therefore destabilize the local P′ margin through pressure even while q² increases. This identifies a concrete causal possibility independent of numerical grids. It is not a proved coefficient of the frozen compact product sigmoid (which includes corner/edge and nonlocal zero-mode effects), and it does NOT justify a finite radius sign forecast or monotonic radial extrapolation. In particular sampled L8π is more negative than L4π, so do not claim approach monotonic.

## 3. Explicit conservative compact envelope bounds (unchanged actual profile)

L=nπ, integer n, taper d=√L≥1. V=(2L)^3 is plateau volume, support cube radius R=L+d, shell volume S≤7V d/L (d≤L). Actual c_L=prod_i ψ((|x_i|−L)/d) with ψ=1 before0,0 after1 and same code sigmoid e^-1/(1-t)/(e^-1/(1-t)+e^-1/t) on (0,1). Use crude derivative bounds |ψ′|≤24,|ψ″|≤960 (elementary denominator≥e^-2>1/8, derivative quotient). Thus |∇c|_F≤42/d, |D²c|_F≤3000/d². Modes u,a_per have Fourier amplitude sum <30, first derivative/omega bounds ≤60 (all |k|≤2). 
G_L=∇u_L=c G_per+local shell correction, and exact product rule gives correction sup ≤3780/d+90000/d²≤10^5/d:
u⊗∇c, ∇c×∇a, D²c×a all retained. δω≤2·10^5/d, δq=q_L−c² qper≤3·10^10/d, δF=tr G_L²−c² Fper≤2·10^10/d, δT=ω_L⊗ω_L−c² Tper≤5·10^10/d, all supported shell. Therefore normalized L² correction e≤3 times each coefficient times L^-3/4 (since sqrt(S/V)/d≤sqrt7/(√Ld)). For direct H pressure multiplier M(k)=−kk^T/|k|², symbol difference to nonzero k ≤8 |ξ|/|k| for all ξ; by Plancherel exact
||M[g exp(ikx)]−M(k)g exp(ikx)||₂≤(8/|k|)||∇g||₂.
Periodic Fper mean0, finite modal sum ≤3600; ∇c² norm normalized≤2·42·3 L^-3/4. Thus ||H_L−c² Hper||₂/√V≤7·10^10 L^-3/4. Actual H_L norm normalized <10^11 using support volume≤8V and ||Fper||∞≤3600. Likewise q_L norm normalized <10^11. Pair pressure with T_L, using receiver normalized error≤1.5·10^11 L^-3/4 and c² Tper norm≤√8·3600; local q² difference estimates. Oscillatory integral of each nonzero Fourier mode in c⁴ times periodic quartic:
|∫ c⁴ e^{ikx}|/V≤4·42·7/(L|k|), by integration by parts. Total quartic Fourier l1≤2·3600². Thus the same amplitude envelope factor owns BOTH terms:
|P′_L/V−(∫c⁴/V)P′per|≤10^23 L^-3/4.
This is rigorously sufficient, not sharp. Since ∫c⁴≥V, P′per>1/25, any L≥10^34 multiple π yields P′_L≥.02 V. Full original pressure negativity sign alone is much easier than this near cancellation.

Practical analytic intervals (wide, certified sign UNRESOLVED; do not use sample sign as exact): use |P′_L/Z_L|≤3||G_L||∞² since q²/Z≤||G||∞², CZ L² pressure H norm≤||G||∞√Z, ||ω||₄²≤||ω||∞√Z, ||ω||∞≤sqrt2||G||∞. For L=mπ use π>3, integer lower d values 3,4,6,9,13 when m=4,8,16,32,64. G upper = ceil(60+3780/d+90000/d²). Thus conservative intervals:
4π:[−384427200,+384427200],
8π:[−131870700,+131870700],
16π:[−30528300,+30528300],
32π:[−7603392,+7603392],
64π:[−2344368,+2344368].
All contain0. These are envelopes for actual exact compact R³ initial field, not computed periodic-box/grid intervals. Finite_shell's tighter exact rational calculator ce1d6aaf756dccfc41c4aa4c9639d8381f5d252e gives alternative sharper sufficient bounds; do not combine independent credits.

For rr onset H1 (true ∇curl L^-1 q_L), no generic L∞ CZ assumed. Provide crude explicit Wiener norm option:
Let W(f)=(2π)^(-d/2)||fhat||₁, W products submultiplicative; ||f||∞≤W(f). For 1D cutoff g, split ordinary Fourier integral at 1/L and1/d: low ≤8, mid ≤4log(L/d) since ||g′||₁=2, high ≤4 sup|ψ″|. For derivative orders r=1,2 split at1/d and integrate twice by parts, yielding W(g^(r))≤(d_r+d_{r+2}) d^-r, d_j=sup|ψ^(j)|. Coarse d_j≤10^60 for j≤4: h=e^-1/t derivatives up to4 bounded by (2m)!(2m)^(2m)<10^12, denominator≥1/8, quotient recurrence gives at most (8·2·10^12·16)^4 times a bounded first factor (<10^60). Thus every W(g^(r)),r≤2 bounded by 10^61(1+log L)d^-r. Product c derivatives ≤10^183(1+log L)^3 d^-|β|. The finite modal and local curl product expressions then W(G_L),W(ω_L)≤10^186(1+log L)^3, W(q_L)≤10^373(1+log L)^6, and W(∇v1_L)≤10^374(1+log L)^6 using bounded symbol of ∇curl L^-1 (tensor factor absorbed). These are explicit but deliberately enormous estimates.

Periodic qper has zero mean (div form). Same L² nonzero-mode modulation estimate for ∇curl L^-1 (symbol difference ≤32 |ξ|/|k|) gives
||∇v1_L−c² ∇v1per||₂/√V≤10^12 L^-3/4.
Then actual quadratic pressure F1 difference e_F1 ≤10^390(1+log L)^6 L^-3/4 using Wiener bounds just established. Its periodic leading tr(∇v1per)^2 has zero mean by divergence-free reconstruction. Apply actual Hessian multiplier modulation on c⁴ F1per to obtain
||H1_L−c⁴ H1per||₂/√V≤10^391(1+log L)^6 L^-3/4.
No claim finite practical radius rr bound; large enough gives actual exact coefficient sign.

## 4. Certified periodic matched pressure quadrature at epsilon_per=1/16

Code pin53defb9d2bd2f569256fa481e72b58e9a84a923e, core_four_mode_periodic_weighted_exact_margin.js. All finite Fourier coefficients generated as reduced BigInt rational numbers; actual Hfull 24 nonzero modes, Hrr 92 nonzero modes. Exact sum of upper-triangle absolute Fourier coefficients <400 and <2700 respectively (checked by rational integer comparison in script); thus tensor sup ≤800,5400. Vorticity component amplitude sums exactly 26.512,22.512,16.512; consequently rho=|ω|²/Z<6 and |ω|<40. All actual pressure/weight contractions, no clipping.

Let b=log(1+16rho). For x=2rho/6−1 in[-1,1], b=log(A)+2sum_{n>=1} (-1)^(n+1) r^n T_n(x)/n with r=(sqrt97−1)/(sqrt97+1)<9/11. Truncate degree44. Tail uniform ≤2(9/11)^45/[45(1−9/11)]<34/10^6 (strict rational comparison). rho coordinate Fourier degrees≤2, h_full=−ωHω/Z degree≤4, h_rr degree≤6, so products truncated polynomial b*h have degree≤94 each coordinate. Uniform 96³ trapezoid integrates them EXACTLY (no nonzero mode multiple of96). Difference between exact integral of actual log product and exact grid avg ≤2 tail * corresponding L1 bound; for h use |h|≤Hsup rho and both grid and continuum rho mean1 (degree2 exact). Hence quadrature errors in ∫ b h_full <.0544, ∫ b h_rr <.3672, B<.000068 and C0<.00000425. These do not presume unresolved Fourier alias negligible; they explicitly bound it.

Floating arithmetic certificate for deterministic reducer, independent of Math.sin/log implementations:
* IEEE binary64 round-to-nearest u=2^-53. BigInt coefficient numerator/denominator normal magnitude below 10^100 (script checks sizes for H; input vector rationals much smaller); conversions and division relative error ≤4u<10^-15. All operations finite normal or true zeros at displayed scales. 
* Grid angle x=2 π_0 m/96, m∈[-48,48], π_0 decimal3.141592653589793 known rational interval |π−π_0|<3·10^-16. Binary64 input conversion and elementary angle operations give abs angle error <2·10^-15. sin/cos by 20-term recurrences at |x|<3.2: sum of abs series terms <13, each term recurrence ≤3 roundings per step, γ60<7·10^-15 and summation γ21<3·10^-15. Tail next term <10^-20; trig derivative ≤1. Combined table absolute error <10^-12 (generous). No reliance on hardware transcendental rounding.
* Separable Fourier evaluation first sums ≤92 coefficient terms per partial group and then ≤9 z groups (actual modes coordinate≤4), each elementary product/sum binary64. Using trig table bound and coefficient conversion, first partial abs error≤3·10^-12 times group l1; second sum error<10^-11 l1, safely take 10^-10 l1. Hence vector ω absolute error<2·10^-8 (total l1<66), Hessian operator error<3·10^-6 (l1<2700 upper triangle, at most9 matrix entries). Z evaluated from exact formula error<2·10^-13 (Z>284). Thus computed rho error<10^-8, and h error<10^-4: first perturbation ≤[(2·40·2·10^-8+(2·10^-8)^2)·(5400+3e−6)+40²·3e−6]/284<5·10^-5, scalar contraction operation rounding far smaller.
* Log algorithm reduce positive v=1+16rho≤97 to [1,2] by exact divisions2, integer factor≤7. Evaluate log v=2sum_{j=0}^{29} y^(2j+1)/(2j+1), y=(v−1)/(v+1), |y|≤1/3; add factor*log2 same series. Remainder≤2(1/3)^61/[61(1−1/9)]<10^-29; recurrence rounding <10^-12 by γ100 and abs sums≤1 (range reduction exact); input v error≤16·10^-8 plus negligible adds, log derivative≤1. Combined δb<2·10^-7. Exact b<5.
* Sample B=rho b error<6·2e−7+5·1e−8+tiny<2e−6; C0=rho−b/16 error<3e−8; b*h error≤5·10^-4+32400·2e−7+tiny<.01 because |h|≤6·5400. Naive accumulation of 96³=884736 terms: γ_N<2·10^-10, per-average rounding bounded by γ_N times maximum sample (<200000 for b*h), hence <.00004. Finally B,C0 arithmetic errors each <.001 and bh errors <.02 (loose but derived, not arbitrary). Raw h averages taken from exact rational formula; rho grid exact continuum mean.
* Script produced rounded display B=3.3096803336476004,C0=.8538246553858927,bh_full=−24.061851404507152,bh_rr=47.468924491169055. It checks wider rational-display intervals B∈(3.3096,3.3098),C0∈(.8537,.8540),bh_full∈(−24.062,−24.061),bh_rr∈(47.468,47.470). Add above arithmetic and quadrature error; combine with exact h_full, h_rr and Be=B−C0 denominator strictly positive. Simple interval arithmetic gives safe strict matched pressure enclosures FULL [−9,−7], rr onset [15,17]. This is a rigorous periodic weighted margin with explicit quadrature and arithmetic. It is not an interval certificate of any finite compact or sampled R³-equivalent box.

## 5. Frozen matched compact origin transfer and explicit (very conservative) L*

Keep exactly epsilon_L=1/(16V), b_scale=1 as frozen preflight (physical regulator fixed per chosen L). Since Z_L/V→Zper and density epsilon scales by V, actual logarithm on plateau approaches same periodic epsilon_per=1/16, not a different diagnostic. For L≥10^34, ||u_L||∞≤31,||ω_L||∞≤61 and Z_L≥V Zper>200V. Support volume≤8V; thus b_L≤log(1+16*61²/200)<10; C0∈[0,1]. Be_L≥(1+epsilon_L V_s) log(1+1/(epsilon_L V_s))−1≥1.5 log3−1>1/2 by convex Jensen over actual support V_s with epsilon_L V_s≤1/2. So |b−C0|/Be≤22 uniformly. Actual Z_L/V error ≤10^13 L^-1/2 by previous omega shell L², amplitude envelope shell volume and oscillatory integral. On plateau rho times V=|ωper|²/(Z_L/V), denominator ≥200; actual log is Lipschitz in this normalized density with constant16; both bounded. Thus difference in B and C0 from periodic value ≤10^16 L^-1/2 (plateau denominator shift plus full shell fraction), and Be stays bounded below.

For either H_L or H1_L approximate it by c² Hper or c⁴ H1per as in §3. Receiver normalized L² bounded by 22·61²√8/200<10^4. Pair actual pressure error with true weighted receiver. On plateau compare reference weighted integral exactly periodic, differences of Z/V, B,C0,b and Be bounded above; finite periodic H∞ ≤5400 for H1, shell weighted reference contribution O(S/V) bounded explicitly. Safe combined weighted/raw pressure error from normalized per-unit-Z values:
10^400 (1+log L)^6 L^-3/4 + 10^30 L^-1/2.
At L≥10^1000 (multipleπ) this is <1, monotonically decreasing thereafter, using (1+1000log10)^6<10^21. Therefore one explicit, extremely conservative sufficient radius family for ALL origin signs in unchanged preparation is L≥10^1000:
P′_R³>0 by §3; true full matched pressure negative, true rr onset matched positive by §4; corresponding raw signs positive/negative by same estimates. The sharper finite_shell rational certificate L≥10^44 can replace this colossal radius if independently verified; it is an alternative estimate, not double count. Neither radius is proposed for numerical simulation.

The true pressure onset/time jet at this compact datum, with actual passive history from t0, H_rr(t)=t²H1+O(t³), ∂t H_rr=2tH1+O(t²) and full material weighted J_e,rr has leading 2t times the same matched coefficient (7d1896... exact product law). All pressure, transport, diffusion and changing regulator terms retained; regulator fixed for chosen datum. Thus strict positive onset and material jerk on sufficiently small actual interval follow; do not claim finite target time or ν of preflight ladder passes. Exact initial p′ positive is viscosity-independent by parity. For true growing product records choose sufficiently small positive ν at fixed selected compact datum then sufficiently short allowed interval as in 7d1896..., to ensure after initial viscous dip. No global future regularity assumption.

## 6. Independent domain-image gap: actual compact velocity vs noncompact regenerated reconstruction

Let box half B_box>R=L+d, unrelated to entropy B. Exact smooth periodic extension of compact u is not numerical sample. Full pressure image bound independent auditor81052943: normalized contraction error ≤C_img U/[2(B_box−R)]^5, C_img=(1836/(4π))(77/2)<6000 (π>3). Thus P′ image uses this true pressure, local q² exact same field. At L≥10^34, U≤10^4V,Z≤3·10^4V, P′_R³≥.02V, so p′ margin≥.02/(3·10^4). Taking B_box≥L² suffices (even gap≥L suffices for this full pressure term); image error <10^9 L^-7. Actual compact support, not plateau, enters gap.

For regenerated rr this full-pressure compact stress bound C_img cannot simply be reused: v1=curl L^-1 q0 noncompact. Derive separate conservative bound:
q0=div D, D_ij=u_i omega_j compact (div omega=0), Q_D=||D||₁≤10^6 L³ for these L. A_r=∇v1=∂ curl L^-1 div D, third Newton derivatives outside compact support. Derivatives up to order4 of Γ=1/(4πr) bounded termwise by 10^3 r^(-m-1) per component from explicit radial product differentiation; all finite tensor/curl sums absorb ≤10^6. Therefore outside |x|_infty≥4R, |A_r|≤10^8 Q_D |x|_infty^-4, |∇A_r|≤10^9 Q_D |x|_infty^-5, and v1 tail r^-3. Periodized A_r sums absolutely, exact Fourier sampling of this integrable derivative equals ∇v1 of periodic extension (zero mean because derivative tail, Fourier formula). On central box:
δ=||A_r^box−A_r^R3||∞≤10^8 Q_D/(B_box−R)^4,
using distance to n-th source≥(B_box−R)|n|∞ and shell count≤26m², sum m^-2<2. This is a genuine reconstruction image bound.

F1=tr A_r²=div div(v1⊗v1), integrable, tail |F1|≤10^16Q_D² r^-8, |∇F1|≤10^18Q_D² r^-9. Mean and first moment exactly zero by two integrations by parts with v1 tail r^-3, all boundary terms vanish. Second absolute moment M2=∫|y|²|F1|≤10^32 L^5: on |y|∞≤4R≤8L use |y|²≤192 L² and ||A_r||₂≤||q||₂≤1.2·10^4√V, outside integrate explicit r^-8 tail using cube volume derivative24r², Q_D≤10^6L³. 
For true H1=∇² L^-1 F1, tail at r=|x|∞≥8R:
|H1(x)|≤10^10 M2/r^5+10^30 Q_D²/r^8.
Proof: split |y|∞≤r/2, Taylor kernel K(x−y) to first order, use mean/first moment cancellation and bounded second derivative O(r^-5); missing outside-tail moments bounded by explicit F1 tail. Other far tail away from singularity |x−y|≥r/4 gives O(r^-3) times tail L1. Near x principal-value part subtract F1(x), use |∇F1|≤constant Q_D² r^-9 and ∫_{|z|≤r/4}|K(z)||z| ≤constant r; local delta term also O(Q_D²r^-8). Kernel bounds above, cube-ball constants fit 10^10/10^30 ample. Thus H1 is integrable and mean0 (Fourier at zero tends0 by F1 vanishing first moment), so its exact periodization is Hessian of periodic sum of F1, with no arbitrary harmonic term.

Actual periodic tr(A_r^box)^2 differs from periodic sum of F1 by cross images, IMPORTANT not discarded: L² difference on box ≤2||q||₂δ+2δ²(2B_box)^(3/2), since |sum image A|≤δ and sum individual squares≤δ². True box Hessian multiplier L²≤1 gives pressure error in contraction ≤(||ω||∞/√Z) times this source L² (ω support only actual central cube). In addition true H1 periodized images on actual support bounded by tail estimate above, sum n≠0 with r_n≥B_box |n|∞ (B_box≥L²≫R). For B_box≥L²:
δ≤2·10^15 L³ B_box^-4,
H1 image sup≤10^44 (L^5 B_box^-5+L^6 B_box^-8).
Receiver factor with Z≥200V and ||q||₂≤1.2·10^4√V gives total raw normalized rr contraction error <10^45 L^-5; matched weight factor ≤22 gives <10^47 L^-5. All broad constants explicit; no reuse compact full pressure image credit. At L≥10^1000 (also tighter L≥10^44 if envelope accepted), B_box≥L² makes all required initial full/rr weighted and raw signs survive exact periodic box approximation, not yet finite-grid sampling. Independent alias bound 81052943 still requires actual smooth-taper high norm/frequency and roundoff control; existing N grids not certified. No later periodic-to-full-space solution equivalence derived.

## 7. High density/high output is a distinct DILATION test

Frozen numerical preflight b_scale=1, epsilon_L=1/(16V). As L grows, normalized density rho on packet is O(1/V) while Z=O(V), so cannot claim actual high-density selector rho>a0 Z at b=1. The above certificate is explicitly for frozen origin raw/matched pressure signs, not high-density/high-output after dilation.

After choosing finite actual L, separate standard NS dilation u_b(x,t)=b u(bx,b²t) gives rho_b=b³rho,Z_b=bZ, c_b=b²c, output cutoff K_b/b=b^-1/5 K, high density rho>a0 b^-2 Z so both masks eventually include true positive contraction. If preserving matched periodic weight use covariance epsilon_b=b³ epsilon_L fixed per new datum. Fixed numerical physical epsilon instead implies base epsilon=epsilon_phys/b³ and matched density tends raw (7d1896...). Do not claim simultaneously volume-matched epsilon_per=1/16, fixed numerical physical epsilon and arbitrarily large b at given L; these are distinct tests. High-output projection and time derivative/commutator kept as in 7d1896..., no masked-storage boundary omitted.

## Strict verdict

A constructive but extremely conservative continuum two-scale sufficient pair exists for unchanged compact origin signs: L multipleπ ≥10^1000, B_box≥L² (sharper alternative rational envelope L≥10^44 pending independent combination audit). Finite L4π,8π,16π,32π,64π signs remain unresolved under displayed honest analytic intervals; sampled negative values retained, no retune, no numerical simulation at theoretical radius. Slow-sideband test identifies actual pressure boundary sensitivity; exact compact sign of small radius still not certified. This does not close whole signed temporal ledger or global regularity.