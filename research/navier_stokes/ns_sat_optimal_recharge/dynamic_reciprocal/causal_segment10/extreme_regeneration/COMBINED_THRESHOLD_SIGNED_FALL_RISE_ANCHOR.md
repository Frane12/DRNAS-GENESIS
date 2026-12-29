# Combined threshold: signed fall–rise and record-anchor comparison

Reference 4a1b0a7b7c87a9778702ea93b7c7f5994ef1b0f2, CORE correction 91a4cf60ec4134e663c69c692157e91fdb011b70. Fixed nonzero smooth unforced solution on R³, finite smooth prefixes, ν>0. No extra physical cubic dissipation allocation. **The requested uniform signed upper remains OPEN.**

Use U=||u||², Z=||∇u||² (full convention), X=M/Z0, M=max Z, z=1+Z/Z0, ℓ=log X, w=(1+ℓ)^−1. This Z and M are twice the half-norm convention in the interband document; the ratios, logarithmic derivatives and thresholds are unchanged. U′=−2νZ, Z′=2(P−ν||Lu||²), M′=1_{Z=M}(Z′)_+ a.e.

## 1. Total moving threshold, no isolated sign assumption

Let
$$
 f_1=F_* X^{2/5} z,\quad f_2=\widetilde F_* z^{5/4}(U_0/U)^{1/4},\quad F=f_1+f_2.
$$
Both acceleration constants fixed. Exactly
$$
 F'=f_1(2M'/5M+Z'/(Z_0+Z))
 +f_2(5Z'/[4(Z_0+Z)]+\nu Z/(2U)).
$$
The kinetic term has the positive sign, including off records. Falling F implies Z′<0 and M′=0 a.e. Thus w is constant on a connected falling interval. The raw positive release obeys
$$
 (-v_F)_+\le \tfrac54\frac{(-Z')_+}{Z_0+Z}\int(g-F)_+
 \le\tfrac54 \frac{(-Z')_+\sqrt{UZ}}{Z_0+Z}.
$$
Ordinary kinetic energy controls ∫Z, not this weighted negative variation. A drop in threshold can expose high acceleration that was already present; the term alone is not a new independent physical source.

Define q_F=∫T_G:B_F, ℓ_F=∫T_l:B_F, m_F=∫M_b:B_F, T_e=T_G−T_l−M_b using the original disjoint donor/receiver masks based on B, not redefined by F. Set r_F=∫T_e:B_F−¾D_{a,F}, v_F=F'/(b+F)∫(g−F)_+, J_F=∫w(r_F−v_F). The true material equation gives
$$
 r_F-v_F=E_F'+D_{r,F}+\tfrac14 D_{a,F}-\ell_F-m_F.
$$
For each connected falling interval (a,c), w fixed,
$$
 \int_a^c w(r_F-v_F)
 =w[E_F(c)-E_F(a)]+\int_a^c w(D_{r,F}+\tfrac14D_{a,F}-\ell_F-m_F).
$$
No equal endpoint entropy assumed at crossing F′=0. On arbitrary measurable fall/rise sets one keeps ∫_set w E_F′, not endpoints invented from discontinuous indicators. Over the whole prefix (including incomplete episodes)
$$
 J_F=w(t)E_F(t)-E_F(0)-\int E_F\,dw
       +\int w(D_{r,F}+\tfrac14D_{a,F})-\int w(\ell_F+m_F).
$$
Since E_F≥0 and dw≤0, the boundary and record-memory terms do not supply a negative credit. One paid low tensor and bounded middle cost remain, no second Young expenditure.

## 2. Compare the same physical flux with a monotone record anchor

Define the auxiliary *monotone* threshold
$$
 \bar F=F_* X^{2/5}(1+X)+\widetilde F_*(1+X)^{5/4}(U_0/U)^{1/4}.
$$
It is ≥F, agrees with F on all contacts Z=M, and \bar F′≥0; so v_bar≥0. This is an analytical comparison, not a replacement of the user's target. Define differences ΔE=E_F−E_bar≥0, ΔD_r=D_{r,F}−D_{r,bar}≥0, ΔD_a=D_{a,F}−D_{a,bar}≥0, ΔB=B_F−B_bar and similarly Δq, Δℓ, Δm. All use identical T_l,M_b,T_e, and identical weights and b. The derivative of the positive storage is exact:
$$
 (r_F-v_F)-(r_{\bar F}-v_{\bar F})
 =(\Delta E)'+\Delta D_r+\tfrac14\Delta D_a-\Delta\ell-\Delta m.
$$
A convenient independent verification uses the genuine tail mass S(t,λ)=∫(g−λ)_+:
$$
 \Delta E=\int_F^{\bar F} S(t,\lambda)/(b+\lambda)\,d\lambda,\qquad
 (\Delta E)'=v_{\bar F}-v_F+\int_F^{\bar F}S_t/(b+\lambda)\,d\lambda .
$$
For fixed λ, smooth convex approximation yields
$$
 S_t=\int T_G:\nabla[e1_{g>\lambda}]
 -\nu\int\delta(g-\lambda)|\nabla g|^2
 -\nu\int_{g>\lambda}g|\nabla e|^2.
$$
λ integration recovers Δq−ΔD_r−ΔD_a, in the distributional sense through level contacts. This is genuine flux and diffusion, not a conjectured equality of tail masses on down- and up-crossings. In particular
$$
 -\int_0^t w v_F=-\int_0^t w v_{\bar F}
       +w(t)\Delta E(t)-\int_0^t w(\Delta q-\Delta D_r-\Delta D_a).
$$
Here ΔE(0)=0 and ΔE dw=0, because record measure is supported on Z=M. On each complete trough the endpoint ΔE terms vanish; partial trough retains the terminal term. This is the exact signed cancellation of threshold movement through the whole history.

## 3. Quantitative paired error, no double debit

The two Hessians W_F,W_bar have common radial/angular eigenspaces and ordered eigenvalues. Hence WΔ=W_F−W_bar is PSD, WΔ≤I/b, and ∆B=WΔ∇G. The actual extra dissipative rates are
$$
 \Delta D_r=\nu\int_{F<g\le\bar F}|\nabla g|^2/(b+g),
$$
$$
 \Delta D_a=\nu\int_{F<g\le\bar F}g\log((g+b)/(F+b))|\nabla e|^2
   +\nu\log((\bar F+b)/(F+b))\int_{g>\bar F}g|\nabla e|^2.
$$
Contact level convention is a.e. and consistent with the entropy derivative. Let
$$
 D_w(t)=\int_0^t w(\Delta D_r+\Delta D_a/4),\quad
 A_w=\int_0^t w\|T_l\|_2^2/(\nu b),\quad C_w=\int_0^t w\int|M_b:\Delta B|.
$$
A_w and C_w are bounded on finite prefixes by the existing fixed original gate estimates (use |∆B|≤|B|, term by term). Cauchy in WΔ and then in spacetime, not another dissipative allocation, gives
$$
 |\int w\Delta\ell|\le\sqrt{A_w\int w(\Delta D_r+\Delta D_a)}\le2\sqrt{A_w D_w}.
$$
Consequently the decisive paired identity/estimate is
$$
 |J_F-J_{\bar F}-w(t)\Delta E(t)-D_w(t)|
 \le 2\sqrt{A_w D_w(t)}+C_w.
$$
At every record endpoint ΔE=0. If D_w diverges, (J_F−J_bar)/D_w→1 there. Threshold falls and returns therefore cannot be assumed to cancel the extreme source: the new physical dissipation in the exposed layer and the angular difference above the anchor remain after the entropy boundaries cancel. Conversely J_F≥J_bar−O_data(1) even at partial endpoints. This makes precise which additional term must be controlled, rather than counting a new source twice.

## 4. Adversarial scalar test of the naive motion bound

The raw motion estimate cannot be closed from kinetic energy plus ∫g≤√(UZ) and ∥G∥_{3/2}≤CZ. For example, take record heights M_j=2^jZ0, stages of total duration C M_j^−2, a rise and a trough from 3M_j/4 to M_j/2 and return, smoothed with Z′≤C′Z³. Define U′=−2νZ, U remaining positive by small total kinetic clock. This is a scalar relaxed history. During interior falling intervals prescribe a smooth nonnegative g bump near 2F with volume ≈√(UZ)/F, and zero g on rising intervals with smooth ramps. For a fixed U floor F is comparable to M_j^1.4 there, so the two mass bounds hold at the chosen amplitude (∥g∥_{3/2}≈M_j^.8). The fall log ratio of F is order one, and −∫w v_F on such falls is of order √M_j/(1+j), potentially diverging despite finite ∫Z. This is **not an NS field or singular witness**: it only defeats the proposed inference from the scalar/mass/kinetic estimates. The actual PDE compensation is exactly the paired flux-gap identity above; it is not controlled by the scalar test.

## 5. Stronger necessary coefficient and exact remaining upper

Independent review of 61f74204f4caadcb70047d5ffed14f4db43a8177 record_price/README.md and SIGNED.md: the rescaled analytic-radius proof uses the earlier-time gradient bound at a running record, not future regularity. At normalized palinstrophy a≥δ the analytic compactness and fixed-line rigidity of true G on R³ give positive directional cost; finite L6 excludes a nonzero constant transverse velocity along stationary test trajectories. Small a gives the derivative/price inequality, no lower bound for palinstrophy used. The record measure split and original signed transfer then give the stronger conditional necessity J_F/[ν² log(1+log X)]→+∞ on unbounded record histories, for this combined F. This is an internal mathematical audit, not formal verification or external review. Accordingly even any finite leading upper ratio along an unbounded subsequence would suffice. The original strict smaller coefficient criterion remains valid. The anchor \bar F agrees with F on actual records, so the record-based superlogarithmic radial+angular necessity also transfers to J_bar using the exact entropy identity and the same paid low/middle masks; it does not rely on a separate all-time cap estimate for \bar F.

For the requested original J_F the precise unproved estimate is
$$
 J_{\bar F}(t_j)+D_w(t_j)+w(t_j)\Delta E(t_j)
 \le C_{data,T}\nu^2(1+\log(1+\log X(t_j)))
$$
(or the requested little-o / smaller coefficient), along an unbounded record subsequence, with paid square-root error retained. A separately proved upper on J_bar alone at such records would suffice via its own necessary theorem but would not itself be an upper for J_F. No such bound is established. The exact unresolved physical coupling is the full signed high anchor contraction minus its real angular reaction and the newly exposed layer/above-anchor angular difference through off-record troughs. No assumed monotonicity of G or Z, no reset, no extra D3. Global regularity OPEN.
