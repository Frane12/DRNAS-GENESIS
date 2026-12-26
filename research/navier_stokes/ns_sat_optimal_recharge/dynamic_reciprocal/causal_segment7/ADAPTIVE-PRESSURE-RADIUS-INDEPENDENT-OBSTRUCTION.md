# Adaptive source radius: exact independent witnesses, small-ratio cost and fixed-energy continuum adversarial family

Companion to ADAPTIVE-PRESSURE-RADIUS-CORE.md. No invalidation of the proved adaptive allocation, no artificial reset, no extra D₃ spending. Raw positive pair pressure Bp is not the matched signed compact pressure source; a radius with no gain does not imply its residual is nonzero (old cap can already cover R_c). No cumulative obstruction claimed.

## Exact small-ratio cost from the original independent clocks

Define χ as alternative candidate / old uncapped radius. For Z,A2>0,
χ²=Q³/A2+Q/(Z Z₀²)=(Q/Z₀²)(1/a+1/Z), a=A2/(Z₀²Q²).
Hence the *exact* reciprocal identity
Q/χ²=Z₀² Za/(Z+a) ≤ Z₀² min(Z,a).
On any smooth time prefix where the independent energy and weighted palinstrophy budgets apply,
∫ Q/χ² dt ≤ Z₀² min(E₀/ν,P*).
Define at vanishing Z or A2 by the natural zero reciprocal limit (zero finite-energy field), no singularity from the reciprocal. In particular on any subset χ≤ε, ∫ Q dt≤ε² Z₀² min(E₀/ν,P*) for ε>0. This allows arbitrary many reactivations: it pays their *total weighted time*, regardless of topology or monotonicity of the set. It uses no additional physical energy subtraction. Critically it does not multiply an unbounded actual source amplitude; the remaining signed matched pressure still needs its own cumulative bound.

On current strict record Z=M, χ²=Q³/A2+Z₀⁻³. If Z₀>1, recovery (χ>1) is equivalent to A2/Q³<1/(1−Z₀⁻³) in the uncapped comparison. For Z₀≤1 the second term is already ≥1 (exact general formula covers equality). These are fixed-normalization comparisons; constants may be absorbed into L_* as in original definitions. No claim a fluid must reach either side.

## Independent exact original and adverse initial witnesses

An exact integer/rational Fourier JS implementation (full pressure, full u_t,u_tt) independently computed the actual initial ratio and derivatives. Original axial abc=(−1,−1,−1,−1),h=−1,ν=.001:
Z₀=137/16, A2=219/16, P=1/2, H=7781/16000, raw soft Bp=533/72>0, homogeneous Bp_full=65/6>0.
χ²=42038672/563126307≈.074652296434,
(χ²)′=−5635784/821332125≈−.006861760095,
(χ²)″=−214888827016097/1026767822765625≈−.209286678304.
Thus there is a genuine nonzero smooth local interval with H>0, Bp>0, no ratio-based gain χ<1 and decreasing χ², by strict continuity. This does not rely on reconstructing an arbitrary singular clock.

Higher pressure actual abc=(3,2,3,0),h=1,ν=.001: H=4641/3200, Bp=873588131/77440≈11280.8384685, χ²=246301264/12205734375≈.0201791433791, χ²′=−48904/79003125≈−.00061901348839, χ²″≈−.175781290924. Another actual abc=(2,1,1,−3),h=2: H=5837/4000, Bp=11908221/16000>0, χ²≈.0246440906122, χ²′≈−.0006272219061, χ²″≈−.134659126276. Strongest covariance abc=(2,−2,2,2),h3 instead has χ²′(0)>0≈.0001385209246, χ²″≈−.1253103604103; this exact positive initial derivative must not be overwritten by its later sampled downward trend.

Independently replayed the 26 actual unit-amplitude rows from prior axial_all23_signed_covariance_transport_verified.json (includes the seven additional positive mean-pressure fields). Of these, 24 had both H>0 and Bp>0 and all 24 had χ²<1; four had strictly negative χ²′, all four also strictly negative χ²″. Among those four the lowest χ² was abc=(−1,−3,3,1),h3:
H=23053/16000, Bp=49357529/52920≈932.6819539,
χ²=1612592912/95215759875≈.016936197475,
χ²′=−669976/17375674375≈−.0000385582732,
χ²″=−40131011609602531/318811045391796875≈−.125877105545.
All finite signs exact rational. This independent replay is separate from the native CORE 236-row campaign; no solver substitution.

## Existing actual numerical same-history evidence, not certified continuum record

Original axial accepted spatial N192 continuation from t=.5615 native N128 field (workflow 51829975199, job160236293594; verified same material pair SHA 0f9c6dce...). Z₀ exact 137/16. At accepted times evaluate conditional record ratio Q=Z/Z₀; since true record might exceed sampled Z, these are lower-bound diagnostics for χ given the numerical Z,A2, not certified absence of gain. At .5615 conditional χ=.2070572, Bp+3.081297,H+2.947838,A2=48.79667; at .58 χ=.2027630, Bp+.955682535,H+2.9759621,A2=52.535067, all from actual full solver logs. Bp changes sign .58–.59; χ still falls to .1816783 at .66825. No implication about universal physical pressure turnover.

Strongest covariance original actual spatial-half N48→128 trajectory workflow 51831667450 job160241687307; all sampled Z increasing, so sampled record coincides with current sampled Z. Sampled χ=.139998 at t0 (Bp2062.59,H2.9488), χ=.138679 at .08 while Bp reaches 4456.85,H10.509; χ=.132627 at .17 with Bp715.59,H20.099. The sign of Bp changes .17–.18, sampled χ continues downward to .121189 at .234625,H29.7601. As noted above, exact χ²′(0) is positive and its initial interval need not be monotone despite these sparse samples. These are exploratory actual numerical diagnostics, not continuous-record certificates or positivity of the original strong matched residual.

## Fixed E₀ and fixed ν on ℝ³: arbitrarily small candidate ratio throughout a genuine local active interval

Use the original periodic witness above with P=1/2>0 and full homogeneous raw pressure Bp_full=65/6>0. It has no zero Fourier mode, hence bounded smooth periodic vector potential A with curl A=u_per. Let v_L=curl(χ(x/L)A), χ smooth compact radial, equal one in a ball; if needed average over both transverse reflection symmetries preserving the interior exact datum and solenoidality. This produces compact smooth real solenoidal v_L, exactly u_per on expanding interior. All velocities and derivatives uniformly bounded. Its nonlinear production
P_L=−∫ ∂ⱼv_i∂ⱼv_k∂ₖv_i = L³ (∫χ³) P_per + O(L²)
by periodic averaging and an O(L⁻¹) pointwise gradient correction (mean-normalized periodic P_per>0). The full Poisson pressure gradient differs from the original periodic one at the two fixed interior axial points by O(L⁻¹): near products coincide; kernel ∂∂∂G=O(|x|⁻⁴), G=(4π|x|)⁻¹, absolutely integrable at infinity, so far bounded product difference ≤C/L. The periodic Fourier pressure gradient equals the distributional convolution, including no constant gradient mode. This preserves the strict positive homogeneous Bp at large L. Fix one large L as u_* (no further scaling of that cutoff shape), with P_*>0, homogeneous local Bp_*>0 and axial positive speeds.

For prescribed finite E₀>0 and ν>0, use u_R(x,0)=A_R u_*(x/R), A_R=(E₀/E[u_*])^{1/2}R⁻³/². Total energy exactly E₀. Convective variables ξ=x/R, θ=A_R t/R, u_R=A_R w_R, effective viscosity ε_R=ν/(A_R R)=O(R^{1/2})→0. Uniform high Sobolev local estimates for Euler/NS with fixed smooth datum and 0≤ε_R≤1 give common positive normalized interval. Strict positivity of normalized nonlinear P−ε_R A2 and homogeneous Bp persists on a possibly smaller common interval by continuity of all needed pressure/velocity and actual material pair variables. The soft map h(A_R v)/A_R²→|v|v and Dh(A_R v)/A_R converges correspondingly on positive speed balls. Thus true physical H>0 and true raw soft Bp>0 on that interval for all sufficiently small R; physical Bp is A_R⁴/R times the positive normalized homogeneous limit up to small error.

On the entire normalized interval enstrophy is strictly increasing, so the exact record is current Z=M (no sampled-record inference). Physical Z=A_R² R Z[w_R]=Θ(R⁻²), A2=A_R²/R A2[w_R]=Θ(R⁻⁴), and Q=Z[w_R]/Z[u_*] stays bounded. Hence χ²=Q³/A2+Z₀⁻³ ≤C(R⁴+R⁶)→0 uniformly. The ratio criterion therefore gives no adaptive extension on that entire genuine active interval, wherever the old radius has not already reached its cap. This works at the same finite E₀ and ν, but with different initial data R and possibly different initial higher norms; it is not a claim about a fixed u₀ sequence. Physical time length R θ₀/A_R=Θ(R^{5/2}) shrinks. No divergent time integral or actual matched-source positivity is proven by comparing raw pointwise pair pressure across these different data. The example attacks unconditional automatic recovery of radius, not global regularity, the established allocation, or a data-dependent cumulative proof.
