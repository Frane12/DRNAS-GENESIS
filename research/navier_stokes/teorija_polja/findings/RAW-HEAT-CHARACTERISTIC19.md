# RAW-HEAT-CHARACTERISTIC19 — heat generating function, exact characteristic and signed production shortcut
14.12.2026. Targeted continuation of RAW-PERMUTATION-BRIDGE16, RAW-PRESSURE-SIGNED17, RAW-SIGNED-DNS18, and conceptual comparison to BRIDGE-MOVING-CLOCK14. Smooth real solenoidal unforced NS, nu>0, sufficient regularity/decay on R³ or periodic T³. All numerical replays periodic with normalized averages, not a continuum R³ certificate. No novelty or universal closure claim.

## 1. One generating function for weighted quadratic balances
A=-Delta, N=-Pi[(u.grad)u]. G(s,t)=<u,e^(-sA)u>/2, C(s,t)=<e^(-sA)u,N>, s>=0. For finite moments (-1)^m partial_s^m G=<u,A^m e^(-sA)u>/2; at s=0 G=E, -G_s=Z, 2G_ss=Q. Exact G_t-2nu G_s=C. For terminal time T on smooth prefix, terminal smoothing s_*>=0 and s(t)=s_*+2nu(T-t), 
G(s_*,T)=G(s_*+2nu T,0)+integral_0^T C(s_*+2nu(T-t),t)dt.
At s_*=0, E(T)=||e^(-nu TA)u0||²/2+signed impulse. This cancels explicit viscous derivative because smoothing rate is prescribed, NOT the same as the implicit adaptive quantile in MOVING-CLOCK14. Viscosity still acts on the state and nonlinearity. No global existence assumption past the smooth prefix. Positive impulse means retaining more energy than heat-only evolution, not creating energy.
For E>0, G>0: h_smooth=-partial_s log G is the exponentially tilted mean of |k|², V_smooth=partial_s² log G>=0 is its variance. Thus partial_s h_smooth=-V_smooth and (partial_t-2nu partial_s) log G=C/G, (partial_t-2nu partial_s)h_smooth=-partial_s(C/G). At s=0 C=0, C_s=-P, recovering h'=P/E-2nu V. Laplace generating function includes whole radial energy measure but not the phases needed for C.

## 2. Pressure-free increment representation
For heat convolution kernel K_s even, s>0, and delta_y u=u(x+y)-u(x),
C(s,t)=-(1/4) integral grad_y K_s(y).(integral delta_y u |delta_y u|² dx)dy.
Use consistent physical integrals on R³ and normalized convolution/averages on T³. Proof: test N against solenoidal e^(-sA)u, remove pressure/projector by self-adjointness, integrate transport by parts to get -integral partial_j K_s(y) <u_j(x)u_i(x)u_i(x+y)>dy. Expand cubic increment; pure single-point terms cancel and mixed terms with a single divergence-free vector integrate to zero against grad K_s. Exchange x and x+y in the two remaining cross terms, using odd grad K_s, to get four times the displayed triple correlation. s=0 only by limit (C=0); no ordinary kernel at s=0. Galilean invariance of increment. Does not remove pressure from the evolution or identify J_W with filtered S4.

## 3. Exact signed triangular memory and controlled shorter approximation
Define P_sigma(t)=<A e^(-sigma A)u,N>. Since C(0,t)=0 and partial_s C=-P_s, 
E(T)-E_heat(T)=-integral_0^T integral_0^[2nu(T-t)] P_sigma(t) d sigma dt.
Use scalar |e^(-x)-1+x|<=x²/2 for x>=0 with spectral theorem:
|C(s,t)+s P(t)|<=s²||A²u||_2||N||_2/2.
Hence E(T)=E_heat(T)-2nu integral_0^T (T-t)P(t)dt+R_T,
|R_T|<=2nu² integral_0^T (T-t)²||A²u||_2||N||_2 dt.
Substitute P'=J+nu K:
E(T)=E_heat(T)-nu T²P(0)-nu integral_0^T (T-t)²(J+nu K)dt+R_T.
Exact formula including remainder; the truncated model is not a closed prediction (requires P history) and its cap need not be small or uniformly bounded near a singularity. For DNS18 equal-spectrum symmetric pairs, P0=K0=0 and all odd rotationally invariant cubic work at t=0 vanishes, hence their R_T is O(T⁴) (smoothness); alternatively use original time Taylor of E through order three. Recovers energy gap (nu/3)(J_B0-J_A0)T³+O(T⁴). Do not conclude R_T=O(T⁴) for arbitrary fields.

Moving C derivative, W=e^(-s(t)A), fixed-W J_W from BRIDGE16:
dC/dt=J_W+nu(<WAu,N>-<Wu,B(Au,u)+B(u,Au)>).
From derivative of W=2nu AW and product rule. For ordered Fourier output k=p+q the combined per-monomial rate in moving C is nu(|p|²+|q|²-|k|²)=-2nu p.q, signed, not a universal positive damping rate. Distinct from fixed-cut cubic clock. The J_W still has full quartic source.

## 4. Executed tests (not independent new initial families)
Local audit.py imports unchanged DNS18 full projected rotational RK4 implementation. Archived 14 final rFFT fields, five s values 0,.002,.01,.05,.2, 70 full projected work vs independently computed cubic increment correlations (FFT cross-correlations, four direct shifted field checks per snapshot; s=0 is zero limit). Max absolute flux difference 1.1031323424171013e-13, max direct increment difference 6.394884621840902e-14.
Six repeated integrations of weak DNS18 pair b=+/-6, a=.15, nu=.02, T=.3, n=24/32, dt=.0025 and .00125 at 32; first pass and final repeated pass with additional remainder ledger. Count six distinct configurations, 960 steps and 42 sampled states in final pass; no new random initial data. Three terminal smoothing offsets 0,.02,.1, 126 sampled moving-heat balances; max error 9.295385641761023e-12 using same RK4 quadrature stages as state update (discrete consistency, not rigorous time enclosure). Max moving Cdot algebraic residual 1.6486811915683575e-14; directional central difference residual 1.0396866700901342e-9; finite difference extends weight to tiny negative s at terminal time only on finite polynomial, not a continuum backward heat operator.
At 32³ dt=.00125, same heat-only E(T)=7.887963655963232. A: exact nonlinear impulse +.0003470030171584149, energy 7.888310658980244, shortened impulse +.00034592280239567397 (relative difference .3113% of impulse, NOT of total energy), integrated remainder cap .0004902817180834047, integrated absolute remainder .0000027767425944271424. B: exact impulse -.010047495178385699, energy 7.877916160785445, shortened impulse -.010292371546247387 (2.4372%), cap .0017839918703862433, integrated absolute remainder .00024487636786168316. Sampled-stage caps are loose; A cap exceeds the impulse, so cannot certify positive sign from cap alone. For 32³ dt=.0025 max Q-edge fractions 3.10419656652846e-5,6.699311645244991e-5; B 24³ .001080904642012 exceeds .001 screen. Max G difference 24³->32³ across matched samples/offsets 5.329945018672788e-8, dt halving at 32³ 1.2312817432302836e-11. No new 48³ evolution; 48³ archive replay includes underresolved strong B, retain caveats. No independent continuum error enclosure or R³ proof. Tests chosen autonomously.

## 5. Reproduction
Local DRNAS_HEAT19_reprodukcija.zip 4545453 bytes, SHA256 4bacb9c222afad07aba325c1effe281b87ceb92550b5c6a4c70ca9bbef05b92f; CRC and every SHA256 manifest entry verified. Includes audit.py (SHA256 fe7c8078a96dcc7145c5fc751a1f405488578cd3ed9ba532eef90751288a540a), original dns.py, all 14 archive final fields + metadata, six new JSON histories, snapshots.json, summary.json (SHA256 990a320dff202080723186fd56c4ec46ee8fe264111017b876af69ce54f73998), README and manifest. Binary local only. No CORE dispatch or PDF edit. Next: use smooth heat multipliers to seek signed, critical-scale temporal bounds without adaptive cut mobility, test whether filtered positive work can be bounded independently of high derivatives. Do not equate energy control to regularity. R³ OPEN.
