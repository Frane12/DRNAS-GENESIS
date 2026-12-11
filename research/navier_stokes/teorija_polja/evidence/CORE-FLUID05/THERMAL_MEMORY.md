# Thermal memory — target 4/5 reached locally

11 Dec 2026. Additive research continuation of #366, #370 and grouped Gaussian geometry in #369. Same unforced solenoidal R3 datum, A=1/5, nu=2/25, normalized Fourier transform (2pi)^(-3), Picard reference from original t=0. No reset of the carried error. Not an arbitrary-data theorem.

For source H on an old panel [l,r] and current time t>=a>r, the heat-contracted chi^j contribution is bounded by the minimum of integral chi^j(H) and [2e nu(a-r)]^(-1/2) integral chi^(j-1)(H). This follows by maximizing rho exp(-nu(a-r)rho²). Use e>271828/100000 and upward rational root rounding. If a=r or current source, use contraction. Two-derivative option uses 1/[e nu(a-r)] and is not required for the successful case. Retain every past source panel, for both Picard differences and the direct Duhamel reference; integrate upper affine product envelopes exactly. Bound current partial source integral by theta times the panel supremum, not by an unjustified endpoint chord. The heat envelope uses the grouped first two axes (angular RMS sqrt(4/3)), single third axis (pi/4), 333/106<pi<355/113 and rational outward rounding. Use the existing symmetric bilinear factor kappa=1/2 for all full nonlinear source estimates. This is a norm envelope, not a spectral cutoff.

Comparison: X'+delta nu D <= kappa² M² X/((1-delta)nu-kappa X)+F. Given b<(1-delta)nu/kappa, integrate m2=integral M², f=integral F, a=kappa*m2/((1-delta)nu/kappa-b). Require x<b and exp(a)(x+f)<=upper<b. Candidate search uses delta down to 1/10000; each selected step is separately checked with a 20-term rational exponential series and geometric remainder. All 640 accepted steps pass these scalar assertions in a fresh local execution. This is not an independent PDE proof or native Core replay.

Controlled local comparisons at h=.005, same updated comparison algorithm: order2 separate angular bounds no memory .48; separate + memory .525; grouped no memory .675; grouped + memory .79. Order3 grouped + memory: h=.005 => .79; h=.0025 => .795; h=.00125 => .8 (full target). The last run reports 2,644,697 strict history-bound improvements (not independent PDE proofs).

Checkpoint X upper (rational, original unscaled norm):
T=.2: 23172430767/100000000000000
T=.4: 393787735903/100000000000000
T=.5: 250839167137/25000000000000
T=.6: 2245542134267/100000000000000
T=.8: 14534711303583/100000000000000.
The final threshold is below nu/kappa=.16. This is a bound on reference error, not on the solution critical norm. Smaller positive reserve near endpoint does not imply singularity; it reflects comparison limitations.

New periodic full nonlinear Fourier-Galerkin RK4 controls to T=.8, L=12, strict 2/3 mask, no nonperiodic DNS. N24 dt=.01: chi^-1=.25829899983366444, E=.32731278034493744. N32 dt=.01: .2583891028197064, E=.3273126496190548; N32 dt=.005: .25838910281995764, E=.32731264961904927. These measure solution norm, not error envelope. No rigorous domain convergence or comparison of reference errors claimed.

Reproduce scalar test with python thermal_memory.py; emits certificate.json with 640 exact rows. Native Core 128-segment task limit requires a sound chunked carry/receipt or compatible aggregation, not silently dropping panels. Native confirmation of #370 to .4 is a separate earlier result. Main and workflows unchanged; do not promote before independent review and native integration. Next: chunked authenticated replay to .8 then sharpen/reference renewal and test larger horizons. General R3 UNKNOWN.