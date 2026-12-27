# DRNAS quadratic-brake trajectory audit (existing archives only)

This is a numerical comparison, **not** a proof of a universal quadratic brake. No new Navier–Stokes time integration. The separate static counterexample search is outside this trajectory panel; agreement here cannot supersede a counterexample.

## Exact derivatives

Use the new enstrophy convention Z=||omega||², E=||u||²/2, c=-Delta u, H=P-D, E'=-nu Z and Z'=2H. Set Q=2EH/(nu Z²), b=nu Z/E, A=2E/(nu Z²), Phi=H_+/(2 Z²), J'=H_+²/Z³. Then

    Q' = A H' - b Q (2Q+1)
    Q'' = A H'' - 2b(1+3Q) Q' - b² Q(1+2Q)(2+3Q).
    Phi' + 2 J' = H'/(2Z²) on H>0.

The positive-part identity is a.e.; no ordinary differentiability at a transversal H=0 crossing is inferred. Derived with A'/A=-b(1+2Q), b'=b²(1+Q). The old N192/N96-transition and MAC CSV enstrophy is halved, and consistently doubled before this calculation.

For a full saved smooth periodic field define w=u_t=P_sigma(u×omega)-nu c, and y=w_t=P_sigma(u×curl w+w×omega)-nu(-Delta)w. Then

    H' = ||grad w||² + <c,y>
    H'' = 3<(-Delta)w,y> + <c,y_t>
         = <y,3(-Delta)w + curl(c×u) + omega×c - nu(-Delta)c>
           + 2<c,w×curl w>.

The last expression follows from y_t=P_sigma(u×curl y+y×omega+2w×curl w)-nu(-Delta)y and integration by parts. No artificial deletion of physical interactions: if input u is supported on coordinate |k_i|≤K, w≤2K, then EVERY test function paired with y in H'' has support ≤2K. The cubic y has support ≤3K; exact Galerkin orthogonality leaves only test-coupled y coefficients ≤2K. Padding M>5K excludes aliasing of all cubic output frequencies into that test support. For small inputs we used M>6K to retain y's entire support and independently evaluated the y_t formula, verifying the adjoint expression. On N192 M=320>5*63; this is an exact algebraic readout of band-limited FP64 fields, not time stepping or a modified NS model. D'=2nu<c,-Delta w>, Psi=W+nu H+3nu D/2, Psi'=W'+nu H'+3nu D'/2 also reported.

Mobile FP32 original MAC fields are phase-aligned to the continuum trigonometric interpolant, cut to K=floor(N/3)-1, then continuous Leray projected. Removed MAC spectral fractions and native flags saved. Exact polynomial continuum tangent does not certify derivatives of the staggered numerical trajectory. Coarse numerical flags not treated as convergence. Direct source SHA-256 binds original ZIP or NPZ. Small static rational fields are the *existing* initial states of N32 triad/ID14 and N48 witness16; no evolution regenerated.

## What was observed

- Native mobile histories: six original hash-verified CSVs, 16,453 rows (15,997 flag0). On nonuniform three-point quadratic finite differences, 829 interior samples with H>0 and Q'_FD>0, zero with Q''_FD>=0 in that subset. Native flag2 vortex growth is not resolution-certified. Native maxima: 64 vortex 1.050988 (t=.635223), TG48 2.422993 (t1.724391), TG96 2.496428 (t1.724573), MIX96 nu=.02 .980780 (t=.468968), MIX128 nu=.02 .986476 (t=.463257), MIX160 nu=.004 12.189990 (t=.542624).
- Archived NS-SAT/Galerkin scalar series: N32 triad Q1.131154→1.539906 through t=.0096 eligible prefix; N32 ID14 .393170→−.709705 with H crossing .018→.019; N32 long16 .0480859→.0254966 through t11.2 before guard; N48 short16 .0480859→.0478838. N96 transition Q .255659→14.128087 through t1.12; N192 eligible Q rises from .255659 to max18.14931 at t1.92 then falls to9.720404 at t2.88. 78 additional rising-Q positive-H interior FD samples, none with nonnegative Q''_FD. All combined 907 such FD samples, zero sampled nonnegative curvature candidates. These are sample derivatives and not analytic points.
- Existing native N192 exact H'' jets t2,2.4,2.8: +.1977471,−2.6539675,−6.4317784. Q'=−1.610730,−10.355893,−12.058768; Q''=−26.120315,−18.068267,−11.164102. All H still positive; Q and Phi decline. W'/H' from independent prior tangent audit reproduced.
- Existing rational triad (N32 initial field) H>0 and Q′=+52.559989 but Q″=−2125.761714; vortex64 active field t=.337613 H=.262513, Q′=+4.997916,Q″=−18.383420. These demonstrate actual rising-Q despite braking curvature in these examples, not universal implication. Small H'' direct and adjoint checks agree at floating precision.
- No sustained observed positive→negative→positive H episode across the histories audited (three consecutive samples of each sign, tolerance 1e-8 of maximum absolute H). Initial negative→positive is activation, not refill. A guard-rejected suffix is never used. This does not exclude other archives or arbitrary many records in another trajectory.
- N256 workflow run 51536744375 had no completed artifact when inspected. No N256 data invented and no N192/N256 reruns. Selected MIX160 continuum H′ exists in prior 11-field tangent audit; H″ newly completed for N192, 64 vortex, TG48 and TG96, as well as existing N32/48 rational initial states (19 jets in total). MIX160 H″ remains unavailable; no additional simulation or new download attempted. No temporal monotonicity extrapolation from sparse jets.

## Evidence and reproduction

`quadratic_jets.py` reproduces native and mobile full-state jets and native history scan. Native mode requires JSON source metadata (authorized artifact ZIP URL/local file URL, exact ZIP SHA, exact native NPZ SHA); mobile mode requires hash-verified release ZIP URL/local file URL, n,nu and saved-field metadata. It validates source SHA-256 before readout. history mode reads original hash-verified CSV directly. Static mode uses directly the already archived initialization source and runs only initial(n). Native 192 artifacts: 17702893227,17707821060,17714015929 from run51420943390. Source mobile release tags/URLs, hashes, times and related native data come from previous MOBILE-MIX-ENERGY-PANEL/native.json. `archived-history-curves.json` holds normalized scalar series and per-sample central FD derivatives, with guard prefixes. `prior-Hprime-quotients.json` recomputes Q etc. from previous independent temporal-w-shell-audit/*.json; missing H'' is intentionally not estimated as exact. `exact-jets.json` contains newly evaluated full-state fields and initial states. `native-history-summary.json` carries history extrema, sign runs, flags and FD candidate tests. `summary.csv` joins compact exact/available tangent rows.

No new dissipative ledger, invariant reserve or global-regularity claim is derived from these observations. 
