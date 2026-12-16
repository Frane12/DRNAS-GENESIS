# P0 — spatially weighted Gaussian-node threshold and signed record exposure
16 Dec 2026. Additive continuation of a88b5e7fd065b35bd8b327ca8f40055abaa7bc3e (screened energy), 20a2d2e (signed record clock), and user-supplied DRNAS_Energetski_cvorovi_rev2.pdf (13 pages, SHA256 70c0c1648838cb90c678d4d3cc3d8bada3810835697774a2a48fc38867325447), specifically pp. 3, 5–6, 9–12. PDF equations visually inspected. The PDF already proves the uniform Gaussian-node threshold and a sufficient cumulative criterion; not counted as new. Here replace the spatial supremum by a deformation-weighted spatial average, retain the negative determinant credit and signed backward node history, then connect to the existing harmonic first-record ledger. No bibliographic novelty claim; no assertion of global regularity. Smooth unforced finite-energy solenoidal R3 prefix with enough regularity and decay, nu>0, physical spatial integrals.

## 1. Localized threshold (exact inequality)
Use PDF notation H_s=exp(s Delta), k=(H_s|u|²-|H_su|²)/2, C=2s k/nu², Y=||grad u||2², Z=||Delta u||2² (Z is X of the earlier P0). Strain S=sym grad u, f=|S|_F, q=3 sqrt(6)(-det S)_+/f³ in [0,1] with zero at f=0. The exact enstrophy identity is Y'/2=P-nu Z, P=-4 int det S. Define P_minus=4 int(det S)_+ >=0. Then P=(4/(3 sqrt(6))) int q f³-P_minus. The determinant sign is not identified with pointwise vortex stretching.

For each x at a fixed t and chosen s_*>0 define the local (NOT global spatial supremum)
    m(x)=sup_{0<s<=s_*} q(x)² C(x,t,s),
    A(x)=nu sqrt(m(x)/2),
    I_*(x)=int_0^(s_*) |S(x)-H_s S(x)|² ds/s²,
    D_*(x)=I_*(x)+f(x)²/s_*.
Bessel inequality from PDF p10 gives q|H_s S|<=A/s for all such s. For q,A>0:
    I_* >= int_0^(s_*) (f-A/(qs))_+² ds/s²
        = q/(3A) (f-A/(q s_*))_+³
        >= q f³/(3A)-f²/s_*.
The last inequality follows from (f-h)_+³>=f³-3hf² for h>=0. Hence q f³<=3 A D_*. For q=0 trivial; for A=0 take A+epsilon and let epsilon->0, since D_* finite a.e. on smooth H2 prefixes. This uses the finite heat defect rather than the larger integral over all s.

By Plancherel,
    int I_* dx = int |Shat(k)|² |k|² J(s_* |k|²) dk,
    J(a)=int_0^a (1-exp(-z))² dz/z² <=2 log 2,
    int D_* dx <= log(2) Z + Y/(2s_*).
Thus for nonzero field,
    P/(nu Z) <= (2/(sqrt(3) Z)) int sqrt(m(x)) D_*(x) dx - P_minus/(nu Z).
Let rho=int D_*/Z and dmu=D_* dx/(rho Z), a probability measure. Choose s_*=Y/Z. Then rho<=log 2+1/2 and
    P/(nu Z) <= R_loc := (2rho/sqrt(3)) int sqrt(m) dmu - P_minus/(nu Z).
All factors dimensionless: [s]=L², [D_*]=T^-2 L^-2, [Z]=L/T². For nonzero L2 field on R3, Y,Z>0. Degenerate zero field trivial.
A sufficient instantaneous decay condition (ignoring the nonnegative credit and using the upper bound on rho) is
    (int sqrt(m) dmu)² < m0=3/(2 log 2+1)² =0.5268333081922131.
This is no stronger in hypothesis than the original PDF uniform sup_x m<m0. It permits arbitrarily large individual maxima only insofar as their weighted contribution remains small. It does NOT prove that high peaks have small D_* measure. Even with the exact rho and negative determinant credit retained, no universal temporal cap on R_loc is known. Synthetic weighted distributions illustrate possible improvement only; not NS data.

## 2. Same-trajectory harmonic exposure
Use earlier Y_n=2^n Y0, t_n first hits, J_n final ascent from last Y_n to first Y_(n+1); dgamma=(nu Z/Y)dt. No monotone Y assumption. At hypothetical finite H1 blowup all records exist. Integrating exact logarithmic enstrophy balance and the local cap gives on every completed J_n:
    log 2 /2 <= int_Jn (R_loc-1) dgamma <= int_Jn (R_loc-1)_+ dgamma.
Consequently
    sum_n 1/(n+1) int_Jn (R_loc-1)_+ dgamma = infinity
is necessary for hypothetical blowup. Finiteness would exclude it via standard H1 continuation. Signed partial-sum upper boundedness is also sufficient. This is directly the PDF p11 cumulative criterion with local heat-defect weights and negative determinant credit, on the disjoint P0 first-record ascents. No comparison asserting equality to the previous H-only channel (different upper bound for total production).

## 3. Exact signed node history instead of a uniform bound on B
PDF p3: following X'=H_s u(X,t), s'=-nu, the half-length step is C_end=C_start/16+B, where B includes actual relative transport, signed pressure work and the nonnegative extra dissipation D-k/s. For final (x,t,s), fix delta>0 with delta/nu<t. If s<=delta, take the unique minimal N>=0 with s_N=4^N s in (delta/4,delta] (if exact lower boundary, take the next step). Backtrack that same characteristic; t_j=t-(4^j-1)s/nu, X_j its center, s_j=4^j s. Write B_j=B(X_j,t_j,s_j) for the corresponding forward step from j+1 to j. Iteration is exact:
    C(x,t,s)=16^(-N) C(X_N,t_N,s_N)+sum_(j=0)^(N-1)16^(-j) B_j.
Use positive part AFTER summing the signed B_j, not the sum of their positive parts. All steps lie in the same smooth solution. For C_delta=sup_{X,t',delta/4<s'<=delta} C(X,t',s'), energy gives C_delta <= (2E0/nu²)(4pi)^(-3/2)(delta/4)^(-1/2) < infinity. Since 4^(-N)=s/s_N<=4s/delta, for s_*=Y/Z<=delta define
    B_eff(x,t)=sup_{0<s<=s_*} [sum_j 16^(-j) B_j]_+,
    sqrt(m(x,t)) <= q(x,t) [4 s_*/delta sqrt(C_delta)+sqrt(B_eff(x,t))].
Note q is the ENDPOINT geometry, not transported as a scalar invariant; no monotonicity of C or sign of pressure assumed. Plug into R_loc and define
    R_B=(2/(sqrt(3)Z)) int D_* q sqrt(B_eff) dx - P_minus/(nu Z).
Then R_loc<=R_B+(2rho/sqrt(3)) (4 s_*/delta) sqrt(C_delta).
For sufficiently late records of a hypothetical finite blowup, t>delta/nu, s_*=Y/Z<=2E0/Y_n<=delta throughout J_n by Cauchy and energy. Thus the last pointwise coarse term tends to zero uniformly in J_n. It is NOT necessarily time-integrable against dgamma. For any fixed epsilon>0 it is at most epsilon on all sufficiently late J_n; hence finiteness of
    sum_n 1/(n+1) int_Jn (R_B-1+epsilon)_+ dgamma
(on late records for which the construction is defined) excludes blowup. This permits signed pressure and transport cancellation along the actual backward histories, and weights the endpoint by its deformation. No universal bound on B_eff under this measure follows from ordinary finite energy. The remaining obligation is genuine time/space control of these contributions, not further static reparameterization.

## 4. Checks and scope
Read actual PDF, including figures pp5–6: 573/4096 original-flow paths grew in first step, zero in second, yet 2514/4096 show increase at equal ending width compared with only shrinking initial field. Positive B in both steps on 334 original paths; B>15 C_start/16 needed for C growth. These are reported T3 sampled diagnostics, not independent trajectories or a newly reproduced DNS. The PDF pp7–8 already gives adverse controls to universal decay and ratio bounds. No reinterpretation of those data as proof.
Executed local exact Fraction script: 180 nonzero-q scalar checks of finite-defect inequality, 60 q=0 cases trivial; 21840 signed-recurrence fixtures for lengths 1..6 with each C_j in {0,1/16,1,4}, equality and upper bound checked. Numerical constants checked via Python math; no interval-certified PDE bound. No new DNS, artifact download, independent native/NHC certificate, or claim to have reproduced PDF simulations. Main verified at a88b5e7f before additive write. Related commit search checked Gaussian node/weighted node/heat defect; no bibliographic or exhaustive repository novelty claim. Next priority: on existing archived actual fields measure D_*, m(x), rho, P_minus and the joint weighted B history on the same record ascents; retain large-node contributions and quantify grid/time/scale truncation error. Do not duplicate solver runs or claim spatial supremum certified by finite samples. Global R3 OPEN.
