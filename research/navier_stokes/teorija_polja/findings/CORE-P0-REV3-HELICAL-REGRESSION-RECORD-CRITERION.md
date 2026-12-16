# P0 REV3.9 — helicity-regression credit for internal record growth
16 Dec 2026. Additive continuation of actual main 954fffaff46c91e1812e2903ae6cd0481490021e and invariant-null cubic test 4b092307. This applies invariant cancellation to the alternative *enstrophy* final-ascent criterion, not a second counting of the cubic test credit. No claim of bibliographic novelty or global regularity.

## Exact residual and signed force
Same smooth unforced decaying solenoidal R3 prefix, frozen input cutoff Lambda_n and high field b of REV3.8. Write B=||b||2², Y_b=||curl b||2², Z_b=||Delta b||2², H=P_>=Lambda_n Leray(b cross curl b). The output cutoff here matches the input cutoff; thus <b,H>=<curl b,H>=0 by self-adjointness, not by an assumption of separate helicity conservation. P_hh=<(-Delta)b,H>. Let C=curl on solenoidal L2 and m_j=<b,C^j b>/B for j=1,2,3,4 (quadratic forms; smoothness assumed). These are moments of the signed curl eigenvalue kappa under normalized helical spectral energy. m2=Y_b/B, m4=Z_b/B. For B>0 define V=m4-m2²>=0, v=m2-m1²>=0, c=m3-m1*m2. Define V_eff=V-c²/v if v>0, V_eff=V if v=0 (then V=0 and c=0 by the spectral measure). This is the least square residual variance of kappa² after affine regression on kappa. For b=0 omit the ratios. Cauchy-Schwarz proves 0<=V_eff<=V.
    R=C²b-m2*b-(c/v)(Cb-m1*b)
with last term omitted at v=0. Exactly ||R||2²=B V_eff and P_hh=<R,H>. Therefore
    |P_hh| <= ||H||2 sqrt(B V_eff).
V_eff vanishes if and only if the spectral measure is supported on at most two signed eigenvalues (including degeneracies); since a nonzero R3 L2 field cannot have Fourier support on finitely many spheres, do not infer existence of such exact nonzero R3 states from torus examples. No universal uniform positive regression credit or uniform narrow spectrum is assumed.

## Exact signed square and conditional cumulative criterion
Set rho=BV_eff/Z_b=V_eff/m4 in [0,1] for Z_b>0. For fixed frozen interval the signed identity is
For rho>0, completing the square exactly gives:
    P_hh-nu Z_b = rho ||H||2²/(4nu) - (nu/rho)||R-rho H/(2nu)||2².
If rho=0 then P_hh=0 and the net is -nu Z_b. Thus in all cases
    2(P_hh-nu Z_b)/Y_b <= rho ||H||2²/(2nu Y_b).
The identity retains the sign; a positive upper bound is not a measured positive production. Also the internal part of the spectral centroid derivative from REV3.8 (excluding mixed terms) obeys
    2P_hh/B - 2nu V <= (||H||2²/(2nu B)) (V_eff/V)
if V>0, by the scalar square bound on 2 ||H|| sqrt(V_eff/B)-2nu V; if V=0 the internal part is zero. This uses all the original centroid diffusion, not a second independent viscosity loss.

On late final ascents J_n of the ONE actual record trajectory, REV3.8 gives sum int_Jn 2(P_hh-nu Z_b)/Y_b >= (N-n0) log2-K, K finite from paid mixed production and summable low-band endpoint error. Consequently at hypothetical breakdown
    sum int_Jn rho ||H||2²/Y_b >= 2nu[(N-n0) log2-K].
A strict liminf of this integral divided by N below 2nu log2 suffices for continuation. Finiteness suffices as well. This is a more selective alternative force criterion, not a bound proved by the energy law. Pointwise positive internal net growth also requires rho ||H||2²>nu² Z_b (if rho=0 growth impossible), directly by Cauchy-Schwarz before square completion. Keep all signed terms if computing the criterion. At resets the spectral measure changes diagnostically; do not differentiate the cutoff or treat the jumps as physical production.
Units: kappa L^-1, V,V_eff L^-4, rho dimensionless, R L^-1/t, H L/t², BV_eff L/t², P_hh L³/t³, integral ||H||²/Y_b dt L²/t, same as nu. This uses physical integrals on R3.

## Executed independent periodic static two-eigenvalue control
On 2pi T3 b=b1+b2, b1=(0,cos x,-sin x), b2=(cos 2y,0,sin 2y). Cb1=b1, Cb2=2b2, C²b=b1+4b2. Use Lambda=.5 and normalized means. Exact B=2, moments (m1,m2,m3,m4)=(1.5,2.5,4.5,8.5), V=2.25, v=.25, c=.75, V_eff=0, C²b=3Cb-2b. The force H is nonzero (its normalized squared norm is .7; finite Fourier products, evaluated by FFT), but P_hh=0 exactly by invariant orthogonality. Local NumPy FFT executed at odd grids 15,31,63, same analytic field, no solver evolution.
| N | ||H||² | ||R||² | P_hh |
|---|---:|---:|---:|
|15|.6999999999999997|2.452e-31|7.763e-18|
|31|.6999999999999994|7.789e-29|1.421e-17|
|63|.6999999999999996|2.885e-31|2.984e-18|
Maximum abs invariant pairing residual 5.307e-18; moment subtraction V_eff had roundoff -8.882e-15 at N31, hence compute residual norm directly for nearly degenerate fields (do not treat numerical negative variance as physical). The products resolve on all grids; no dt, DNS, record-history or continuum certificate. This does not imply the two-eigenvalue support is maintained by evolution; force can create new modes, after which the cancellation no longer implies zero enstrophy production.

## Operational
Actual start/prewrite main 954fffaf, no push-triggered runs for that head. Fresh scoped job/artifact metadata 49648202110/49648784770/49649696068/49654108754/49660793690 14/10/17/12/1 successes, 49777187164 and 49777255129 4/4 each, 49815176375 1/1, 49495633293 3/3, 49502512752 2/2 (68 jobs), same IDs as preceding ledger. No new log or artifact bytes inspected, no broad Actions discovery/dispatch, no duplicate campaign, no new DNS or native interval certificate. Existing 18 RAW08 interior windows remain unverified. Next priority: extract rho and actual signed P_hh on existing complete accepted-step histories, with stable residual-norm evaluation and matched dt/grid if available; specifically test whether the cumulative weighted force criterion stays below the necessary record growth rate. Global R3 OPEN.
