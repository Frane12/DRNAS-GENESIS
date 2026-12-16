# P0 — signed high-band activation on full record blocks
16 Dec 2026. Working parent 3eb261e894611d9c3e975f5bc63e49c947063cff, centering/harmonic bridge; also reviewed 1d045736442233a09a68c67d2a0b13129d078df0 (separate shear source lifetime), ddcb4c719180b5f886d12f7550e223062c17a444 (previous aggregate audit), b9bb36635ea303b656114d64f4366e9bcc5d2278 (instantaneous scaling obstruction). No repeat of prior scalar audit as new evidence, no new DNS. Different question: is the negative fixed-cut integrated budget due to cancellation of positive time intervals, or is it negative throughout the resolved record window? Can the existing harmonic bridge retain this signed activation instead of treating all high enstrophy as producing?

## Exact R3 improvement of existing conditional criterion
Keep notation and constants of parent: A=S_{<2K}, B=S_{>=2K}, H=-8 int det B=2P_{>=2K}, Y_h and X_h the corresponding high velocity enstrophy and palinstrophy, Y'=L+H-2nu X with |L|<=C0 K^(3/2)Y^(3/2). C0 from parent. H <= a_S Y_h^(3/4) X_h^(3/4), a_S=sqrt(2)*sqrt(2/27)*C_S^(3/2). For nonzero denominators define theta=H_+/(a_S Y_h^(3/4) X_h^(3/4)), f=X_h/X; use zero otherwise (H=0 if Y_h X_h=0). Both in [0,1]. Define active set A_K={H>nu X}. H is signed cubic strain production (not pressure work alone, not shear h). Then
 Y'+nu X <= C0 K^(3/2)Y^(3/2) + (H-nu X)_+
 <= C0 K^(3/2)Y^(3/2) + C2 nu^(-3) (D^o_K)^3 theta^4 f^3 1_{A_K}.
Proof: H_+<= a_S theta f^(3/4) Y_h^(3/4) X^(3/4); maximize a X^(3/4)-nu X over X>=0 to get 27 a^4/(256 nu^3). Outside A_K positive part is zero. Inside use Y_h<=D^o_K/c_rho from parent. C2=C_S^6/(432 c_rho^3). No pointwise small-coherence assumption, no division by H or negative energy. Dimensionless theta, f, indicator; H and nu X have units L^3/T^3, D^o has units Y. This is the same P0, with its sufficient condition weakened by a factor <=1.

For K_n=K0 (Y_n/Y0)^(1/3)(n+1)^(2/3) fixed per first-record block, define
 p_n^act=(1/Delta E_n) int_{I_n} (D^o_K/Y)^3 theta^4 f^3 1_{A_K} dD, dD=nu Y dt.
Use only final ascent for log Y increment, extend positive majorants to full block. Exactly as parent,
 log 2 <= C_L (n+1) Delta E_n + C_H Y_n Delta E_n p_n^act,
 C_L=C0 K0^(3/2)/(nu sqrt(Y0)), C_H=2 C2/nu^4.
Thus divergence of sum 1/[C_L(n+1)+C_H Y_n p_n^act] excludes finite first H1 blowup. In particular it suffices to control the weighted, active-only sum sum [Y_n/(n+1)] int (D^o/Y)^3 theta^4 f^3 1_{A_K} dD. The latter is necessary to diverge at hypothetical blowup. This does not require decay of the entire high-frequency enstrophy share. But no dynamics yet proves active-only weighted summability. It can fail as a scalar bound if theta,f and activity persist. The proof does not claim bibliographic novelty, and does not use a periodic result as R3 certification.

## Newly executed archive-only signed activation measurement (T3)
Independently downloaded and rehashed ZIPs: run 49777187164 jobs 153350979170/153350979184/153350979147, artifacts 16989780138/16990086800/16996529649. SHA256 respectively e1545ef089528ba024d5e96bfe8b617e246c1627e21cc24a1fb979f547785c68, 34af072cf7ca16569da8df79f6ea1952b179f38f09019c8df08ee6b3abddb715, 14d2cc688cd9ad3e389f4f9a17c76f06635859fcf70d224444dd20eac062cdd4; all match service digest, ZIP CRC passes. Read actual record-step-ledger.npz and JSON, 1480/2726/2106 rows. For each block interpolate boundaries and retain each stored step between them; for cut m=2,4,8 and alpha=.5,.9 set n(t)=P_det_m-alpha nu X. Split piecewise-linear interpolant at all sign-change roots; integrate positive and negative parts exactly for that interpolant. Positive time fraction and fraction of block energy loss spent on n>0 from same interpolant. All 54 panels verified signed split vs direct trapezoid within 1e-12; 27 alpha=.9 net values reproduced JSON within 1e-12. For alpha=.5 activation corresponds exactly to H>nu X at cutoff 2K=m for the fixed-cut diagnostic. This is not an interval guarantee between accepted steps, nor the dynamically chosen K_n in the R3 theorem.

m=8, alpha=.5: positive integral and active time fraction zero on all three blocks, all three discretizations. Absolute negative integrals divided by Y_j:
|block|64 dt1|64 dt.5|96 dt1|
|---|---:|---:|---:|
|1|.00706189588|.00706188533|.00763781922|
|2|.0156725947|.0156725905|.0188359294|
|3|.0138021830|.0138022002|.0161937467|

Max of P8/(nu X) on the same interpolants (ratio of affine functions, monotonic on each positive-denominator segment):
|block|64 dt1|64 dt.5|96 dt1|
|---|---:|---:|---:|
|1|.0295713292|.0295712035|.0411766615|
|2|.1743332417|.1743329817|.1968455733|
|3|.4260748810|.4260745287|.4639232848|

Important adverse controls: m=4 at alpha=.5 has active time fraction 23.6582%/21.0014% (64/96) in block1, then 100% in blocks2,3 both grids. At alpha=.9 m=4 block2 has active time fraction 85.5777%/69.4690%, block3 100% both. m=2 alpha=.5 active throughout blocks2,3. So no generic assertion that signed channels become inactive. For m=8 lack of activation is stronger than negative integrated average but margin to .5 shrinks, and last-block negative integral at alpha=.5 is smaller than block2 (opposite to monotonically increasing .9-weighted loss). At 96 last-block maximum .463923 leaves only .036077 absolute margin; dt convergence is good, spatial variation non-negligible. No guaranteed continuous sign, no 128 full-step archive, no continuum/R3 convergence. Cannot compute theta or f or dynamic p_n^act from scalar ledger alone (requires time-resolved high-band Y_h,X_h,D^o and signed H for chosen K_n); full X here is not solely high-band dissipation. This is the same initial TG branch, not three independent data sets.

Reproduction algorithm: for each ZIP read rows and columns; nu from JSON. For each block create t=[start,all rows strictly inside,first]; y=interp(Y), x=interp(X), n=interp(P_det_m)-alpha*nu*x. For each neighboring opposite-sign pair insert t_i-n_i*(t_{i+1}-t_i)/(n_{i+1}-n_i). Reinterpolate n,y at sorted nodes. On each segment use midpoint sign and trapezoid of n, or y on positive segments. Divide signed integrals by Y_j, positive time by block length, positive nu*int y by nu*int y over full block. Verify net at alpha=.9 against JSON fixed_lower_cut_diagnostics. This requires only numpy and zipfile, no solver rerun.

## Operational
All known targeted jobs checked: RECORD-BLOCK49 3/3, RECORD-WINDOW 3/3, CHECKPOINT37 128 success (original 96 failed, recovered previously); no new job IDs beyond earlier audits. New work is independent archive verification and time-sign split, not re-counting success or old 128 endpoint data. No exhaustive Actions list through the connector in this cycle; no new dispatch or NHC/interval certificate. Next priority: on existing dense-record diagnostic path obtain time-resolved Y_h,X_h,D^o_K and H at the *same* prescribed K_n, with adverse lower-cut controls, to quantify p_n^act rather than extrapolate from fixed m=8. Coordinate with parent 3eb261e; no new campaign until existing workflow coverage is checked. Global R3 OPEN.
