# P0 — signed strain-shape clock: intrinsic production, rotation/pressure covariance, and a harmonic counterwork test

16 Dec 2026. Additive continuation of the Rev3 signed strain absorption (283eeca52fdaf4059494ac0df6817ee72cdc204c), coordinated with actual main 8456c740bbd0f6426c2db0002daa1b7c128b8dd9 (weighted activation lifetime and relative active-length criterion). The finite physical activation measure does not control the dissipative clock; rather than make another static potential majorant, derive the material dynamics of its actual determinant geometry from full NS. Same P0 objective, no new campaign, no claim of bibliographic novelty.

## 1. Exact signed shape reservoir

Smooth unforced decaying solenoidal R3 prefix, sufficient regularity/decay, nu>0; physical integrals. G=grad u (G_ij=partial_j u_i), S=sym G, O=skew G, H=Hess p (pressure per density), f=|S|. E=||u||2²/2, Y=||grad u||2², Z=||Delta u||2². g=-4 det S, P=int g, Pminus=int(-g)_+, Gabs=int |g|. Thus Y'/2=P-nu Z, int f²=Y/2, int|grad S|²=Z/2. For f>0 define M=S/f and signed sigma=-sqrt(6) tr(M³) in [-1,1]; the earlier determinant factor q=sigma_+. Put B=M²-I/3+(sigma/sqrt(6))M. Cayley-Hamilton for trace-free 3x3 symmetric matrices gives tr M⁴=1/2, M:B=0 and |B|²=(1-sigma²)/6. No eigenvector differentiation.

Use the signed reservoir F(S)=f² sigma=-sqrt(6)tr(S³)/f (F(0)=0), homogeneous degree two, C^{1,1} on the trace-free symmetric space, with DF(0)=0 and bounded a.e. Hessian. Let r=2 int F/Y in [-1,1] be the strain-mass-weighted shape mean. At nonzero S,
    DF=f(2 sigma M-3 sqrt(6) B).
For a trace-free symmetric increment A,
    D²F[A,A]=-6sqrt(6)tr(M A²)+6sqrt(6)(M²:A)(M:A)-sigma|A|²+3sigma(M:A)².
The zero-set contribution of grad S vanishes a.e. by the Sobolev zero-set property. The C^{1,1} chain rule (or smooth approximation) justifies integrations without dividing by pointwise zero strain.

Full NS differentiated:
    (partial_t+u.grad)S=nu Delta S-(S²+O²+H)_dev.
Therefore the exact integrated reservoir budget is
    (int F)'=U-W-nu D_F,
    U=int f³(3-sigma²)/sqrt(6),
    W=int DF:(O²+H),
    D_F=int sum_j D²F[partial_j S,partial_j S].
Indeed -DF:S²_dev=f³(3-sigma²)/sqrt(6). Pressure has not been dropped or treated as a sink. D_F is signed, not a second nonnegative dissipation. Advective integral vanishes. All U,W,nu D_F have units L³/T³. The exact normalized budget is
    r'=2[U-rP-W-nu D_F+r nu Z]/Y.

## 2. Centered geometry: pressure and rotation act on shape contrast

By incompressibility and integration by parts int S:H=0. Also int tr(G³)=0 (det grad u is a null Lagrangian, trace G=0), hence int S:O²=P/4 (Betchov identity). Set Wc=int (DF-2rS):(O²+H); W=Wc+rP/2. The same full NS budget becomes
    r'=2[I-Wc-nu(D_F-rZ)]/Y,
    I=int f³(3-sigma²-2r sigma)/sqrt(6) >=0.
The inequality follows from 3-sigma²-2r sigma=(1-sigma²)+2(1-r sigma). The intrinsic self-strain source tends toward the positive production geometry; it is NOT a universally restoring force. Centered pressure/rotation contain the actual covariance 2(sigma-r)S and tangent term -3sqrt(6)f B, not the global kinetic pressure flux. If <.>_f=2 int f²(.)/Y then
    ||DF-2r S||2²=(Y/2)[9-5<sigma²>_f-4r²].
Thus the centered pressure work is bounded in absolute value by ||H||2 times the square root of the RHS, and vanishes in the ideal saturated shape limit r=+/-1. The analogous bound holds for O². This is a geometric localization of the signed pressure term; no universal time-integrable Hessian bound is inferred.

## 3. Necessary harmonic shape counterwork on the complete record path

Pointwise f³(3-sigma²)/sqrt(6) >= (3/2)|g|, because g=4 sigma f³/(3sqrt(6)) and 3-sigma²>=2|sigma|. Since |r|<=1 and |P|<=Gabs, the global gap A=U-rP-Gabs/2 is nonnegative. Put C=W+nu D_F-r nu Z. Then exactly
    r'=(Gabs+2A-2C)/Y.
For consecutive first enstrophy hits t_n with Y_n=2^nY0, use the ENTIRE I_n=[t_n,t_(n+1)] including dips, unlike using disjoint final ascents for a possibly unbounded sum of r increments. Gamma_n=int_In nu Z/Y dt. Exact logarithmic enstrophy balance gives int_In P/Y dt=log(2)/2+Gamma_n. Since Gabs=P+2Pminus,
    int_In [C-nu Z/2-Pminus]/Y dt
      = log(2)/4 + int_In A/Y dt - (r(t_(n+1))-r(t_n))/2.
Abel summation for h_n=1/(n+1) and bounded r gives |sum_{n<N} h_n delta r_n|<=2. Consequently the signed partial sum of this excess counterwork is bounded BELOW by log(2)/4 sum_{n<N}h_n - 1 + sum h_n int A/Y. A hypothetical finite first H1 blowup forces divergence. Uniform upper boundedness of the signed sum (or absolute positive-part summability) is sufficient for continuation. It is not shown; retaining the full A credit recovers an exact rearrangement of enstrophy rather than a new independent estimate. This is an alternative diagnostic of the same P0 channel: the clipped p=(g_+-d0/2-b f²)_+ satisfies int p<=int g_+<=Gabs, and Gabs/Y <=r'+2C/Y. Do not equate K, phi, the Newton lifetime measure, or Gaussian signed renewal to this clock. The latter can be tested on the same saved full fields without a new solver campaign.

## 4. Exact adverse control and limitation

On T3 the full unforced shear u=(a exp(-nu t) sin y,0,0) has constant pressure, decreasing energy, sigma=0 and r=0. Where f>0 S has eigenvalues (+s,-s,0), O²=diag(-s²,-s²,0), s=(a exp(-nu t) cos y)/2 in the first two axes. Then U=W pointwise (both f³ sqrt(6)/2), D_F=0 along this shear, P=Gabs=0. A=U. Large amplitude gives positive C-nu Z/2 even while enstrophy strictly decreases. This is an exact smooth periodic solution, not a counterexample to R3 regularity. It refutes interpreting positive uncentered counterwork as a singular event and explains why discarding the A credit is potentially very lossy. Neither the finite kinetic energy nor decreasing active volume alone proves the required signed summability. The shape equation's centered covariance, not merely its sign or magnitude, is the useful next diagnostic.

## 5. Executed independent checks and coordination

Executed local Python integer-matrix enumeration of all symmetric trace-free matrices S=[[a,c,d],[c,b,e],[d,e,-a-b]], a,b,c,d,e in {-2,-1,0,1,2}: 3124 nonzero matrices, 2804 with nonzero tr S³. Checked exact integer identities 2tr S⁴=(tr S²)², 6(tr S³)²<=(tr S²)³, and 6[(tr S²)³-2(tr S³)²]²>=16(tr S³)²(tr S²)³ (squared intrinsic-source lower bound with nonnegative sides). All pass.

New static Fourier tangent diagnostic (not a DNS): fields ABC=(sin z+cos y,sin x+cos z,sin y+cos x), triad=-10(sin y,0,sin x+sin(x+y)); nu=.05, odd 31³ and 63³ periodic grids with fractional coordinate offsets .113,.271,.391 cells to avoid zero strain at quadrature nodes. Compute G,S,O, pressure Poisson phat=FFT(tr G²)/|k|² on nonzero frequencies, full tangent u_t=-u.grad u-grad p+nu Delta u. Independent r' from DF:S_t and Y' versus integrated Hessian ledger, plus centered difference step 1e-7 on instantaneous affine tangent (NOT solver dt). All integrals periodic spatial means, not R3 physical constants. At 63³ triad Y=200,Z=300,P=250,r=.3127472238792,U=1236.6548770318,W=654.8562431341,nu D_F=3.46720055777; r' direct=5.0483583572839095, ledger=5.048358357283914, tangent centered difference=5.048358356907201. Absolute ledger discrepancy 6.674e-10 at 31³, 4.441e-15 at 63³. ABC P approximately zero, direct r' approximately zero, ledger residual 8.547e-6 at 31³ and 1.047e-6 at 63³ (nonpolynomial Hessian quadrature, not machine exact); 63³ U=2.31427524313,W=2.31427521669,nu D_F=1.59636e-6. All four sampled A>=0 and enstrophy tangent checked. No time evolution or dt-convergence claim. These are new shape diagnostics on analytic fields, not another archive replay or independent trajectory sample. Exact integer test reproducible with the three stated assertions; spectral test procedure and parameters above.

Operational: start HEAD ab59492ce49fe538ad5d1781405a1027f43b0e6d, latest pre-write HEAD 8456c740bbd0f6426c2db0002daa1b7c128b8dd9 (parallel orchestrator scale-cover index, preserved). Read GLOBAL_SYNTHESIS and Rev3 findings including the latest lifetime/scale-cover claim; no overwrite. Checked five original priority runs 49648202110/49648784770/49649696068/49654108754/49660793690 (14/10/17/12/1 successful jobs; corresponding artifact IDs listed by connector, all unexpired). Also RECORD-BLOCK49 49777187164, RECORD-WINDOW 49777255129, NEMESIS audit 49815176375 unchanged; actual NEMESIS job 153482414775 log re-read, artifact 17007852101 same as existing ledger. No new priority run/job/artifact ID established relative to previous full status. No old artifact redownload, no new DNS, no CI dispatch, no independent interval/native certificate, no exhaustive Actions enumeration (connector lacks broad listing); 18 prior RAW08 interior windows still unverified in latest ledger. Next single priority: measure centered pressure/rotation covariance, intrinsic shape gap and signed counterwork over complete record paths in existing time-resolved fields; if gap cancellation dominates as in exact shear, do not pursue positive-only counterwork bound. Global R3 OPEN.
